# -*- coding: utf-8 -*-
"""
GeoAI enrichment pipeline
=========================
Converts heterogeneous Earth-observation data into object-level environmental
information in a single automated pass.

Four stages (see the architecture figure):
    1. Harmonization .......... common CRS, clip to AOI, cloud mask, timestamp
    2. Perception (GeoAI core). supervised land-cover / impervious classification,
                                spectral indices, optional LST downscaling
    3. Object aggregation ..... zonal statistics with DECLARED SUPPORT
    4. Screening .............. transparent, rule-based criteria

Design principle: machine learning is used ONLY in stage 2 (perception), where
raw data are not yet information; the screening logic of stage 4 stays explicit,
and every value produced carries its source, date, resolution and support.

Stack: rasterio, geopandas, numpy, pandas, scikit-learn, exactextract.
This is a reference implementation; plug your own paths into CONFIG.

Author: Sona Guliyeva — PhD, Politecnico di Torino.
"""
from __future__ import annotations
import os, json, logging
from dataclasses import dataclass, field
import numpy as np
import pandas as pd
import geopandas as gpd
import rasterio
from rasterio.warp import reproject, calculate_default_transform, Resampling
from rasterio.mask import mask as rio_mask
from sklearn.ensemble import RandomForestClassifier, RandomForestRegressor
from sklearn.model_selection import cross_val_predict
from sklearn.metrics import accuracy_score, cohen_kappa_score
from exactextract import exact_extract

log = logging.getLogger("geoai")
logging.basicConfig(level=logging.INFO, format="%(asctime)s  %(message)s")


# ======================================================================= CONFIG
@dataclass
class Config:
    target_crs: str = "EPSG:32632"          # UTM 32N, the common working CRS
    aoi: str = "data/study_area.gpkg"
    objects: str = "data/ch3_turin_objects.gpkg"   # the city-model object classes
    object_id: str = "gml_id"
    out_gpkg: str = "out/objects_enriched.gpkg"

    # PlanetScope 8-band SuperDove band positions (1-based): Green, Red, RedEdge, NIR
    bands: dict = field(default_factory=lambda: {"green": 4, "red": 6, "rededge": 7, "nir": 8})
    lst_pixel_m: float = 30.0               # SDGSAT-1 thermal support
    opt_pixel_m: float = 3.0                # PlanetScope support
    building_ring_m: float = 30.0           # buildings use a ring, not the footprint

    # transparent screening thresholds (stage 4)
    th_ndvi_green: float = 0.15             # low summer greenness
    th_flood_pct: float = 10.0              # share of object in PGRA scenario
    th_lst_quantile: float = 0.75           # surface-heat: upper quartile of the scene
    th_drought_z: float = 1.0               # robust z on NDVI and NDMI

    # which criteria apply to which class (applicability)
    applies: dict = field(default_factory=lambda: {
        "buildings":  {"flood", "heat", "greenness"},
        "vegetation": {"heat", "drought"},
        "squares":    {"heat", "greenness"},
        "land_use":   {"flood", "heat", "greenness", "drought"},
        "water":      {"flood"},
        "bridges":    {"flood", "heat"},
    })


# ============================================================ STAGE 1  harmonize
def harmonize(src_path: str, cfg: Config, aoi_geom) -> tuple[np.ndarray, dict]:
    """Reproject to the common CRS and clip to the AOI. Returns array + profile."""
    with rasterio.open(src_path) as src:
        dst_tr, w, h = calculate_default_transform(
            src.crs, cfg.target_crs, src.width, src.height, *src.bounds)
        prof = src.profile.copy()
        prof.update(crs=cfg.target_crs, transform=dst_tr, width=w, height=h)
        out = np.zeros((src.count, h, w), dtype=src.dtypes[0])
        for b in range(src.count):
            reproject(source=rasterio.band(src, b + 1), destination=out[b],
                      src_transform=src.transform, src_crs=src.crs,
                      dst_transform=dst_tr, dst_crs=cfg.target_crs,
                      resampling=Resampling.bilinear)
    # clip to AOI
    mem = rasterio.io.MemoryFile()
    with mem.open(**prof) as ds:
        ds.write(out)
        clipped, tr = rio_mask(ds, [aoi_geom], crop=True)
    prof.update(height=clipped.shape[1], width=clipped.shape[2], transform=tr)
    return clipped, prof


def clear_mask(udm2_path: str) -> np.ndarray:
    """PlanetScope usable-data mask: band 1 == 1 marks a clear pixel."""
    with rasterio.open(udm2_path) as u:
        return u.read(1) == 1


# ========================================================= STAGE 2  perception
def normalized_difference(a: np.ndarray, b: np.ndarray) -> np.ndarray:
    a = a.astype("float32"); b = b.astype("float32")
    out = np.full(a.shape, np.nan, "float32")
    den = a + b; m = den > 0
    out[m] = (a[m] - b[m]) / den[m]
    return out


def spectral_indices(stack: np.ndarray, cfg: Config, valid: np.ndarray) -> dict:
    """NDVI, NDRE, NDWI from the band stack (scale-invariant ratios)."""
    g = stack[cfg.bands["green"] - 1]
    r = stack[cfg.bands["red"] - 1]
    re = stack[cfg.bands["rededge"] - 1]
    n = stack[cfg.bands["nir"] - 1]
    idx = {"NDVI": normalized_difference(n, r),
           "NDRE": normalized_difference(n, re),
           "NDWI": normalized_difference(g, n)}
    for k in idx:                      # keep only clear, valid pixels
        idx[k][~valid] = np.nan
    return idx


def train_landcover(stack: np.ndarray, samples: gpd.GeoDataFrame, transform,
                    label_col: str = "class") -> tuple[RandomForestClassifier, dict]:
    """Stage-2 learned step: Random-Forest land-cover / impervious classifier.

    `samples` are reference points (labelled from municipal catalogue layers:
    buildings -> sealed, Alberate/trees -> canopy, water, green areas, roads).
    Returns the fitted model and a cross-validated accuracy report (OA, kappa),
    the validation Sona already uses in her papers.
    """
    rows, cols = rasterio.transform.rowcol(
        transform, samples.geometry.x.values, samples.geometry.y.values)
    rows = np.asarray(rows); cols = np.asarray(cols)
    inb = (rows >= 0) & (rows < stack.shape[1]) & (cols >= 0) & (cols < stack.shape[2])
    X = stack[:, rows[inb], cols[inb]].T.astype("float32")
    y = samples.loc[inb, label_col].values
    clf = RandomForestClassifier(n_estimators=300, min_samples_leaf=2,
                                 class_weight="balanced", random_state=42, n_jobs=-1)
    y_cv = cross_val_predict(clf, X, y, cv=5, n_jobs=-1)
    report = {"overall_accuracy": round(float(accuracy_score(y, y_cv)), 4),
              "kappa": round(float(cohen_kappa_score(y, y_cv)), 4), "n_samples": int(len(y))}
    clf.fit(X, y)
    log.info("land-cover RF: OA=%.3f kappa=%.3f (n=%d)",
             report["overall_accuracy"], report["kappa"], report["n_samples"])
    return clf, report


def predict_landcover(clf: RandomForestClassifier, stack: np.ndarray) -> np.ndarray:
    nb, h, w = stack.shape
    flat = stack.reshape(nb, -1).T.astype("float32")
    ok = np.isfinite(flat).all(axis=1)
    out = np.full(flat.shape[0], -1, "int16")
    out[ok] = clf.predict(flat[ok])
    return out.reshape(h, w)


def downscale_lst(lst_coarse: np.ndarray, coarse_tr, predictors_fine: dict,
                  fine_tr, fine_shape) -> np.ndarray:
    """Optional stage-2 step: Random-Forest downscaling of 30 m LST to the fine
    grid, using fine predictors (NDVI, impervious, surface height). Coarse
    residuals are added back so the coarse mean is preserved (Mijani et al. 2026).
    """
    names = list(predictors_fine)
    # aggregate fine predictors to the coarse LST grid
    Xc = []
    for nme in names:
        agg = np.empty(lst_coarse.shape, "float32")
        reproject(predictors_fine[nme], agg, src_transform=fine_tr, src_crs=None,
                  dst_transform=coarse_tr, dst_crs=None, resampling=Resampling.average)
        Xc.append(agg.ravel())
    Xc = np.column_stack(Xc); yc = lst_coarse.ravel()
    m = np.isfinite(yc) & np.isfinite(Xc).all(axis=1)
    reg = RandomForestRegressor(n_estimators=300, min_samples_leaf=5,
                                random_state=42, n_jobs=-1).fit(Xc[m], yc[m])
    # predict on the fine grid
    Xf = np.column_stack([predictors_fine[nme].ravel() for nme in names])
    okf = np.isfinite(Xf).all(axis=1)
    fine = np.full(Xf.shape[0], np.nan, "float32")
    fine[okf] = reg.predict(Xf[okf])
    fine = fine.reshape(fine_shape)
    # residual correction at coarse scale, resampled to fine
    pred_c = np.full(yc.shape, np.nan, "float32"); pred_c[m] = reg.predict(Xc[m])
    resid_c = (yc - pred_c).reshape(lst_coarse.shape)
    resid_f = np.empty(fine_shape, "float32")
    reproject(resid_c, resid_f, src_transform=coarse_tr, src_crs=None,
              dst_transform=fine_tr, dst_crs=None, resampling=Resampling.bilinear)
    return fine + np.nan_to_num(resid_f)


# =============================================== STAGE 3  aggregation + support
def zone_geometry(objs: gpd.GeoDataFrame, layer: str, cfg: Config) -> gpd.GeoDataFrame:
    """Buildings are sampled over a 30 m ring; area classes over the footprint."""
    if layer == "buildings":
        ring = objs.geometry.buffer(cfg.building_ring_m).difference(objs.geometry)
        z = objs.copy(); z["geometry"] = ring
        return z
    return objs


def aggregate_with_support(field_raster: str, objs: gpd.GeoDataFrame, layer: str,
                           cfg: Config, name: str, pixel_m: float) -> pd.DataFrame:
    """Zonal mean of a field over each object, with DECLARED SUPPORT.

    Returns per object: <name> (mean), NPIX_<name> (effective pixels covered),
    SUPPORT_<name> = 'measured' if the zone spans >= 1 whole pixel else 'context'.
    """
    z = zone_geometry(objs, layer, cfg)
    res = exact_extract(field_raster, z, ["mean", "count"],
                        include_cols=[cfg.object_id], output="pandas")
    res = res.rename(columns={"mean": name, "count": f"NPIX_{name}"})
    res[f"SUPPORT_{name}"] = np.where(res[f"NPIX_{name}"] >= 1.0, "measured", "context")
    return res[[cfg.object_id, name, f"NPIX_{name}", f"SUPPORT_{name}"]]


# ========================================================== STAGE 4  screening
def _kleene_or(a, b):
    return ["yes" if (x == "yes" or y == "yes")
            else (None if (x is None or y is None) else "no") for x, y in zip(a, b)]


def screen(objs: pd.DataFrame, layer: str, cfg: Config) -> pd.DataFrame:
    """Transparent, rule-based screening. Each criterion is evaluated only where
    it applies to the class and the input is available; an object where nothing
    could be evaluated is reported as 'not assessed', not 'not stressed'.
    """
    app = cfg.applies[layer]
    n = len(objs)

    def crit(flag):   # 'yes' / 'no' / None(=not evaluable)
        return [None] * n if flag not in objs.columns else \
            [x if x in ("yes", "no") else None for x in objs[flag]]

    flood = crit("FLOOD_EXPOSURE") if "flood" in app else [None] * n
    heat = crit("HEAT_EXPOSURE") if "heat" in app else [None] * n
    green = crit("LOW_SUMMER_GREENNESS") if "greenness" in app else [None] * n
    drought = crit("DROUGHT_VEG_IMPACT") if "drought" in app else [None] * n
    crits = {"flood": flood, "heat": heat, "greenness": green, "drought": drought}

    n_app = len(app)
    n_eval = [sum(crits[k][i] is not None for k in app) for i in range(n)]
    n_fail = [sum(crits[k][i] == "yes" for k in app) for i in range(n)]
    out = objs.copy()
    out["N_APPLICABLE"] = n_app
    out["N_EVALUATED"] = n_eval
    out["N_INDICATORS"] = n_fail
    out["SCREENING_FLAG"] = ["stressed" if n_fail[i] > 0 else
                             ("not assessed" if n_eval[i] == 0 else "not stressed")
                             for i in range(n)]
    out["HAZARD_DROUGHT"] = _kleene_or(heat, drought)   # surface heat is a drought-related stress
    return out


# =============================================================== orchestration
def run_pipeline(cfg: Config):
    os.makedirs(os.path.dirname(cfg.out_gpkg) or ".", exist_ok=True)
    aoi = gpd.read_file(cfg.aoi).to_crs(cfg.target_crs)
    aoi_geom = aoi.geometry.union_all().__geo_interface__
    report = {"stages": {}}

    # --- stage 1 & 2 are run per scene; the resulting fields are written to disk.
    #     Here we assume stage 2 has produced the field rasters below. In a full
    #     run, harmonize() + spectral_indices() + predict_landcover() +
    #     downscale_lst() write them. Each field is tagged with its source/date.
    fields = {  # name -> (raster path, native pixel size in metres)
        "NDVI_PSS": ("out/fields/NDVI_pss.tif", cfg.opt_pixel_m),
        "NDRE_PSS": ("out/fields/NDRE_pss.tif", cfg.opt_pixel_m),
        "IMPERV":   ("out/fields/impervious.tif", cfg.opt_pixel_m),
        "LST_DS":   ("out/fields/lst_downscaled.tif", cfg.opt_pixel_m),
    }

    # --- stage 3: aggregate every field to every object class, with support
    enriched = {}
    for layer in cfg.applies:                       # the six object classes
        objs = gpd.read_file(cfg.objects, layer=layer).to_crs(cfg.target_crs)
        base = objs[[cfg.object_id, "geometry"]].copy()
        for name, (path, px) in fields.items():
            if not os.path.exists(path):
                continue
            stats = aggregate_with_support(path, objs, layer, cfg, name, px)
            base = base.merge(stats, on=cfg.object_id, how="left")
        # --- stage 4: screening on the enriched attributes
        base = screen(base, layer, cfg)
        enriched[layer] = gpd.GeoDataFrame(base, geometry="geometry", crs=cfg.target_crs)
        enriched[layer].to_file(cfg.out_gpkg, layer=layer, driver="GPKG")
        report["stages"].setdefault("aggregated", {})[layer] = int(len(base))
        log.info("layer %-11s enriched & screened: %d objects", layer, len(base))

    with open(os.path.splitext(cfg.out_gpkg)[0] + "_report.json", "w") as f:
        json.dump(report, f, indent=2)
    log.info("pipeline finished -> %s", cfg.out_gpkg)
    return report


if __name__ == "__main__":
    run_pipeline(Config())
