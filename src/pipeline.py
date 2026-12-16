# -*- coding: utf-8 -*-
"""
Catalogue-driven enrichment pipeline with declared support
==========================================================
Integrates multi-source Earth observation (EO) data into the objects of a
CityGML-based urban digital twin and screens them for environmental stress,
in one automated pass (Guliyeva et al., IAC 2026; PhD thesis, Chapter 3).

Four steps:
    1. Harmonisation ........ common CRS (ETRS89 / UTM 32N), clip to the area of
                              interest, cloud mask, acquisition date per layer
    2. Perception ........... spectral indices (NDVI, NDWI, NDMI, NDRE), land
                              surface temperature (LST) fields, drought anomaly
    3. Object aggregation ... zonal statistics with DECLARED SUPPORT
                              (ZONE_TYPE, NPIX, SUPPORT = measured / context)
    4. Screening ............ four explicit, rule-based criteria framed by the
                              components of disaster risk

Integration principle: each criterion is taken from the source whose strength
suits it. Two configurations are provided (see SNAPSHOTS):

    "2025"  integrated snapshot  - surface heat from the airborne thermal day
                                   survey (~1 m), low summer greenness from
                                   PlanetScope (~3 m), drought impact from the
                                   Sentinel-2 record, flood exposure from PGRA
    "2022"  open-data reference  - configuration of the published IAC 2026
                                   study: heat from SDGSAT-1 (30 m), greenness
                                   and drought from Sentinel-2 (10 m), PGRA

The screening logic is explicit: the reason an object is flagged can be read
directly from its attributes. No machine learning is used.

Author: Sona Guliyeva - PhD, Politecnico di Torino.
"""
from __future__ import annotations
import os, json, logging, argparse
from dataclasses import dataclass, field
import numpy as np
import pandas as pd
import geopandas as gpd
import rasterio
from rasterio.warp import reproject, calculate_default_transform, Resampling
from rasterio.mask import mask as rio_mask

log = logging.getLogger("pipeline")
logging.basicConfig(level=logging.INFO, format="%(asctime)s  %(message)s")

CLASSES = ("buildings", "vegetation", "pedestrian_areas", "land_use", "water", "bridges")


# ======================================================================= CONFIG
@dataclass
class Config:
    target_crs: str = "EPSG:25832"                 # ETRS89 / UTM zone 32N
    aoi: str = "data/study_area.gpkg"
    objects: str = "data/ch3_turin_objects.gpkg"   # object classes of the city model
    roads: str = "data/roads_82.gpkg"              # 82 road segments: heat reference set
    pgra: str = "data/pgra_medium_probability.gpkg"
    object_id: str = "gml_id"
    out_gpkg: str = "out/objects_enriched.gpkg"
    building_ring_m: float = 30.0                  # buildings are sampled on a 30 m ring

    # screening thresholds (Section 3.2.5)
    th_ndvi_green: float = 0.15     # (i)  low summer greenness: August NDVI below
    th_flood_pct: float = 10.0      # (ii) flood exposure: share of object in PGRA (%)
    th_lst_quantile: float = 0.75   # (iii) surface heat: upper quartile of the road segments
    th_drought_z: float = 1.0       # (iv) drought impact: robust z on NDVI AND NDMI
    th_spring_ndvi: float = 0.15    # (iv) applies only where April NDVI is above

    # which criteria apply to which class
    applies: dict = field(default_factory=lambda: {
        "buildings":        {"flood", "heat", "greenness"},
        "vegetation":       {"flood", "heat", "drought"},
        "pedestrian_areas": {"flood", "heat", "greenness"},
        "land_use":         {"flood", "heat", "greenness", "drought"},
        "water":            {"flood"},
        "bridges":          {"flood"},
    })


# Each criterion is taken from the source best suited to it. Paths point to the
# field rasters written by the perception step; pixel_m is the native support.
SNAPSHOTS = {
    "2025": {
        "label": "integrated snapshot, summer 2025",
        "LST":       {"path": "out/fields/lst_airborne_day_20250815.tif", "pixel_m": 1.0,
                      "source": "Airborne thermal (IGI Dual Digi-THERM), day 15 Aug 2025"},
        "NDVI_AUG":  {"path": "out/fields/ndvi_planetscope_20250815.tif", "pixel_m": 3.0,
                      "source": "PlanetScope 8-band SR, 15 Aug 2025"},
        "drought_year": 2025,
    },
    "2022": {
        "label": "open-data reference, summer 2022 (published IAC 2026 configuration)",
        "LST":       {"path": "out/fields/lst_sdgsat1_20220722.tif", "pixel_m": 30.0,
                      "source": "SDGSAT-1 TIS, split-window, 22 Jul 2022"},
        "NDVI_AUG":  {"path": "out/fields/ndvi_s2_2022_aug.tif", "pixel_m": 10.0,
                      "source": "Sentinel-2 L2A, August 2022"},
        "drought_year": 2022,
    },
}
# Sentinel-2 April and August indices for every summer 2018-2025 (drought record)
S2_RECORD = "out/fields/s2_{index}_{year}_{month}.tif"   # index: ndvi|ndmi, month: apr|aug
YEARS = tuple(range(2018, 2026))


# ============================================================ STAGE 1  harmonise
def harmonise(src_path: str, cfg: Config, aoi_geom) -> tuple[np.ndarray, dict]:
    """Reproject to the common CRS and clip to the area of interest."""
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
    mem = rasterio.io.MemoryFile()
    with mem.open(**prof) as ds:
        ds.write(out)
        clipped, tr = rio_mask(ds, [aoi_geom], crop=True)
    prof.update(height=clipped.shape[1], width=clipped.shape[2], transform=tr)
    return clipped, prof


def s2_clear_mask(scl: np.ndarray) -> np.ndarray:
    """Sen2Cor scene classification: keep vegetation, bare soil, water, unclassified."""
    return np.isin(scl, [4, 5, 6, 7])


def planetscope_clear_mask(udm2_band1: np.ndarray) -> np.ndarray:
    """PlanetScope usable-data mask: band 1 == 1 marks a clear pixel."""
    return udm2_band1 == 1


# ========================================================= STAGE 2  perception
def normalized_difference(a: np.ndarray, b: np.ndarray) -> np.ndarray:
    a = a.astype("float32"); b = b.astype("float32")
    out = np.full(a.shape, np.nan, "float32")
    den = a + b; m = den != 0
    out[m] = (a[m] - b[m]) / den[m]
    return out


def indices(bands: dict) -> dict:
    """NDVI (Rouse), NDWI (McFeeters), NDMI (Gao), NDRE where the bands exist.
    `bands` maps green/red/rededge/nir/swir to arrays already cloud-masked."""
    out = {}
    if {"nir", "red"} <= bands.keys():     out["NDVI"] = normalized_difference(bands["nir"], bands["red"])
    if {"green", "nir"} <= bands.keys():   out["NDWI"] = normalized_difference(bands["green"], bands["nir"])
    if {"nir", "swir"} <= bands.keys():    out["NDMI"] = normalized_difference(bands["nir"], bands["swir"])
    if {"nir", "rededge"} <= bands.keys(): out["NDRE"] = normalized_difference(bands["nir"], bands["rededge"])
    return out


def robust_z_leave_one_out(decline: pd.DataFrame, target_year: int) -> pd.Series:
    """Drought anomaly of each object's April-to-August decline.

    `decline` has one column per year (D = April value - August value). For the
    target summer t the norm is the median decline over the OTHER summers, so the
    target year never enters its own baseline:
        z = (D_t - median) / (1.4826 * MAD)
    """
    base = decline.drop(columns=[target_year])
    med = base.median(axis=1)
    mad = base.sub(med, axis=0).abs().median(axis=1) * 1.4826
    return (decline[target_year] - med) / mad.replace(0, np.nan)


# =============================================== STAGE 3  aggregation + support
def zone_geometry(objs: gpd.GeoDataFrame, layer: str, cfg: Config) -> gpd.GeoDataFrame:
    """Buildings: 30 m ring around the footprint (several pixels contribute and the
    roof does not dominate). Area classes: the object polygon."""
    z = objs.copy()
    if layer == "buildings":
        z["geometry"] = objs.geometry.buffer(cfg.building_ring_m).difference(objs.geometry)
        z["ZONE_TYPE"] = f"ring_{int(cfg.building_ring_m)}m"
    else:
        z["ZONE_TYPE"] = "polygon"
    return z


def aggregate_with_support(raster: str, objs: gpd.GeoDataFrame, layer: str, cfg: Config,
                           name: str, pixel_m: float, stat: str = "mean") -> pd.DataFrame:
    """Zonal statistic of a field over each object's declared zone.

    Returns <name>, NPIX_<name> (pixels of this sensor the zone covers) and
    SUPPORT_<name> = 'measured' if the zone covers at least one whole pixel,
    'context' otherwise (the value then describes the object's surroundings).
    """
    from exactextract import exact_extract
    z = zone_geometry(objs, layer, cfg)
    res = exact_extract(raster, z, [stat, "count"], include_cols=[cfg.object_id], output="pandas")
    res = res.rename(columns={stat: name, "count": f"NPIX_{name}"})
    res[f"SUPPORT_{name}"] = np.where(res[f"NPIX_{name}"] >= 1.0, "measured", "context")
    res["ZONE_TYPE"] = z["ZONE_TYPE"].iloc[0] if len(z) else None
    return res[[cfg.object_id, "ZONE_TYPE", name, f"NPIX_{name}", f"SUPPORT_{name}"]]


def overlap_pct(objs: gpd.GeoDataFrame, hazard: gpd.GeoDataFrame) -> np.ndarray:
    """Share (%) of each object inside the hazard polygons (exact for vectors)."""
    u = hazard.union_all()
    area = objs.geometry.area.replace(0, np.nan)
    return (100.0 * objs.geometry.intersection(u).area / area).to_numpy()


# ========================================================== STAGE 4  screening
def heat_threshold(cfg: Config, lst_raster: str, pixel_m: float) -> float:
    """Upper quartile of the LST of the 82 road segments within the same scene
    (a relative threshold: systematic retrieval error largely cancels)."""
    roads = gpd.read_file(cfg.roads).to_crs(cfg.target_crs)
    v = aggregate_with_support(lst_raster, roads, "roads", cfg, "LST", pixel_m)["LST"]
    return float(np.nanquantile(v, cfg.th_lst_quantile))


def criteria(df: pd.DataFrame, layer: str, cfg: Config, t_heat: float) -> pd.DataFrame:
    """Evaluate the four criteria. Each is 'yes' / 'no', or None where it does
    not apply to the class or its input is missing. Surface heat and low
    greenness are evaluated only on measured values (the zone covers at least
    one whole pixel); a context value leaves the criterion not evaluated. The
    drought criterion compares each zone with its own record and also uses
    context values."""
    app = cfg.applies[layer]
    def tri(cond, ok):
        return [("yes" if c else "no") if o else None for c, o in zip(cond, ok)]
    def measured(name):
        col = f"SUPPORT_{name}"
        return df[col].eq("measured") if col in df else pd.Series(True, index=df.index)
    out = pd.DataFrame(index=df.index)
    if "greenness" in app and "NDVI_AUG" in df:
        out["GREEN"] = tri(df["NDVI_AUG"] < cfg.th_ndvi_green, df["NDVI_AUG"].notna() & measured("NDVI_AUG"))
    if "flood" in app and "PGRA_PCT" in df:
        out["FLOOD"] = tri(df["PGRA_PCT"] >= cfg.th_flood_pct, df["PGRA_PCT"].notna())
    if "heat" in app and "LST" in df:
        out["HEAT"] = tri(df["LST"] > t_heat, df["LST"].notna() & measured("LST"))
    if "drought" in app and {"Z_NDVI", "Z_NDMI", "NDVI_APR"} <= set(df.columns):
        ok = df[["Z_NDVI", "Z_NDMI"]].notna().all(axis=1) & (df["NDVI_APR"] > cfg.th_spring_ndvi)
        out["DROUGHT"] = tri((df["Z_NDVI"] >= cfg.th_drought_z) & (df["Z_NDMI"] >= cfg.th_drought_z), ok)
    for k in ("GREEN", "FLOOD", "HEAT", "DROUGHT"):
        if k not in out:
            out[k] = None
    return out


def screen(df: pd.DataFrame, layer: str, cfg: Config, t_heat: float) -> pd.DataFrame:
    """An object is 'stressed' if it fails at least one applicable criterion,
    'not stressed' if criteria were evaluated and none failed, and 'not assessed'
    if no applicable criterion could be evaluated (never reported as safe)."""
    c = criteria(df, layer, cfg, t_heat)
    out = pd.concat([df, c], axis=1)
    out["N_APPLICABLE"] = len(cfg.applies[layer])
    out["N_EVALUATED"] = c.notna().sum(axis=1)
    out["N_INDICATORS"] = (c == "yes").sum(axis=1)
    out["SCREENING_FLAG"] = np.where(out["N_INDICATORS"] > 0, "stressed",
                                     np.where(out["N_EVALUATED"] == 0, "not assessed", "not stressed"))
    return out


# =============================================================== orchestration
def drought_fields(objs, layer, cfg, year) -> pd.DataFrame:
    """Robust z of the April-to-August decline of NDVI and NDMI for `year`."""
    res = objs[[cfg.object_id]].copy()
    for idx in ("ndvi", "ndmi"):
        dec = {}
        for y in YEARS:
            a = S2_RECORD.format(index=idx, year=y, month="apr")
            b = S2_RECORD.format(index=idx, year=y, month="aug")
            if not (os.path.exists(a) and os.path.exists(b)):
                continue
            va = aggregate_with_support(a, objs, layer, cfg, "v", 10.0)["v"].to_numpy()
            vb = aggregate_with_support(b, objs, layer, cfg, "v", 10.0)["v"].to_numpy()
            dec[y] = va - vb
            if idx == "ndvi" and y == year:
                res["NDVI_APR"] = va
        if year in dec and len(dec) >= 3:
            res[f"Z_{idx.upper()}"] = robust_z_leave_one_out(pd.DataFrame(dec), year).to_numpy()
    return res


def run(cfg: Config, snapshot: str = "2025") -> dict:
    snap = SNAPSHOTS[snapshot]
    os.makedirs(os.path.dirname(cfg.out_gpkg) or ".", exist_ok=True)
    out_path = cfg.out_gpkg.replace(".gpkg", f"_{snapshot}.gpkg")
    pgra = gpd.read_file(cfg.pgra).to_crs(cfg.target_crs)
    t_heat = heat_threshold(cfg, snap["LST"]["path"], snap["LST"]["pixel_m"])
    log.info("%s: heat threshold (road Q3) = %.2f degC", snap["label"], t_heat)
    report = {"snapshot": snap["label"], "heat_threshold_C": round(t_heat, 2),
              "sources": {k: v["source"] for k, v in snap.items() if isinstance(v, dict)},
              "classes": {}}
    for layer in cfg.applies:
        objs = gpd.read_file(cfg.objects, layer=layer).to_crs(cfg.target_crs)
        base = objs[[cfg.object_id, "geometry"]].copy()
        for name in ("LST", "NDVI_AUG"):
            f = snap[name]
            base = base.merge(aggregate_with_support(f["path"], objs, layer, cfg, name, f["pixel_m"]),
                              on=cfg.object_id, how="left", suffixes=("", "_dup"))
        base["PGRA_PCT"] = overlap_pct(objs, pgra)
        base = base.merge(drought_fields(objs, layer, cfg, snap["drought_year"]), on=cfg.object_id, how="left")
        base = base.loc[:, ~base.columns.str.endswith("_dup")]
        base["DATE_LST"], base["DATE_NDVI"] = snap["LST"]["source"], snap["NDVI_AUG"]["source"]
        res = screen(base, layer, cfg, t_heat)
        gpd.GeoDataFrame(res, geometry="geometry", crs=cfg.target_crs).to_file(out_path, layer=layer, driver="GPKG")
        report["classes"][layer] = {
            "objects": int(len(res)),
            "flagged": int((res["SCREENING_FLAG"] == "stressed").sum()),
            "not_assessed": int((res["SCREENING_FLAG"] == "not assessed").sum()),
            **{k.lower(): int((res[k] == "yes").sum()) for k in ("FLOOD", "HEAT", "GREEN", "DROUGHT")}}
        log.info("%-17s %s", layer, report["classes"][layer])
    with open(out_path.replace(".gpkg", "_report.json"), "w") as f:
        json.dump(report, f, indent=2)
    return report


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[1])
    ap.add_argument("--snapshot", choices=sorted(SNAPSHOTS), default="2025")
    run(Config(), ap.parse_args().snapshot)
