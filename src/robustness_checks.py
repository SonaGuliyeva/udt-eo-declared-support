# -*- coding: utf-8 -*-
"""
Two robustness checks of the 2025 screening (Section 3.3)
=========================================================
1. Drought norm without the two stressed summers.
   The drought criterion uses a leave-one-out norm: for target summer t the
   median April-to-August decline over the other seven summers of 2018-2025.
   Here 2022 and 2025 are both removed from the norm of every summer, so that
   neither can raise the other's baseline. The script reports, per class, the
   objects flagged with each norm and the share under stress in every summer.

2. Low summer greenness at the Sentinel-2 pixel size.
   The low-greenness criterion flags many more objects with Sentinel-2 (10 m)
   than with PlanetScope (3 m) in the same summer. To tell pixel size from
   sensor, the PlanetScope red and NIR reflectance of 15 August 2025 are
   averaged onto a 10 m grid aligned with the UTM 10 m grid, NDVI is recomputed,
   and the criterion (August NDVI < 0.15, measured values only) is applied to
   the objects that Sentinel-2 measures, with the PlanetScope 3 m field as well.

Result for Turin (dissertation, Chapter 3):
  1. flagged for drought impact, leave-one-out -> leave-both-out:
     2025: 644 -> 779, 2022: 869 -> 960; 92% and 94% of the leave-one-out flags
     remain; 2022 and 2025 keep the highest shares of vegetation objects and
     land-use areas under stress (24.1-30.4% against 3.7-20.6%). The leave-one-out
     counts reproduce the stored flags of vegetation objects and land-use areas
     exactly in 2022 and for 99.8% of them in 2025.
  2. of the 415 buildings, pedestrian areas and land-use areas flagged with
     Sentinel-2, PlanetScope flags 54 at 3 m and 55 at 10 m: the difference is
     due to the sensors (spectral response, calibration, date), not pixel size.

PlanetScope imagery is under a commercial licence and is not redistributed.

Usage:
  python robustness_checks.py norm  OBJECTS.gpkg S2_FIELDS_DIR
  python robustness_checks.py ps10m OBJECTS.gpkg PSSCENE_DIR [DATE=20250815]

S2_FIELDS_DIR holds {ndvi,ndmi}_{year}_{APR,AUG}.tif, the Sentinel-2 index
rasters of the analysis, each on its delivered grid (7.18 m; April 2022 on
14.4 m). Where a native-grid copy {index}_{year}_{month}_native*.tif exists (as
for April 2022 in the published raster fields), it is used instead: the 7.18 m
copy changes the zonal means of small objects and, through the norm, every
year's anomaly. PSSCENE_DIR holds the *_AnalyticMS_SR_8b_clip.tif and *_udm2_clip.tif
tiles of the date.
"""
from __future__ import annotations
import sys, glob, os
import numpy as np
import pandas as pd
import geopandas as gpd

YEARS = list(range(2018, 2026))
TH = 0.15            # spring NDVI (drought) and August NDVI (greenness)
TH_Z = 1.0
RING_M = 30.0        # buildings: 30 m ring; roads: 30 m buffer of the centre line


def zones(g: gpd.GeoDataFrame, layer: str) -> gpd.GeoDataFrame:
    z = g[["geometry"]].copy()
    if layer == "buildings":
        z["geometry"] = g.geometry.buffer(RING_M).difference(g.geometry)
    elif g.geom_type.str.contains("Line").any():
        z["geometry"] = g.geometry.buffer(RING_M)
    return z


def zonal_mean(raster: str, z: gpd.GeoDataFrame) -> np.ndarray:
    from exactextract import exact_extract
    import rasterio
    with rasterio.open(raster) as s:
        crs = s.crs
    return exact_extract(raster, z.to_crs(crs), ["mean"], output="pandas")["mean"].to_numpy()


def robust_z(decline: pd.DataFrame, t: int, exclude: list[int]) -> pd.Series:
    base = decline.drop(columns=sorted(set(exclude)))
    med = base.median(axis=1)
    mad = base.sub(med, axis=0).abs().median(axis=1) * 1.4826
    return (decline[t] - med) / mad.replace(0, np.nan)


def field_path(fields: str, index: str, year: int, month: str) -> str:
    """Prefer a native-grid copy (e.g. ndvi_2022_APR_native14m.tif) where one exists."""
    native = glob.glob(os.path.join(fields, f"{index}_{year}_{month}_native*.tif"))
    return native[0] if native else os.path.join(fields, f"{index}_{year}_{month}.tif")


def check_norm(objects: str, fields: str, layers=("vegetation", "land_use", "roads_82")) -> None:
    tot = {}
    for layer in layers:
        g = gpd.read_file(objects, layer=layer)
        z = zones(g, layer)
        v = {(i, y, m): zonal_mean(field_path(fields, i, y, m), z)
             for i in ("ndvi", "ndmi") for y in YEARS for m in ("APR", "AUG")}
        dec = {i: pd.DataFrame({y: v[(i, y, "APR")] - v[(i, y, "AUG")] for y in YEARS})
               for i in ("ndvi", "ndmi")}
        share = {}
        for mode in ("leave_one_out", "leave_both_out"):
            row = {}
            for t in YEARS:
                ex = [t] if mode == "leave_one_out" else [t, 2022, 2025]
                f = ((robust_z(dec["ndvi"], t, ex) >= TH_Z) & (robust_z(dec["ndmi"], t, ex) >= TH_Z)
                     & (v[("ndvi", t, "APR")] > TH))
                row[t] = f.to_numpy()
            share[mode] = row
        for t in (2022, 2025):
            a, b = share["leave_one_out"][t], share["leave_both_out"][t]
            print(f"{layer:12s} {t}: leave-one-out {a.sum():4d}  leave-both-out {b.sum():4d}  kept {(a & b).sum():4d}")
            k = tot.setdefault(t, [0, 0, 0]); k[0] += a.sum(); k[1] += b.sum(); k[2] += (a & b).sum()
        for mode, row in share.items():
            print(f"   {mode:15s} share under stress (%):",
                  {t: round(100 * float(f.mean()), 1) for t, f in row.items()})
    for t, (a, b, k) in tot.items():
        print(f"TOTAL {t}: {a} -> {b}, {100 * k / a:.0f}% of the leave-one-out flags remain")


def ps_ndvi_fields(psdir: str, date: str, out3: str, out10: str) -> None:
    import rasterio
    from rasterio.merge import merge
    from rasterio.warp import reproject, Resampling
    from rasterio.transform import from_origin
    srs = sorted(glob.glob(os.path.join(psdir, f"{date}*_AnalyticMS_SR_8b_clip.tif")))
    tmp = []
    for i, sp in enumerate(srs):
        up = sp.replace("_AnalyticMS_SR_8b_clip.tif", "_udm2_clip.tif")
        with rasterio.open(sp) as s:
            prof = s.profile
            G, R, RE, N = (s.read(b).astype("float32") for b in (4, 6, 7, 8))
        with rasterio.open(up) as u:
            clear = u.read(1) == 1
        ok = clear & (N > 0) & (R > 0) & (G > 0) & (RE > 0)
        ndvi = np.where(ok & (N + R > 0), (N - R) / np.where(N + R > 0, N + R, 1), np.nan)
        prof.update(count=3, dtype="float32", nodata=np.nan)
        p = f"{out3}.tile{i}.tif"
        with rasterio.open(p, "w", **prof) as d:
            d.write(np.stack([ndvi, np.where(ok, R, np.nan), np.where(ok, N, np.nan)]).astype("float32"))
        tmp.append(p)
    srcs = [rasterio.open(p) for p in tmp]
    arr, tr = merge(srcs, method="first", nodata=np.nan)
    crs = srcs[0].crs
    p3 = srcs[0].profile; p3.update(height=arr.shape[1], width=arr.shape[2], transform=tr, count=1)
    with rasterio.open(out3, "w", **p3) as d:
        d.write(arr[0], 1)
    # 10 m grid aligned with the UTM 10 m grid; exact area averaging of reflectance
    x0, y1 = np.floor(tr.c / 10) * 10, np.ceil(tr.f / 10) * 10
    W = int(np.ceil((tr.c + arr.shape[2] * tr.a - x0) / 10))
    H = int(np.ceil((y1 - (tr.f + arr.shape[1] * tr.e)) / 10))
    t10 = from_origin(x0, y1, 10, 10)
    band = {}
    for k, b in (("red", 1), ("nir", 2)):
        dst = np.full((H, W), np.nan, "float32")
        reproject(arr[b], dst, src_transform=tr, src_crs=crs, dst_transform=t10, dst_crs=crs,
                  resampling=Resampling.average, src_nodata=np.nan, dst_nodata=np.nan)
        band[k] = dst
    nd10 = (band["nir"] - band["red"]) / (band["nir"] + band["red"])
    p10 = dict(p3); p10.update(height=H, width=W, transform=t10)
    with rasterio.open(out10, "w", **p10) as d:
        d.write(nd10.astype("float32"), 1)
    for s in srcs:
        s.close()
    for p in tmp:
        os.remove(p)


def check_ps10m(objects: str, psdir: str, date: str = "20250815",
                layers=("buildings", "squares", "land_use")) -> None:
    out3, out10 = f"ps_ndvi_{date}_3m.tif", f"ps_ndvi_{date}_10m.tif"
    ps_ndvi_fields(psdir, date, out3, out10)
    tot = np.zeros(3, int)
    for layer in layers:
        g = gpd.read_file(objects, layer=layer)
        z = zones(g, layer)
        s2_measured = (g["NPIX_S2_10M"] >= 1).to_numpy()
        s2 = s2_measured & (g["NDVI_AUG_25"] < TH).to_numpy()
        p3 = s2_measured & (zonal_mean(out3, z) < TH)
        p10 = s2_measured & (zonal_mean(out10, z) < TH)
        r = np.array([s2.sum(), p3.sum(), p10.sum()])
        tot += r
        print(f"{layer:12s} Sentinel-2 10 m {r[0]:4d}  PlanetScope 3 m {r[1]:4d}  PlanetScope 10 m {r[2]:4d}")
    print(f"TOTAL        Sentinel-2 10 m {tot[0]:4d}  PlanetScope 3 m {tot[1]:4d}  PlanetScope 10 m {tot[2]:4d}")


if __name__ == "__main__":
    if len(sys.argv) < 4 or sys.argv[1] not in ("norm", "ps10m"):
        sys.exit(__doc__)
    if sys.argv[1] == "norm":
        check_norm(sys.argv[2], sys.argv[3])
    else:
        check_ps10m(sys.argv[2], sys.argv[3], *(sys.argv[4:5]))
