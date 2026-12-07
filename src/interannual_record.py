# -*- coding: utf-8 -*-
"""
Interannual record of vegetation stress, 2018-2025 (Section 3.3.3)
==================================================================
Sentinel-2 is the only source in the catalogue with a long, regular revisit and
the short-wave infrared band that NDMI requires, so the temporal dimension of
the twin rests on it alone.

For every summer t in 2018-2025 and every object, the drought criterion (iv) is
evaluated with a leave-one-out baseline (the other seven summers). The record
stores, per object, the years in which the vegetation of its declared zone was
under stress, and, per class, the share of objects under stress in each year.
For buildings the zone is the 30 m ring, so the record covers every class.

No year is designated in advance. The median April and August NDVI of every
summer are stored as well, so that a large seasonal loss after an exceptionally
green spring (as in 2025) can be told apart from a poor season throughout (as
in 2022): the criterion detects seasonal vegetation stress, not its cause.
"""
from __future__ import annotations
import os, json
import numpy as np
import pandas as pd
import geopandas as gpd
from pipeline import Config, YEARS, S2_RECORD, aggregate_with_support, robust_z_leave_one_out

CLASSES_RECORD = ("buildings", "vegetation", "pedestrian_areas", "land_use")


def record_for_class(cfg: Config, layer: str) -> tuple[pd.DataFrame, dict]:
    objs = gpd.read_file(cfg.objects, layer=layer).to_crs(cfg.target_crs)
    vals = {}
    for idx in ("ndvi", "ndmi"):
        for y in YEARS:
            for m in ("apr", "aug"):
                p = S2_RECORD.format(index=idx, year=y, month=m)
                vals[(idx, y, m)] = aggregate_with_support(p, objs, layer, cfg, "v", 10.0)["v"].to_numpy()
    dec = {idx: pd.DataFrame({y: vals[(idx, y, "apr")] - vals[(idx, y, "aug")] for y in YEARS})
           for idx in ("ndvi", "ndmi")}
    out = objs[[cfg.object_id]].copy()
    share = {}
    for y in YEARS:
        z1 = robust_z_leave_one_out(dec["ndvi"], y)
        z2 = robust_z_leave_one_out(dec["ndmi"], y)
        ok = vals[("ndvi", y, "apr")] > cfg.th_spring_ndvi
        stress = (z1 >= cfg.th_drought_z) & (z2 >= cfg.th_drought_z) & ok
        out[f"STRESS_{y}"] = stress.astype(int).to_numpy()
        share[y] = round(100.0 * float(stress.mean()), 1)
    out["N_STRESS_YEARS"] = out[[f"STRESS_{y}" for y in YEARS]].sum(axis=1)
    medians = {y: {"ndvi_apr": float(np.nanmedian(vals[("ndvi", y, "apr")])),
                   "ndvi_aug": float(np.nanmedian(vals[("ndvi", y, "aug")]))} for y in YEARS}
    return out, {"share_under_stress_pct": share, "median_ndvi": medians}


def run(cfg: Config) -> dict:
    os.makedirs("out", exist_ok=True)
    summary = {}
    frames = []
    for layer in CLASSES_RECORD:
        df, s = record_for_class(cfg, layer)
        df.insert(0, "CLASS", layer)
        frames.append(df); summary[layer] = s
    pd.concat(frames).to_csv("out/interannual_record.csv", index=False)
    with open("out/interannual_record_summary.json", "w") as f:
        json.dump(summary, f, indent=2)
    return summary


if __name__ == "__main__":
    run(Config())
