# -*- coding: utf-8 -*-
"""
Threshold sensitivity of the screening (Section 3.2.6)
======================================================
Thresholds are the main source of subjectivity in indicator-based screening.
Their influence is assessed on an enriched GeoPackage written by pipeline.py:

  * one-at-a-time (OAT): each threshold varied over a plausible range while the
    others stay at their baseline;
  * Monte Carlo: 2,000 runs with all thresholds sampled together from uniform
    distributions over the same ranges and random noise (sigma = 1 K) added to
    LST; the flagged set of each run is compared with the baseline set by the
    Jaccard index.

The heat threshold is varied as the quantile of the road-segment LST, so the
recorded threshold (HEAT_T) is re-derived for each quantile from the roads.
"""
from __future__ import annotations
import json, argparse
import numpy as np
import pandas as pd
import geopandas as gpd
from dataclasses import replace
from pipeline import Config, screen, CLASSES

RANGES = {"th_ndvi_green": (0.10, 0.25), "th_flood_pct": (1.0, 50.0),
          "th_lst_quantile": (0.60, 0.90), "th_drought_z": (0.5, 1.5)}


def flagged(layers: dict, cfg: Config, road_lst: np.ndarray, lst_noise: dict | None = None) -> set:
    t_heat = float(np.nanquantile(road_lst, cfg.th_lst_quantile))
    ids = set()
    for layer, df in layers.items():
        d = df.copy()
        if lst_noise is not None and "LST" in d:
            d["LST"] = d["LST"] + lst_noise[layer]
        s = screen(d, layer, cfg, t_heat)
        ids |= {(layer, i) for i in s.loc[s["SCREENING_FLAG"] == "stressed", cfg.object_id]}
    return ids


def jaccard(a: set, b: set) -> float:
    return len(a & b) / len(a | b) if (a | b) else 1.0


def run(enriched: str, road_lst_csv: str, n_mc: int = 2000, seed: int = 42) -> dict:
    cfg = Config()
    keep = ["LST", "NDVI_AUG", "PGRA_PCT", "Z_NDVI", "Z_NDMI", "NDVI_APR"]
    layers = {}
    for layer in CLASSES:
        g = gpd.read_file(enriched, layer=layer)
        layers[layer] = pd.DataFrame(g[[cfg.object_id] + [c for c in keep if c in g]])
    road_lst = pd.read_csv(road_lst_csv)["LST"].to_numpy()
    base = flagged(layers, cfg, road_lst)
    out = {"baseline_flagged": len(base), "oat": {}, "monte_carlo": {}}
    for k, (lo, hi) in RANGES.items():
        out["oat"][k] = [{"value": float(v), "flagged": len(s := flagged(layers, replace(cfg, **{k: float(v)}), road_lst)),
                          "jaccard": round(jaccard(base, s), 3)} for v in np.linspace(lo, hi, 9)]
    rng = np.random.default_rng(seed)
    J = []
    for _ in range(n_mc):
        c = replace(cfg, **{k: float(rng.uniform(lo, hi)) for k, (lo, hi) in RANGES.items()})
        noise = {l: rng.normal(0, 1.0, len(df)) for l, df in layers.items()}
        J.append(jaccard(base, flagged(layers, c, road_lst + rng.normal(0, 1.0, len(road_lst)), noise)))
    J = np.array(J)
    out["monte_carlo"] = {"runs": n_mc, "jaccard_median": round(float(np.median(J)), 3),
                          "jaccard_p05": round(float(np.quantile(J, 0.05)), 3),
                          "jaccard_p95": round(float(np.quantile(J, 0.95)), 3)}
    return out


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("enriched", help="GeoPackage written by pipeline.py")
    ap.add_argument("road_lst", help="CSV with the LST of the 82 road segments (column LST)")
    ap.add_argument("--runs", type=int, default=2000)
    a = ap.parse_args()
    print(json.dumps(run(a.enriched, a.road_lst, a.runs), indent=2))
