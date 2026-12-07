# -*- coding: utf-8 -*-
"""
Catalogue-driven enrichment
===========================
Turns the lab's living geodata catalogue (Catalogo_geodati) into the control
layer of the enrichment pipeline: the catalogue is READ, the datasets relevant to
each situational-awareness theme are SELECTED automatically, and each one is
ATTACHED to the single city object model with a declared support.

When the lab updates the catalogue (adds a layer, bumps a version, retires an
entry), re-running this driver picks the change up with no code change. This is
the automation Sona asked for: "take automatically what is needed, enrich with
other data, attach everything to one model."

Situational awareness (Chapter 2 / OEI-F, Endsley 1995):
    perception    -> the attached object attributes (what is sensed, steps 2-3)
    comprehension -> the screening flags (what it means, step 4)
    projection    -> out of scope (no forecasting), by design.

Selection is transparent. If the catalogue carries an `sa_theme` column filled
by the lab, it is used directly; otherwise the rule table below assigns a theme
from the entry's category and title, and the assignment can be inspected.

Depends on pipeline.py for the declared-support aggregation.
"""
from __future__ import annotations
import os, re
import numpy as np
import pandas as pd
import geopandas as gpd
from pipeline import Config, aggregate_with_support

# ---- transparent fallback mapping: situational-awareness theme <- category/title
THEME_RULES = {
    "heat":       ["thermal", "termic", "lst", "temperatur", "sdgsat", "digi-therm"],
    "greenness":  ["ndvi", "vegeta", "alber", "bosco", "verde", "canopy",
                   "planetscope", "satellitare"],
    "drought":    ["ndmi", "ndwi", "moisture", "drought", "vci"],
    "flood":      ["pgra", "flood", "argine", "idraul", "bagnata", "specchio",
                   "invaso", "hazard", "acqua"],
    "stormwater": ["drenagg", "deflus", "fogna", "regolazione"],
    "terrain":    ["dtm", "dsm", "lidar", "hand", "forma_naturale", "terreno"],
}
RASTER_CATS = {"Immagine satellitare", "elaborazione dati lidar"}


# ----------------------------------------------------------------- read + tag
def load_catalogue(path: str, layer: str | None = None) -> gpd.GeoDataFrame:
    """Read the catalogue (GeoPackage or CSV). Each row describes one dataset."""
    if path.lower().endswith((".gpkg", ".geojson", ".shp")):
        return gpd.read_file(path, layer=layer)
    return pd.read_csv(path)


def tag_themes(cat: pd.DataFrame) -> pd.DataFrame:
    """Add `sa_theme` if absent, from category + title keywords. Transparent."""
    if "sa_theme" in cat.columns and cat["sa_theme"].notna().any():
        return cat
    def theme_of(row):
        text = f"{row.get('categoria','')} {row.get('titolo','')}".lower()
        hits = [t for t, kws in THEME_RULES.items() if any(k in text for k in kws)]
        return ",".join(hits) if hits else None
    cat = cat.copy()
    cat["sa_theme"] = cat.apply(theme_of, axis=1)
    return cat


def select_active(cat: pd.DataFrame, themes: set[str] | None = None) -> pd.DataFrame:
    """Keep active datasets (stato) whose theme is in `themes` (all if None)."""
    sel = cat.copy()
    if "stato" in sel.columns:
        bad = sel["stato"].astype(str).str.lower().isin(["retired", "deprecated", "obsolete"])
        sel = sel[~bad]
    sel = sel[sel["sa_theme"].notna()]
    if themes is not None:
        sel = sel[sel["sa_theme"].apply(lambda s: bool(set(str(s).split(",")) & themes))]
    return sel


# -------------------------------------------------------------- attach methods
def _resolve(entry: pd.Series, root: str) -> str:
    rel = str(entry.get("percorso_rel", "")).strip().strip('"')
    return os.path.join(root, rel) if root and rel else rel


def attach_vector(src_path: str, objects: gpd.GeoDataFrame, cfg: Config,
                  name: str, method: str) -> pd.DataFrame:
    """Attach a vector dataset to the objects.
       overlap  -> share (%) of each object covered (hazard/water/green polygons)
       distance -> distance to the nearest feature (stations, drainage lines)
    """
    v = gpd.read_file(src_path).to_crs(cfg.target_crs)
    out = objects[[cfg.object_id]].copy()
    if method == "distance":
        joined = gpd.sjoin_nearest(objects[[cfg.object_id, "geometry"]],
                                   v[["geometry"]], distance_col=f"{name}_DIST_M")
        out = joined.groupby(cfg.object_id)[f"{name}_DIST_M"].min().reset_index()
    else:  # overlap percentage
        u = v.union_all()
        area = objects.geometry.area.replace(0, np.nan)
        inter = objects.geometry.intersection(u).area
        out[f"{name}_PCT"] = (100.0 * inter / area).round(2).values
    return out


def ingest_entry(entry: pd.Series, objects: gpd.GeoDataFrame, cfg: Config,
                 root: str, layer: str) -> pd.DataFrame | None:
    """Dispatch one catalogue entry to the right attach method, by its type."""
    path = _resolve(entry, root)
    if not path or not os.path.exists(path):
        return None
    name = re.sub(r"[^A-Za-z0-9]+", "_", str(entry.get("titolo", "ds")))[:28].upper()
    cat = str(entry.get("categoria", ""))
    theme = str(entry.get("sa_theme", ""))
    if cat in RASTER_CATS or str(entry.get("formato", "")).lower() in {"tif", "tiff", "img"}:
        # raster -> declared-support zonal statistics (perception layer)
        px = float(entry.get("risoluzione_m", 10.0) or 10.0)   # native pixel size from the catalogue
        return aggregate_with_support(path, objects, layer, cfg, name, px)
    # vector: hazard / water / green -> overlap; points / lines -> distance
    method = "distance" if theme in {"stormwater"} or "stazion" in name.lower() else "overlap"
    return attach_vector(path, objects, cfg, name, method)


# -------------------------------------------------------------- orchestration
def run_catalogue_enrichment(catalogue_path: str, data_root: str, cfg: Config,
                             themes: set[str] | None = None) -> dict:
    """Read the catalogue -> select relevant active datasets -> attach each to
    the one object model with declared support -> write the enriched model.

    `themes` lets you restrict to the situational-awareness themes you want
    (e.g. {"flood","heat","drought","greenness"}); None = everything tagged.
    """
    cat = tag_themes(load_catalogue(catalogue_path))
    sel = select_active(cat, themes)
    manifest = []
    out_layers = {}
    for layer in cfg.applies:                       # the one object model, by class
        objects = gpd.read_file(cfg.objects, layer=layer).to_crs(cfg.target_crs)
        base = objects[[cfg.object_id, "geometry"]].copy()
        for _, entry in sel.iterrows():
            res = ingest_entry(entry, objects, cfg, data_root, layer)
            if res is None:
                continue
            base = base.merge(res, on=cfg.object_id, how="left")
            manifest.append({"layer": layer, "dataset": entry.get("titolo"),
                             "theme": entry.get("sa_theme"),
                             "version": entry.get("versione")})
        out_layers[layer] = gpd.GeoDataFrame(base, geometry="geometry", crs=cfg.target_crs)
        out_layers[layer].to_file(cfg.out_gpkg, layer=layer, driver="GPKG")
    # a manifest records exactly which catalogue version produced this model
    pd.DataFrame(manifest).to_csv(os.path.splitext(cfg.out_gpkg)[0] + "_catalogue_manifest.csv",
                                  index=False)
    return {"datasets_selected": int(len(sel)), "attachments": len(manifest)}


if __name__ == "__main__":
    cfg = Config()
    run_catalogue_enrichment(
        catalogue_path="data/Catalogo_geodati.gpkg",
        data_root="data/GPKG_finale",
        cfg=cfg,
        themes={"flood", "heat", "drought", "greenness", "stormwater", "terrain"},
    )
