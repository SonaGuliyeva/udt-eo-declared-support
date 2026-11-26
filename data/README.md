# Data description and availability

This file documents the datasets used and produced by the pipeline. Raw imagery and
municipal layers are not redistributed in this repository; each is available under the
conditions below.

## Inputs

| Dataset | Resolution | Access |
|---|---|---|
| Sentinel-2 MSI | 10–20 m | free, full and open (Copernicus) |
| SDGSAT-1 thermal / multispectral | 30 m / 10 m | free, after registration (Open Science Program) |
| PlanetScope (8-band SR) | ~3 m | commercial licence (Planet) |
| Airborne LiDAR + orthophoto (Leica CityMapper-2) | 0.5 m / 5 cm | commissioned survey, City of Turin |
| Mobile mapping (RIEGL) | — | commissioned survey, City of Turin |
| PGRA flood hazard scenarios | vector | Po River District Authority |
| Municipal vector layers (CTC, Geoportale) | vector | City of Turin geodata catalogue (Catalogo_geodati) |

## Outputs

- `objects_enriched.gpkg` — the six object classes with their indicators, declared
  support (`measured`/`context`), and screening flags.
- `*_report.json` — per-run processing report.
- `*_catalogue_manifest.csv` — which catalogue version and datasets produced the model.
- Indicator catalogue — one row per field: unit, source, sensor resolution, support,
  update cycle, licence and completeness.

## Reproducibility

The published object-level figures are reproduced exactly from the inputs by the
scripts in `src/`. The declared-support rule applied to the published continuous fields
reproduces the published object values.
