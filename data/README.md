# Data description and availability

Raw imagery and municipal layers are not redistributed in this repository. Each source
is available under the conditions below.

## Inputs and the role of each source

| Source | Spatial detail | Acquisition | Role in the twin | Access |
|---|---|---|---|---|
| Airborne survey (Leica CityMapper-2) | orthophoto 5 cm (R, G, B, NIR); LiDAR DTM/DSM | January 2022 | geometry; terrain (HAND, 2 m) | City of Turin, research group |
| Mobile mapping (RIEGL VMY-2) | point cloud | January–February 2025 | road condition (PCI) | City of Turin, research group |
| Sentinel-2 MSI L2A | 10–20 m | one scene per season, 2018–2025: 22 Apr 2018, 30 Apr 2019, 11 Apr 2020, 14 Apr 2021, 19 Apr 2022, 26 Apr 2023, 13 Apr 2024, 25 Apr 2025; 10 Aug 2018, 3 Aug 2019, 7 Aug 2020, 9 Aug 2021, 2 Aug 2022, 7 Aug 2023, 8 Aug 2024, 5 Aug 2025 | time series; drought impact; greenness (2022 reference) | free and open (Copernicus Data Space Ecosystem) |
| SDGSAT-1 TIS | 30 m | 22 July 2022 | surface heat (2022 open-data reference) | free after registration (Open Science Program) |
| Airborne thermal (IGI Dual Digi-THERM) | ~1 m, with 16 cm RGB | day 15 Aug, night 16 Aug 2025 | surface heat (2025) | research group |
| PlanetScope 8-band SR | ~3 m | 15 August 2025 | low summer greenness (2025) | commercial licence (Planet) |
| Municipal topographic database (DB_TOPOGRAFICO_TO) | vector | December 2025 | object geometry and identifiers | City of Turin |
| PGRA flood-hazard scenarios | vector | January 2024 | flood exposure | Po River District Authority |
| Copernicus EMS EMSR192 | vector | November 2016 | independent check of flood exposure | free (Copernicus EMS) |

## Outputs

- `objects_enriched_2025.gpkg`, `objects_enriched_2022.gpkg`: the six object classes
  (buildings, vegetation, pedestrian areas, land-use areas, water bodies, bridges) with,
  for each indicator, the value, `ZONE_TYPE`, `NPIX_<field>`, `SUPPORT_<field>` and the
  source and date, plus the criteria (`GREEN`, `FLOOD`, `HEAT`, `DROUGHT`: yes / no /
  empty where not applicable), `N_APPLICABLE`, `N_EVALUATED`, `N_INDICATORS` and
  `SCREENING_FLAG`.
- `*_report.json`: heat threshold, source of each criterion and counts per class.
- `interannual_record.csv`, `interannual_record_summary.json`: stress per object and
  summer 2018–2025, share under stress per class, median April and August NDVI.
- `*_catalogue_manifest.csv`: which catalogue version and datasets produced the model.
- Indicator catalogue: one row per field with unit, source, sensor resolution, support,
  update cycle, licence and completeness.

The enriched object dataset is produced as a GeoPackage in ETRS89 / UTM 32N, together
with the 82 analysed road segments, the study area, the PGRA scenarios, the observed 2016
flood extent and the CityGML 2.0 model. It is not included in this repository, because
several inputs cannot be redistributed, and is available from the author on request.
