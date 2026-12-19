# Environmental enrichment of an urban digital twin with declared support

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25204007.svg)](https://doi.org/10.5281/zenodo.25204007)

A catalogue-driven, automated pipeline that integrates multi-source Earth observation
(EO) data into the objects of a CityGML-based urban digital twin and screens them for
environmental stress. Each indicator is taken from the source whose strength suits it,
and every value is stored with its **declared support**: the geometry it was measured
over, the number of sensor pixels behind it, and whether it describes the object itself
(`measured`) or its surroundings (`context`).

Case study: the northern part of Turin (Italy), 6,000 objects in seven classes (82 road segments, buildings, vegetation objects,
pedestrian areas, land-use areas, water bodies and bridges). The code
accompanies the paper presented at the 77th International Astronautical Congress
(IAC 2026) and Chapter 3 of the PhD thesis *Innovative Urban Environmental Management:
Integrating Multi-Source Earth Observation Data into Urban Digital Twins for
Data-Driven Decision-Making* (Politecnico di Torino), which extends it.

![Catalogue-driven pipeline (thesis Figure 3-1)](docs/figure3-1_pipeline.png)

## Integration of each source's strengths

The screening is applied to an **integrated snapshot for the summer of 2025**, the summer
for which the geodata catalogue holds the finest data. The open-data configuration of the
published IAC 2026 study is kept as a **2022 reference**, to show what each added source
contributes.

| Criterion (component of risk) | Integrated snapshot, 2025 | Open-data reference, 2022 |
|---|---|---|
| (i) Low summer greenness (vulnerability) | PlanetScope, ~3 m, 15 Aug 2025 | Sentinel-2, 10 m |
| (ii) Flood exposure (exposure) | PGRA medium-probability scenario | PGRA medium-probability scenario |
| (iii) Surface heat (drought-related stress) | Airborne thermal survey, ~1 m, day 15 Aug 2025 | SDGSAT-1 TIS, 30 m, 22 Jul 2022 |
| (iv) Drought impact on vegetation (vulnerability) | Sentinel-2 record 2018–2025 | Sentinel-2 record 2018–2025 |

Sentinel-2 is the only source with both a long, regular record and the short-wave
infrared band that NDMI requires, so the drought criterion and the interannual record
rest on it in both configurations.

## What the pipeline does

One automated pass in four steps, driven by the geodata catalogue. The screening logic is
explicit and rule-based: the reason an object is flagged can be read directly from its
attributes. No machine learning is used.

| Step | Module | Output |
|---|---|---|
| Catalogue control | `src/catalogue_driver.py` | selects the datasets for each situational-awareness theme and attaches them to the one object model; writes a manifest of the catalogue version used |
| 1. Harmonisation | `src/pipeline.py` | ETRS89 / UTM 32N (EPSG:25832), clip to the area of interest, cloud masks (Sen2Cor SCL, PlanetScope UDM2), acquisition date per layer |
| 2. Perception | `src/pipeline.py` | NDVI, NDWI, NDMI, NDRE; LST fields; robust drought anomaly |
| 3. Aggregation with declared support | `src/pipeline.py` | per object: value, `ZONE_TYPE` (30 m ring for buildings, polygon otherwise), `NPIX`, `SUPPORT` |
| 4. Screening | `src/pipeline.py` | four criteria, `N_APPLICABLE`, `N_EVALUATED`, `N_INDICATORS`, `SCREENING_FLAG` (stressed / not stressed / not assessed) |
| Temporal dimension | `src/interannual_record.py` | per object and summer 2018–2025: vegetation stress; per class: share under stress |
| Sensitivity | `src/sensitivity.py` | one-at-a-time and Monte Carlo (2,000 runs) threshold analysis, Jaccard index |

### Screening criteria

An object is flagged if it meets at least one criterion applicable to its class.

- **(i) Low summer greenness:** August NDVI below 0.15 over the declared zone.
- **(ii) Flood exposure:** at least 10% of the object within the PGRA medium-probability scenario.
- **(iii) Surface heat:** LST above the upper quartile of the 82 road segments in the same scene (41.2 °C for SDGSAT-1 in 2022, 42.3 °C for the airborne day survey in 2025); buildings are evaluated on their 30 m ring.
- **(iv) Drought impact on vegetation:** for objects with April NDVI above 0.15, robust z-score of the April-to-August decline of at least 1 for both NDVI and NDMI, with a leave-one-out baseline over the other summers of 2018–2025: z = (D_t − median) / (1.4826 × MAD).

The criteria applicable to each class are: all four for road segments and land-use areas;
flood exposure, surface heat and low greenness for buildings and pedestrian areas; flood
exposure, surface heat and drought impact for vegetation objects; and flood exposure only for
water bodies and bridges. Flood exposure is thus evaluated for every class.

Surface heat and low greenness are evaluated only on *measured* values, that is, where the
object's zone covers at least one whole pixel; for a smaller object the value is a *context*
value, which describes its surroundings, and the criterion is left not evaluated. The drought
criterion compares each zone with its own record in the other summers and also uses context
values.

An object for which no applicable criterion could be evaluated is reported as
*not assessed*, never as *not stressed*.

### Main results (Turin)

- Integrated snapshot 2025: 1,705 of 6,000 objects flagged (28.4%); every object assessed. 468 objects lie within the PGRA medium-probability scenario, 433 of them on land; 179 objects meet two criteria or more.
- Open-data reference 2022: 1,990 objects flagged (33.2%); 567 pedestrian areas could be assessed only for flood exposure, because neither the 30 m thermal nor the 10 m optical pixel resolves them for heat and greenness.
- Most of the difference comes from the different sources rather than the year: buildings flagged for surface heat fall from 318 to 101 (the 30 m ring is measured at 1 m instead of being mixed with the roofs at 30 m) and low greenness from 564 to 75, while pedestrian areas become assessable. The greenness difference is due to the sensors, not their pixel size: aggregated to 10 m, PlanetScope flags 55 of the 415 objects that Sentinel-2 flags, against 54 at 3 m, because its August NDVI over the same zones is higher (median difference 0.05 to 0.07). The 0.15 threshold is therefore not transferable between sensors without cross-calibration.
- The interannual record singles out 2022 and 2025 without any year being designated in advance. The two summers differ in origin: in 2022 the vegetation was poor throughout the Po drought; in 2025 an exceptionally green spring was followed by the July heat, so the criterion is read as seasonal vegetation stress rather than drought.
- The drought norm does not depend on the two stressed summers: with both 2022 and 2025 removed from the baseline, the objects flagged for drought impact rise from 637 to 779 (2025) and from 847 to 919 (2022), 92% and 93% of the leave-one-out flags remain, and the two summers keep the highest shares under stress.

## Repository layout

```
src/pipeline.py            four steps: harmonisation, perception, declared support, screening
src/catalogue_driver.py    catalogue-driven selection and attachment layer
src/interannual_record.py  Sentinel-2 record of vegetation stress, 2018–2025
src/sensitivity.py         one-at-a-time and Monte Carlo threshold sensitivity
src/robustness_checks.py   drought norm without 2022 and 2025; low greenness with PlanetScope at 10 m
docs/figure3-1_pipeline.png  architecture figure (thesis Figure 3-1)
data/README.md             datasets, access conditions and output fields
requirements.txt           Python dependencies
```

## Requirements and use

Python 3.11+.

```bash
pip install -r requirements.txt
cd src
python pipeline.py --snapshot 2025     # integrated snapshot
python pipeline.py --snapshot 2022     # open-data reference
python interannual_record.py           # temporal dimension, 2018–2025
python sensitivity.py ../out/objects_enriched_2025.gpkg ../out/roads_lst_2025.csv
python catalogue_driver.py             # read the catalogue, select, attach to the object model
python robustness_checks.py norm  OBJECTS.gpkg S2_FIELDS_DIR
python robustness_checks.py ps10m OBJECTS.gpkg PSSCENE_DIR   # needs the licensed PlanetScope tiles
```

Paths and thresholds are set in the `Config` dataclass and the `SNAPSHOTS` dictionary of
`src/pipeline.py`. Each run writes an enriched GeoPackage per configuration and a JSON
report with the heat threshold, the source of each criterion and the counts per class.

## Data availability

See `data/README.md`. Sentinel-2 and SDGSAT-1 are open; PlanetScope is commercial.
Airborne, mobile-mapping and municipal vector data are provided by the City of Turin and
the research group under their own terms and are not redistributed here.

## Citation

The code implements the method of **Chapter 3 of the doctoral dissertation** below. The
IAC 2026 paper is its preliminary, published version: it applies open satellite data
(Sentinel-2, SDGSAT-1) and the PGRA maps to the 82 road segments. The dissertation chapter
extends it with:

- the declared-support specification (`ZONE_TYPE`, `NPIX`, `SUPPORT` = measured / context);
- extension from the 82 road segments to all 6,000 objects of the city model, with a third outcome, *not assessed*;
- the integrated 2025 snapshot (airborne thermal survey, PlanetScope, Sentinel-2, PGRA),
  with the open-data configuration of the paper as a 2022 reference;
- the interannual record 2018–2025 and the drought criterion read as seasonal vegetation stress;
- independent checks against Copernicus EMS EMSR192, the European Drought Observatory and
  the European State of the Climate 2025.

In the dissertation, low summer greenness is the August NDVI alone; the paper combined it
with ground sealing, which is near-constant outside the road corridors.

If you use this code, please cite the dissertation and, for the road-network application
and the open-data configuration, the paper:

> Guliyeva, S. (2027). *Innovative urban environmental management: Integrating multi-source
> Earth observation data into urban digital twins for data-driven decision-making*
> [Doctoral dissertation, Politecnico di Torino and Università degli Studi di Torino].

> Guliyeva, S., Scolamiero, V., Boccardo, P., Di Rita, M., Kocoglu, B., Vizireanu, A., & Alaskarov, E.
> (2026). Integrating multi-source Earth observation data into urban digital twin
> architectures: Environmental data enrichment for the City of Turin. In *Proceedings of
> the 77th International Astronautical Congress (IAC 2026)*. International Astronautical
> Federation. https://dl.iafastro.directory/event/IAC-2026/paper/110750/

To cite the code itself:

> Guliyeva, S. (2026). *Environmental enrichment of an urban digital twin with declared support*
> (Version 1.0) [Source code]. Zenodo. https://doi.org/10.5281/zenodo.25204007

A `CITATION.cff` file is included, so the "Cite this repository" button on GitHub gives the
reference in APA and BibTeX. The link to the dissertation will be added once it is available.

## Updates

- **16 December 2026:** flood exposure is evaluated for every object class, including
  vegetation objects and pedestrian areas, and surface heat and low greenness are evaluated only
  on measured values in both snapshots. In Turin, 1,705 objects (28.4%) are flagged in 2025 and
  1,990 (33.2%) in the 2022 reference.

## License

Code: MIT License (`LICENSE`). Data and their licences are described in `data/README.md`.
