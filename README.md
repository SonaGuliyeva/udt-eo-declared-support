# Environmental enrichment of an urban digital twin with declared support

A catalogue-driven **GeoAI pipeline** that converts heterogeneous Earth observation
data into a **multi-scale situational-awareness information base** for a city, attached
to the objects of an urban digital twin, with the **support of every value declared**
(object-level where fine data reach, area/context otherwise).

Case study: the City of Turin. This repository holds the processing code and the
documentation of the data behind the journal article (a preliminary version was
presented at IAC 2026; see **Citation**).

![Pipeline architecture](docs/pipeline.png)

## What the pipeline does

The workflow is one automated pass, organised in four stages plus a catalogue-driven
control layer. Machine learning is used only in the perception stage; the screening
logic stays explicit, and the declared support states the scale of each value.

| Stage | Module | Output |
|---|---|---|
| Harmonisation | — | common CRS, clip to AOI, cloud mask, per-layer timestamp |
| Perception (learned) | `src/geoai_pipeline.py` | land cover / impervious (RF), spectral indices, LST, as continuous fields |
| Object aggregation | `src/geoai_pipeline.py` | per-object values with declared support (`measured`/`context`) |
| Screening | `src/geoai_pipeline.py` | stress flags framed by the Sendai components, with evaluability |
| Catalogue control | `src/catalogue_driver.py` | automatic selection of the datasets to attach, from the lab's living catalogue |

The catalogue is read, the datasets relevant to each situational-awareness theme are
selected automatically, and each is attached to the one object model. When the lab
updates the catalogue, re-running the driver picks up the change with no code change.

## Repository layout

```
src/geoai_pipeline.py     four-stage pipeline (harmonisation, perception, declared support, screening)
src/catalogue_driver.py   catalogue-driven selection and attachment layer
docs/pipeline.png         architecture figure
data/README.md            description of the datasets and how to obtain them
requirements.txt          Python dependencies
```

## Requirements and use

Python 3.11+. Install dependencies:

```bash
pip install -r requirements.txt
```

Edit the paths and thresholds in the `Config` dataclass of `src/geoai_pipeline.py`,
then run either the full pipeline or the catalogue-driven enrichment:

```bash
python src/geoai_pipeline.py          # four-stage pipeline on configured field rasters
python src/catalogue_driver.py        # read the catalogue, select, attach to the object model
```

Both write an enriched GeoPackage of the object classes plus a processing report;
the catalogue driver also writes a manifest recording which catalogue version produced
the model.

## Data availability

The enriched object dataset, the indicator catalogue and the processing outputs are
described in `data/README.md`. Input imagery is from open missions (Sentinel-2,
SDGSAT-1) and commercial providers (PlanetScope); airborne and mobile-mapping data,
and the municipal vector layers of the geodata catalogue, are provided by the City of
Turin and the research group. See `data/README.md` for the access conditions of each
source.

## Citation

If you use this code, please cite the journal article (in preparation) and its
preliminary conference version:

> Guliyeva, S., & Boccardo, P. (2026). *Environmental enrichment of an urban digital
> twin: Earth observation indicators with declared support for the City of Turin.*
> [Journal article, in preparation].

> Guliyeva, S., et al. (2026). [Preliminary version]. *International Astronautical
> Congress (IAC) 2026.*

A `CITATION.cff` file is included; update the DOI once the archived release is minted
(e.g. on Zenodo).

## License

Code is released under the MIT License (`LICENSE`). Data and their licences are
described in `data/README.md`; municipal and commercial inputs remain under their own
terms and are not redistributed here.
