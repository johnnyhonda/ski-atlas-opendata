# ski-atlas-opendata

Builds the weather-model point data [Ski Atlas](https://github.com/johnnyhonda/ski-atlas) uses, from public
open data instead of the Open-Meteo API, with the same values the API returns.

Status: **Phase 0 trial**. The plan, its requirements and the results so far are in Ski Atlas's
[docs/plan-replace-open-meteo.md](https://github.com/johnnyhonda/ski-atlas/blob/main/docs/plan-replace-open-meteo.md).

## Why a separate repo

The ingest has its own runtime (Python, eccodes for GRIB), its own Lambda and its own release cycle. Ski Atlas
depends only on the contract: the files this writes to S3, in the shape of Open-Meteo's API responses. Ski
Atlas keeps a switch per model, so it can use Open-Meteo, this, or both side by side.

## Sources

| Data | Source | License |
|---|---|---|
| NBM, ECMWF, GFS, GEM (deterministic) | `s3://openmeteo` (Open-Meteo's open data, AWS Open Data) | CC BY 4.0 |
| ECMWF IFS ensemble | `s3://ecmwf-forecasts` | CC BY 4.0 |
| NOAA GEFS | `s3://noaa-gefs-pds` | public domain |

## Matching the API

Open-Meteo's code (AGPL-3.0) is read as the reference for what each processing step does; the code here is
our own. Each trial script names the Open-Meteo files it follows. The parity test compares every hour of every
variable with the API and reports any value that differs.

## Trial

```sh
python3 -m venv .venv && .venv/bin/pip install -r requirements.txt
.venv/bin/python -I trial/nbm_parity.py            # Ski Atlas's units (°F, mph, inch)
.venv/bin/python -I trial/nbm_parity.py --metric   # the API's defaults
```

Reports go to `out/` (git-ignored).
