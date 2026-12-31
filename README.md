# ski-atlas-opendata

Builds the weather-model point data [Ski Atlas](https://github.com/johnnyhonda/ski-atlas) uses, from public
open data instead of the Open-Meteo API, with the same values the API returns.

Status: **Phase 3**: the NBM, ECMWF, GFS and GEM ingests and both ensembles (ECMWF IFS and GEFS, every
member) are built and match the API on every value tested. The plan, its requirements and the results so far are in Ski Atlas's
[docs/plan-replace-open-meteo.md](https://github.com/johnnyhonda/ski-atlas/blob/main/docs/plan-replace-open-meteo.md).

## Why a separate repo

The ingest has its own runtime (Python, eccodes for GRIB), its own Lambda and its own release cycle. Ski Atlas
depends only on the contract: the files this writes to S3, in the shape of Open-Meteo's API responses. Ski
Atlas keeps a switch per model, so it can use Open-Meteo, this, or both side by side.

## Sources

| Data | Source | License |
|---|---|---|
| ECMWF, GFS, GEM (deterministic); NBM for comparison | `s3://openmeteo` (Open-Meteo's open data, AWS Open Data) | CC BY 4.0 |
| ECMWF IFS ensemble | `s3://ecmwf-forecasts` | CC BY 4.0 |
| NOAA GEFS | `s3://noaa-gefs-pds` | public domain |
| NOAA NBM (the ingest, since 2026-12-31) | `s3://noaa-nbm-grib2-pds` | public domain |
| NBM cell elevations (URMA's terrain, on the same grid) | `s3://noaa-urma-pds` | public domain |

## Matching the API

Open-Meteo's code (AGPL-3.0) is read as the reference for what each processing step does; the code here is
our own. Each trial script names the Open-Meteo files it follows. The mathematics of every step, with the results, is in
[docs/mathematics.md](docs/mathematics.md). The parity test compares every hour of every
variable with the API and reports any value that differs.

## Parity tests

Each takes a Ski Atlas points list (its build's `.build/lambda/points.json`), builds every point from the bucket
with the ingest's own code, asks the API Ski Atlas's own request for each, and exits 1 on any value that differs:

```sh
.venv/bin/python -I tests/parity_nbm.py <points.json>   # NBM
.venv/bin/python -I tests/parity_det.py <points.json>   # ECMWF, GFS and GEM, in one request a point
.venv/bin/python -I tests/det_snapshots.py out/det/<snapshot>   # offline: the trial's saved reads and replies
.venv/bin/python -I tests/parity_ens.py <points.json>   # the ensembles: one point per region (--all for every point)
```

The ensembles' test builds each model as of the run the API serves (its meta.json), keeping the runs it fetches
in `out/ens-store/` between attempts. On 2026-12-29 it matched one point per region (11): ECMWF ensemble 437,580
values and GEFS 184,140, every member, units included. That run also showed why each variable is allowed either
of two runs: Open-Meteo had already served ECMWF's 12z temperature while its precipitation and meta.json were
still on 06z; every value matched our 06z or 12z build, none neither.

On 2026-12-28 parity_det.py matched all 85 points: 1,010,820 values (ECMWF 353,430, GFS 416,160, GEM 241,230),
units included.

## Trial

```sh
python3 -m venv .venv && .venv/bin/pip install -r requirements.txt
.venv/bin/python -I trial/nbm_parity.py            # Ski Atlas's units (°F, mph, inch)
.venv/bin/python -I trial/nbm_parity.py --metric   # the API's defaults
```

ECMWF IFS 0.25° ensemble (precipitation and 2 m temperature, all 51 members) from ECMWF's open data:

```sh
.venv/bin/python -I trial/ecmwf_ens_parity.py --latest 2026-12-27T06 --fetch-api   # save the API replies too
.venv/bin/python -I trial/ecmwf_ens_parity.py --latest 2026-12-27T06 --plan        # runs and steps it would fetch
```

`--latest` is the newest run Open-Meteo had merged when the API replies were saved (`last_run_initialisation_time`
in `s3://openmeteo/data/ecmwf_ifs025_ensemble/static/meta.json`). Save the replies and run it before Open-Meteo
merges the next run. It fetches only the tp and 2t messages it needs (byte ranges from each file's `.index`), about
4 GB for one comparison, and caches the values at the points' cells in `out/ens/cache/`, so reruns don't download.

NOAA GEFS 0.25° ensemble (Ski Atlas's `gfs025`: precipitation and 2 m temperature, all 31 members) from NOAA's
`noaa-gefs-pds`:

```sh
.venv/bin/python -I trial/gefs_ens_parity.py --latest 2026-12-27T12 --fetch-api   # save the API replies too
.venv/bin/python -I trial/gefs_ens_parity.py --latest 2026-12-27T12 --plan        # runs and steps it would fetch
```

`--latest` as above, from `s3://openmeteo/data/ncep_gefs025/static/meta.json`. It fetches only the APCP and 2 m
TMP messages (byte ranges from each member file's `.idx`), about 3 GB for one comparison, cached in
`out/gefs/cache/`.

Deterministic ECMWF IFS 0.25°, GFS and GEM, all twelve of Ski Atlas's hourly variables, from the open-data bucket:

```sh
.venv/bin/python -I trial/det_parity.py                       # snapshot (API replies + bucket reads), then compare
.venv/bin/python -I trial/det_parity.py --snap out/det/snap-… # compare a saved snapshot again, no downloads
# ECMWF over past dates with shortwave_radiation added (the solar interpolation on sunny hours):
.venv/bin/python -I trial/det_parity.py --history 2026-06-15..2026-06-21 --endpoint historical
.venv/bin/python -I trial/det_parity.py --history 2026-09-25..2026-10-01 --endpoint forecast
```

`--history` asks for `models=ecmwf_ifs025` over the dates, from `historical-forecast-api.open-meteo.com`
(`historical`) or `api.open-meteo.com` (`forecast`, which accepts only about the last three months), and reads
only the ECMWF domain from the bucket.

A snapshot saves the API replies (Ski Atlas's exact request: `models=ecmwf_ifs025,gfs_global,gem_seamless`, in
Ski Atlas's units and in metric) next to every series read from the bucket, and checks each domain's
`last_run_modification_time` before and after, so a run landing mid-snapshot can't pass for a mismatch. Values are
compared as the API's JSON writes them (strings).

Reports go to `out/` (git-ignored).

## Results so far

| Trial | Result |
|---|---|
| NBM, 8 variables, 3 points, 294 hours | identical on every value |
| ECMWF IFS 0.25° ensemble, precipitation and 2 m temperature, 51 members, 3 points, 378 hours (2026-12-27 06z) | identical on every value (19,278 per point and variable), in metric and in Ski Atlas's units |
| NOAA GEFS 0.25° ensemble, precipitation and 2 m temperature, 31 members, 3 points, 270 hours (2026-12-27 12z) | identical on every value (8,370 per point and variable), in metric and in Ski Atlas's units |
| ECMWF IFS 0.25°, 11 variables (no freezing level: null from the API too), 3 points, 378 hours | identical on every value, in metric and in Ski Atlas's units, two snapshots (2026-12-27 17:38 and 17:39 UTC) |
| GFS (`gfs_global`), all 12 variables, 3 points, 408 hours | identical on every value, both units, both snapshots |
| GEM (`gem_seamless`), 11 variables (no freezing level: null from the API too), 3 points, 258 hours | identical on every value, both units, both snapshots |
| ECMWF IFS 0.25° on sunny past days, 12 variables incl. shortwave_radiation and apparent_temperature, 3 points, 168 hours: 2026-06-15..21 (historical-forecast API) and 2026-09-25..10-01 (forecast API) | identical on every value (4,032 per point and week), both units; 180 hours above 550 W/m² in June, 87 in September |

What the ensemble match depends on:
- **Members.** Member 0 (the control) is the HRES run (`oper-fc`); members 1–50 come from `enfo-ef`.
- **Runs.** The API serves a merged series: each 3-hourly value from the newest run that has it. Here, 06z for the
  first 144 h, the 00z run's tail to 360 h after that, and the 00/06/12/18z runs of the day before for the past day.
  Precipitation at a run's hour 0 comes from the previous run.
- **6-hourly to 3-hourly.** After 144 h the steps are 6-hourly. Open-Meteo stores the native steps (rounded to the
  storage scale), then fills the 3-hourly gaps (precipitation split evenly, temperature by Hermite) and rounds again.
  Filling before rounding differs by one storage step on about 7% of that part.
- **Read.** Hourly values: precipitation is the next 3-hourly amount × 1/3; temperature is a Hermite curve rounded to
  0.05 °C, then corrected by 0.0065 °C/m from the cell's elevation to the point's.

Measured (one comparison, from a home connection): 9,843 fields, 3.93 GB (0.40 MB a field), decode 6 ms a field,
307 s wall with 6 parallel downloads.

What the GEFS match depends on (`trial/gefs_ens_parity.py` names the Open-Meteo files for each step):
- **Model.** The ensemble API's `gfs025` is `ncep_gefs025` alone: the 0.25° `pgrb2sp25` files, every 3 h to 240 h,
  all four runs. No 0.5° tail (that's `ncep_gefs_seamless`). Member 0 is the control `gec00`, 1–30 `gep01`–`gep30`.
- **Grid.** NOAA's columns start at 0° E: Open-Meteo shifts them 180° (column x is −180 + 0.25 x) and flips rows.
- **Precipitation.** APCP buckets reset every 6 h (0-3, 0-6, 6-9, 6-12, ...). A step is de-accumulated (previous
  step subtracted, in Float32) unless the previous step is its bucket's start; hour 0 is skipped; not scaled.
- **Temperature.** TMP − 273.15. Both stored at 0.1 mm / 0.05 °C, read hourly as for the ECMWF ensemble.
- **Runs.** Newest run with a value wins: here 12z for 0–240 h, and each earlier run's first two steps for the past
  day. The API's last value is the latest run + 240 h.

Measured (one comparison, home connection): 5,704 fields from 3,038 index files, 2.94 GB (0.52 MB a field),
decode 5.6 ms a field, 200 s wall with 6 parallel downloads.

What the deterministic match depends on (`trial/det_parity.py` names the Open-Meteo files for each step):
- **Sources.** `ecmwf_ifs025` is one domain, stored 3-hourly. `gfs_global` is `ncep_gfs013` (surface: precipitation,
  temperature, humidity, 10 m wind as u/v, cloud, radiation) with `ncep_gfs025` for what gfs013 lacks (700 hPa,
  freezing level, gusts), both hourly, mixed before deriving. `gem_seamless` is HRDPS continental, then RDPS 10 km,
  then GDPS 15 km, then GDPS 15 km upper levels (3-hourly 700 hPa), each derived on its own and combined highest
  first; the old RDPS/GDPS folders (last run May 2026) are in the list but hold nothing for these dates.
- **Cells.** Each domain picks its own cell (the 3×3 elevation search) for the same requested elevation, and
  corrects its own 2 m temperature from its cell's elevation. HRDPS doesn't cover Steamboat or Alta (just outside
  its southern edge), so GEM starts with RDPS there; Jackson Hole gets HRDPS. GDPS upper levels use GDPS 15 km's
  elevation file.
- **Hand-overs.** Where a lower-priority GEM product fills the hours after a higher one ends, the higher one's
  last 3 hours are blended toward it (¾, ½, ¼), so GEM's values around each hand-over are mixes of two models.
- **3-hourly to hourly** (ECMWF, GDPS upper levels): Hermite (B at an exact step, the neighbours' edge rules,
  rounded to the file's scale factor, bounded for humidity, cloud and wind), backwards sum for precipitation
  (each hour gets the next 3-hour amount × 1/3), linear in degrees for GDPS's 700 hPa direction.
- **Derived.** Wind speed √(u²+v²) and direction by the API's fast atan2 polynomial (Float32 fma), from the
  interpolated u/v; apparent temperature from the corrected temperature, humidity, 10 m wind and radiation (≥ 0).
- **Units and digits.** Converted in Float32 (°F = C×9/5+32, mph = m/s × 2.237, inch = mm / 25.4, feet = m ×
  3.280839895), then written to the API's digits per unit.
- **Solar interpolation** (`trial/solar.py`, ECMWF's 3-hourly radiation to hourly): the clearness index (each stored
  3-hour mean ÷ its clear-sky mean) is Hermite-interpolated at the centres of the 3-hour intervals, held between
  its two neighbours, and multiplied by the hour's clear-sky mean. Clear sky: the Haurwitz profile integrated over
  the sunlit part of the interval (3-point Gauss-Legendre) on the model cell's coordinates, divided by the interval
  and the squared Earth-Sun distance; the sun's declination and equation of time from NREL SPA (delta T 60 s,
  via pvlib) sampled every 20 days and read with a Hermite ring, as the API does. In Float32, with Swift's
  `Float.pi` (rounded toward zero). It feeds apparent temperature in hours above 550 W/m².
- **Times.** The API writes local times with one fixed offset for the whole reply (`utc_offset_seconds`), not the
  zone's daylight-saving rules: GMT-7 for America/Denver in June too. Map times with that offset.

Measured per point: 90–112 chunk reads (386–478 range requests, 140–176 KB), 6–8 s with 16 parallel reads from a
home connection.

## Lambda test (2026-12-27)

`lambda/handler.py` ingests one whole ensemble run (every step and member) and pulls 74 cells, reusing the
trials' download and decode code; `lambda/Dockerfile` builds it on AWS's Lambda Python 3.13 arm64 base image.
The zip route doesn't fit: eccodes' wheels bring 300 MB (a 89 MB PROJ library among them), over Lambda's 250 MB
unzipped limit, so it ships as a container image (876 MB). The test function, role and ECR repo were deleted
after the runs.

| Run | Memory | Duration | Max memory used | GB-s |
|---|---|---|---|---|
| ECMWF ensemble 2026-12-27 00z (85 steps, 8,619 fields, 3.5 GB from eu-central-1) | 2048 MB | 223 s | 711 MB | 456 |
| same | 1024 MB | 286–343 s (two runs) | 765–787 MB | 287–344 |
| GEFS 2026-12-27 12z (81 steps, 4,991 fields, 2.55 GB, same region) | 2048 MB | 92 s | 731 MB | 184 |
| same | 1024 MB | 187 s | 822 MB | 187 |

Download speed in Lambda: about 12–16 MB/s from eu-central-1 and 28 MB/s from us-east-1 with 6 threads. Decoding
is CPU-bound (40–100 ms a field with 6 threads on 0.6–1.2 vCPU, against 6 ms on a laptop core).

## Past forecasts, for the temperature correction

Ski Atlas's temperature correction learns each night from each model's forecasts 1 to 7 days before every hour of
the last 16 days, at each region's SNOTEL station: today from Open-Meteo's Previous Runs API. `ingest/previous.py`
makes the same values, run by the ingest's function when Ski Atlas's nightly job asks for `previous_temperature`,
and writes them in that API's shape (`previous_temperature/<made>.json`, `latest.json`):

- **ECMWF, GFS and GEM** from Open-Meteo's own archive of runs (`openmeteo/data_run/<domain>/<date>/<run>/`, each
  run's own file per variable, kept since 2026-09-26): each run's steps with gaps filled as Open-Meteo stores
  them, merged per lead day (the newest run that many whole days before each step, among the runs that reach
  the end of that day), then read as the forecasts are. Each run read is kept in our store, so a night reads only
  the new ones.
- **NBM** from our own record (`ingest/record.py`, its own Lambda, `skieratlas-ingest-record`, every 5 minutes):
  the archive keeps only every third NBM run, and the API uses all of them. NBM is stored hourly, so a recorded
  run's values are the API's as they are.

`tests/parity_previous.py` on 2026-12-30: ECMWF, GFS and GEM identical to the API for all 11 stations, the 17
days and all 7 lead days (94,248 values). The parity test found two rules the API doesn't document: a run counts
for a lead day only if it reaches that day's end (GEM's regional domain, 84 h, is no part of day 3), and the
merge is per stored step, before the hourly interpolation, so one hour can draw on two runs. NBM from the record
matched on every hour whose newest run was recorded; the record missed one run in six while it polled every 20
minutes.

## The ensembles

`ingest/ensembles.py`, its own Lambda (`skieratlas-ingest-ens`) started every 15 minutes: the ECMWF IFS 0.25°
ensemble (51 members, `ingest/ecmwf_ens.py`) and NOAA GEFS 0.25° (31 members, `ingest/gefs.py`), every member's
hourly precipitation and 2 m temperature, built from the agencies' own GRIB files (Open-Meteo's bucket has no
members). The shared steps are in `ingest/ens.py`. For each model, once its newest run is complete in the
agency's bucket:

- each run the merged series needs is read from the store of runs, `<model>/runs/<run>.npz` in Ski Atlas's data
  bucket: only the steps that run supplies, at every point's cell, as Open-Meteo stores them (de-accumulated,
  quantized, gaps filled). Missing steps are fetched (only the two variables' messages, by byte range) and
  stored. If a start runs short of time it stops with what it fetched kept, and the next start goes on;
- the runs are merged (the newest with a value wins), read to hourly as the API reads its files, and written
  like the other models: `<model>/<run>-<modified>/<region>.json` and `<model>/latest.json`, which also lists the
  previous few builds (`previous`), so Ski Atlas's nightly parity check can take the build of the run Open-Meteo
  serves, often hours behind the agencies.

Ski Atlas never starts this job; the ensembles arrive on the agencies' clock.

## NBM from NOAA's own files (the ingest since 2026-12-31)

The goal is to depend on no one but the agencies, so the deterministic models are to come from their own files,
not Open-Meteo's bucket. `ingest/nbm_raw.py` builds one NBM run's stored series from
`s3://noaa-nbm-grib2-pds` exactly as Open-Meteo stores them: the same steps (hourly to 48 h, then 3-hourly to
valid hour 192, then 6-hourly to 264 h), the same messages (the 1-hour precipitation every hour on the
01/07/13/19z runs, the 6-hour amount on the others past 48 h), scale factors and fills (Hermite clamped to the
variable's bounds, linear in degrees, backwards sum). NBM scans alternate rows in opposite directions and eccodes
returns them as coded, so odd rows are flipped.

- **Matches the bucket** on every value at every hour of the run, for all 85 points, for all 8 variables, on
  the 00Z and 01Z runs. Shortwave radiation is converted from NBM's instantaneous DSWRF to backward averages
  and its 3-hourly gaps filled as Open-Meteo does (`ingest/nbm_solar.py`, `docs/mathematics.md` 10.5).
- **Costs about 60 s a run on the 1536 MB Lambda**, whatever the number of points: 820-1,000 messages, 1.3-1.4 GB read
  (free), decoding the whole fields about 63 s of CPU; at most two fields are decoded at once (peak 1.2 GB).
- **Cell elevations of our own** (`ingest/nbm_elevation.py`, `docs/mathematics.md` 7.6): URMA's terrain
  (`HGT:surface`), on the same grid, with water where URMA's wave height is defined. It matches Open-Meteo's
  `HSURF.om` at all but 18 land cells (at the Great Salt Lake's edge), and all 85 points get the same cell. It takes 2 s and
  9.6 MB of reads, and is kept at `cache/_domain/models/static/nbm_elevation.npy` (with a `.json` naming the
  URMA file), built again when missing. The trial chooses cells with it and reports any point whose cell would
  differ with Open-Meteo's.
- **The past hours** (`ingest/nbm_runs.py`, `docs/mathematics.md` 7.7): the window the ingest writes, from 48 h
  before now to the newest run's end, merged from our own runs (at each hour the newest run with a value). Older
  runs are built only for the hours they own, usually one (8 messages), so the 55 runs of the window are
  about 1,500 messages, under the cost of one whole run, and later only the new run. Built runs are kept at
  `cache/_domain/models/ncep_nbm_conus/runs/<run>.npz`, a cache only: NOAA keeps every run, so any can be built
  again. Against the bucket, temperature and gusts are identical at every hour. Every other difference is an hour after a
  run Open-Meteo wrote only some variables of: the bucket holds the previous run there, and ours the newer one.
- **The NBM ingest** (`ingest/nbm_noaa.py`): NOAA's newest complete run (every file of it listed), built once by
  the record's 5-minute schedule, which writes from that one build both Ski Atlas's files and the run's record.
  Started on request it builds only when the files are over 2 hours old or the points changed. `latest.json`
  lists the last 6 builds (`previous`), so Ski Atlas's nightly check compares the build of the run Open-Meteo
  serves. The file ends at the last hour with any value, as the bucket's does. Compared with the bucket path's
  files before the switch (`tests/compare_nbm_paths.py`, 2026-12-31 16Z, 85 points): same cells, same 309
  hours, temperature and gusts identical everywhere, and every other difference an hour after a run
  Open-Meteo wrote only some variables of. The bucket path (`ingest/nbm.py`) stays for that comparison.

Run it: `.venv/bin/python -m tests.trial_nbm_raw <points.json>` here, or the ingest Lambda with
`{"model": "trial_nbm_raw"}` (add `"compare": false` to time the build alone), which keeps its report at
`cache/_domain/models/trial/nbm_raw/<run>.json` and writes nothing Ski Atlas reads.

## Deploying

Only the owner deploys. The **Deploy** workflow (`.github/workflows/deploy.yml`) builds the Lambda's image on
GitHub's arm64 runner, pushes it to ECR and updates the stack: press Run workflow on the Actions tab, or run
`gh workflow run deploy.yml` (tick *preview* to see the changes without making them). Pushes to `main` don't
deploy. Its AWS credentials and Pulumi Cloud token come from GitHub's OIDC token, trusted only from this
repository's `production` environment on `main`; nothing that grants access is stored in GitHub. Forks and
pull requests get no credentials.

Who may deploy is its own stack, `infra/access.py`, run only on the owner's machine (AWS profile, Pulumi token
in the git-ignored `.env`, a `gh` login): `.venv/bin/python -I infra/access.py preview|deploy`. A new kind of
AWS resource in `infra/program.py` needs its actions added there first. `infra/deploy.py up` from the owner's
machine is for emergencies.

## License

The code and documentation in this repo are under the [MIT License](LICENSE). The data it reads, and the
data it writes, stay under their sources' licences (the table under "Sources"): Open-Meteo's and ECMWF's data
are CC BY 4.0, which asks anyone republishing them to credit the source.
