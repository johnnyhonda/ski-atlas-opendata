"""Our own forecast record of NBM (docs/plan-replace-open-meteo.md in Ski Atlas, Phase 4): every hourly run, kept,
for the past forecasts Ski Atlas's temperature correction learns from (ingest/previous.py). The other models'
past runs are in Open-Meteo's own archive (openmeteo/data_run), which keeps every one of their runs but only
every third NBM run.

Its own Lambda (infra/program.py: skieratlas-ingest-record), started every 5 minutes by a schedule. Since
2026-12-31 it is also how NBM is ingested: each start runs the NBM ingest (handler.ingest, scheduled), which
builds NOAA's newest complete run once (ingest/nbm_noaa.py) and writes from that one build both Ski Atlas's
forecast files and the run's record, the 2 m temperature at every point of kind "station" in points.json:
  cache/_domain/models/ncep_nbm_conus/record/<run>.json
    {format, model, run, modified, start, hours, units, points: {id: [°F each hour from start]}}
Ski Atlas's data bucket expires cache/_domain/ after 31 days, which keeps the 17 days and 7 leads the correction
needs.
"""
import json
import os

from .handler import Store, ingest
from .nbm_noaa import MODEL


def record(store, now=None):
    return {MODEL: ingest(MODEL, store, now=now, scheduled=True)}


def handler(event, context):
    out = record(Store(os.environ['DATA_BUCKET']))
    print(json.dumps(out))
    return out
