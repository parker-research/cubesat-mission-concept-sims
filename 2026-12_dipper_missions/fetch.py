# /// script
# dependencies = ["duckdb"]
# ///
"""Fetch the Space-Track TLE history (huggingface.co/datasets/juliensimon/space-track-tle-history)
into data/tle_YYYY.parquet, slimmed to what the analysis needs: 4 columns, and only TLEs with
perigee < KEEP_HP_KM. That is ~6% of the 12.6 GB archive. DuckDB reads only those columns
over HTTP. Resumable per year. Needs HF_TOKEN (env or ../.env) and the dataset's terms accepted
once on its page. Usage: uv run fetch.py [first_year [last_year]]
"""

import os
import sys
import urllib.request
from pathlib import Path

import duckdb

KEEP_HP_KM = 600  # shortcut: drops pre-dip history above 600 km; raise it if dippers start higher
REPO = "hf://datasets/juliensimon/space-track-tle-history/data"

here = Path(__file__).resolve().parent
data = here / "data"
data.mkdir(exist_ok=True)

token = os.environ.get("HF_TOKEN")
env = here.parent / ".env"
if not token and env.exists():
    token = next((l.split("=", 1)[1].strip().strip("'\"") for l in env.read_text().splitlines()
                  if l.startswith("HF_TOKEN=")), None)
if not token:
    sys.exit("set HF_TOKEN or put it in ../.env")

# Object names / types: the TLE dataset only has NORAD ids. Public CelesTrak SATCAT.
if not (data / "satcat.csv").exists():
    urllib.request.urlretrieve("https://celestrak.org/pub/satcat.csv", data / "satcat.csv")

db = duckdb.connect()
db.execute("CREATE SECRET hf (TYPE huggingface, TOKEN ?)", [token])
years = [int(a) for a in sys.argv[1:]] or [1959, 2026]
first, last = years[0], years[-1]
for y in range(first, last + 1):
    out = data / f"tle_{y}.parquet"
    if out.exists():
        continue
    print(out.name, flush=True)
    src = f"{REPO}/tle_{y}.parquet"
    tmp = out.with_suffix(".part")
    db.execute(f"""COPY (SELECT norad_id, epoch, mean_motion, eccentricity FROM '{src}'
        WHERE mean_motion > 0
          AND pow(398600.4418 / pow(mean_motion * 2 * pi() / 86400, 2), 1 / 3) * (1 - eccentricity)
              - 6378.137 < {KEEP_HP_KM}
        ORDER BY norad_id, epoch) TO '{tmp}' (FORMAT parquet, COMPRESSION zstd)""")
    tmp.rename(out)
