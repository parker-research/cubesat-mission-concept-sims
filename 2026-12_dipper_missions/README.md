# Historical "Dipper" Missions in the TLE Record (2026-12)

Which satellites have deliberately held their perigee down in the ignorosphere (below ~200 km) for
weeks or months? This searches the whole Space-Track TLE history (1959–2026,
[juliensimon/space-track-tle-history](https://huggingface.co/datasets/juliensimon/space-track-tle-history))
and plots perigee/apogee for every mission it finds. It is the real-world companion to
[`2026-12_dipper_propulsion`](../2026-12_dipper_propulsion).

```sh
just fetch          # uv run fetch.py: slow-ish, ~1.2 GB into data/, resumable per year (HF_TOKEN from ../.env)
just analyse        # cargo run --release: ~15 s -> out/dips.csv, out/missions/<category>/<norad>_<name>_<cospar>.png
                    #   (--plain-filenames: <norad>.png), overview + grid
cargo run --release -- --hp-max 180 --min-days 30   # stricter definition
cargo test --release
```

**Fetch** (`fetch.py`, DuckDB over `hf://`): the archive is 12.6 GB, which doesn't fit on the dev box. It
keeps only `norad_id, epoch, mean_motion, eccentricity`, and only TLEs with perigee < 600 km
(about 6% of the archive). DuckDB reads only those columns over HTTP. It also saves the public CelesTrak
SATCAT for names, owners and object types, since the dataset has NORAD ids only. You must accept the
dataset's terms once on its HF page.

**Analysis** (`src/main.rs`, Rust + DuckDB + plotters):

1. Perigee/apogee from the mean elements: a from mean motion, h = a(1 ∓ e) − 6378 km. Median-of-3 on each series removes single bad TLEs.
2. A **dive** is a run of TLEs with perigee < 200 km and apogee < 6000 km. Gaps or excursions above 200 km
   shorter than 5 days don't end it. The apogee cap (`--ha-max`) excludes decaying Molniya/GTO/HEO objects
   whose perigee sits low for years without any effort. With no cap, 26 of those pass on TLE noise. 6000 km
   lets in NASA's Atmosphere Explorers (apogee up to 4300 km) and nothing else; the next object up is
   Cosmos 434 at ~7200 km.
3. A **dip** (campaign) is a group of dives with gaps of at most 30 days between them (`--campaign-gap`), so
   repeated short dives count together. Its dives must add up to at least 21 days below 200 km (`--min-days`).
4. **Intentional** means the semi-major axis rises by more than 1 km between TLEs at least twice during the dip.
   Drag can only lower a, so each rise is a thruster burn. A natural decay through 200 km never
   qualifies. Rocket bodies and debris (SATCAT `R/B`, `DEB`) are dropped: their only "rises" are TLE noise.
5. **Category** (`category` column, `out/missions/military/` vs `out/missions/potentially_scientific/`):
   *military* = US NRO cover names ("OPS …") or Soviet/Russian "COSMOS …". Among satellites held this low,
   these are the film-return photo-reconnaissance programmes. Everything else is *potentially scientific*,
   including China's dual-use FSW recoverable satellites. `top_missions.png` shows the longest non-military
   missions plus at most 3 military ones (`--grid-military`).

No satkit here: the analysis only needs the TLE mean elements, so it never propagates an orbit.

![overview](overview.png)
![top missions](top_missions.png)

## Results (default thresholds)

**165 satellites, 166 dips.** `out/dips.csv` has one row per dip, with `days_below` (summed over its dives),
`span_days` and `dives`. Its `min_perigee_km` includes the final plunge when the dip ends in re-entry
(`reentered = true`). 23 dips have more than one dive. Most are reconnaissance satellites whose saw-tooth
re-boosts lift the perigee just above 200 km between dives (e.g. Cosmos 2495: 9 dives, 50 days below). 156 satellites (157 dips) are military and 9 potentially scientific.

| owner | satellites | dip starts | median / longest dip (days below 200 km) | what they are |
|---|---|---|---|---|
| US | 41 | 1968–1983 | 55 / 191 days | KH-9 Hexagon (~160 × 250 km, up to 191 days) and KH-8 Gambit (perigee 120–130 km) reconnaissance satellites ("OPS …") |
| US (NASA) | 2 | 1973–1975 | 318 / 341 days | Atmosphere Explorers: Explorer 51 / AE-C (perigee 117–200 km, apogee up to 4300 km) and Explorer 55 / AE-E (perigee 137–150 km), each about a year in the ignorosphere |
| USSR / Russia | 115 | 1977–2015 | 52 / 133 days | Yantar / Kobalt / Kobalt-M film-return reconnaissance ("Cosmos …", ~170 × 330 km, saw-tooth re-boosts every ~2 weeks) |
| China | 6 | 1992–2006 | 49 / 74 days | FSW-2/-3 recoverable satellites, SJ-8 |
| Japan | 1 | 2019 | 24 days | SLATS / Tsubame: the only dedicated very-low-orbit technology demonstrator (stepped down to 167 km on gas-jet + ion engine) |

Takeaways for a CubeSat dipper:

* Long dips (months below 200 km) have only ever been done by large reconnaissance spacecraft with big
  propellant budgets, and by NASA's Atmosphere Explorers. Their typical operating point was a perigee of 150–180 km with the apogee at 250–350 km, re-boosted every
  1–3 weeks.
* Nothing after 2019, and no small satellites. GOCE (perigee ≥ 224 km) and any 2020s VLEO
  demonstrators that stayed above 200 km, or went below it for under 21 days, aren't listed. Try `--hp-max 260`.
* Explorers 51 and 55 are the closest analogues to a science dipper: elliptical orbits whose perigee was held
  at ~120–150 km for about 11 months, with the apogee brought down from thousands of km over the mission.

Limits: a dip needs 21 days below 200 km in total, so a single short dive, or a few dives more than 30 days
apart, is missed by design (lower `--min-days` or raise `--campaign-gap`). A dive seen in only one TLE is
removed by the median filter, so dives of a day or less don't count. The 1 km boost threshold is just above TLE noise for
these objects. Payloads with very noisy TLEs could still show up as false positives, so look at the plot.
Only orbit *raises* count as evidence of intent. Explorer 54 (AE-D, 1975–76) spent its whole 5-month life
with perigee at 103–151 km, but its semi-major axis never rose in the TLEs, so it reads as passive decay and
isn't listed.
