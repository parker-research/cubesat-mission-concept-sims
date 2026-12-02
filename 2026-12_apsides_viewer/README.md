# Apsides Viewer (2026-12)

Interactive perigee/apogee history of any satellite by NORAD id, over its whole TLE record from
[juliensimon/space-track-tle-history](https://huggingface.co/datasets/juliensimon/space-track-tle-history)
(the same dataset as [`2026-12_dipper_missions`](../2026-12_dipper_missions)). Add several satellites to
compare them. A second plot below shows a derived quantity, with its x axis linked to the first.

```sh
just run 25544 39452   # cargo run --release -- <norad ids...>; more can be added in the UI
just test
```

**Data.** On first use of a NORAD id, the app downloads the CelesTrak SATCAT (`data/satcat.csv`) for the
name and launch/decay years. It then uses DuckDB over `hf://` to read only those years of the dataset,
keeps that object's rows and caches them in `data/tle_<norad>.parquet`. Needs `HF_TOKEN` (env or
`../.env`) and the dataset's terms accepted once on its HF page. Every row group holds all objects, so
this scans each year's file: ~5 s per year of the object's life (ISS, 1998–2026: 140 s, 52 852 TLEs,
2.6 MB). Later loads are offline. The dataset has mean elements only (no TLE lines), so each TLE is rebuilt
from `epoch, mean_motion, eccentricity, inclination, raan, arg_perigee, mean_anomaly, bstar`.

**Propagation (satkit).** Each TLE is propagated with SGP4 (WGS72) over one orbit from its epoch, at 72
points. Perigee/apogee are the min/max height above the WGS84 ellipsoid along that orbit. These are
osculating extremes, not mean-element values. They differ from `a(1∓e) − Rₑ` by up to ~20 km in LEO
(Earth's oblateness and J2 short-period terms).

**Derived quantities** (lower plot, log10), from NRLMSISE-00 density (satkit, with the historical space
weather record) and the speed relative to a co-rotating atmosphere, below 1000 km:

| quantity | formula |
|---|---|
| peak free-molecular heat flux | q = ½ ρ v³, max along the orbit |
| orbit-average free-molecular heat flux | mean of ½ ρ v³ over the orbit |
| density at peak heating | ρ |
| peak dynamic pressure | ½ ρ v² |

This is free-molecular (rarefied-flow) aerodynamic heating with accommodation coefficient α = 1, an upper
bound: all the incident kinetic energy of the neutrals becomes heat. Multiply by α (≈ 0.8–1 for typical
surfaces) and by the ram area for watts.

Limits: one orbit per TLE, so the heating is sampled every 5° of mean anomaly. The true perigee peak can
fall between samples (≲ 1 % for near-circular orbits, more for very eccentric ones). Before 1957 / beyond
the space-weather forecast NRLMSISE falls back to default F10.7/Ap. Propagating the ISS's 52 852 TLEs takes a few seconds.
