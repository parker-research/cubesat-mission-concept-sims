# 3U "Dipper" Orbit Propulsion (2026-12)

What propulsion would a 3U CubeSat need to fly a "dipper" orbit (keep the apogee up, and drop the
perigee into the lower thermosphere / ionosphere to sample it, like ESA's Daedalus concept)? How deep can it
dip, and how fast does it come down once the propellant runs out?

```sh
just                                             # full sweep + refresh sweep.png / timelines.png here
cargo run --release -- sweep                     # perigee x thruster grid, ~2 min on 6 cores
                                                 #   -> out/sweep.csv, sweep.png, timelines.png, sweep_runs/*.csv
cargo run --release -- run --thruster electrospray --hp 170 --area 0.02   # -> out/run_*.csv + .png
cargo run --release -- run --thrust 0.05 --isp 230 --prop 0.4 --hp 130 --dip-days 10
cargo test --release
```

Mission profile simulated: circular start (default 400 km, 51.6°, ISS-deploy-like) → retrograde burns
around apogee drop the perigee to the target → station-keeping (prograde at perigee restores the apogee
when it falls >10 km; trims at apogee hold perigee within ±5 km) → propellant gone (or `--dip-days` over)
→ coast to re-entry (80 km).

## Model

* Rust, own Dormand–Prince 5(4) integrator; point mass + J2; altitude above the ellipsoid.
* NRLMSISE-00 density from [`satkit`](https://crates.io/crates/satkit), with its real/forecast
  space-weather record for `--epoch` (default 2027-06-01, declining Solar Cycle 25). Co-rotating
  atmosphere, constant Cd = 2.2, A = 0.01 m² (flying end-on, i.e. a ram-pointing, low-drag attitude), 4 kg wet.
* Finite thrust along ±velocity inside a ±45° true-anomaly window around each apsis, rocket-equation
  mass loss. Burns are planned once per pass from the measured apsis altitudes (vis-viva).
* "Peak heat" is the free-molecular stagnation energy flux ½ρv³ (no accommodation, no attitude).
* Thruster presets are **generic class numbers, not datasheets** (swap in a vendor with
  `--thrust/--isp/--prop`):

| preset | thrust | Isp | propellant | Δv capacity (4 kg wet) |
|---|---|---|---|---|
| coldgas | 10 mN | 65 s | 0.20 kg | 33 m/s |
| monoprop (green, ~1U) | 100 mN | 220 s | 0.30 kg | 168 m/s |
| electrospray / small ion | 0.5 mN | 1500 s | 0.08 kg | 297 m/s |

![sweep](sweep.png)
![timelines](timelines.png)

## Results (default sweep, 2027-06 epoch)

| target perigee | Δv used to get there from 400 km (monoprop) | station-keeping Δv | monoprop: days at target perigee | electrospray: days at target perigee | coast to re-entry after last burn | peak ½ρv³ |
|---|---|---|---|---|---|---|
| 250 km | 45 m/s | 0.2–0.3 m/s/day | 414 | 1292 | ~130–170 d | 0.02 kW/m² |
| 200 km | 59 | 0.85 | 124 | 279 | ~33 d | 0.06 |
| 160 km | 78 | 2.7 | 33 | 79 (just holds) | 3–11 d | 0.25 |
| 150 km | 81 | 4 | 22 | can't hold | ~11 d | 0.4 |
| 130 km | 87 | 12 | 7 | can't hold | ~4 d | 1.5 |
| 120 km | 90 | 23 | 3.4 | can't hold | ~2 d | 3.6 |
| 110 km | 93 | 65 | 1.2 | can't hold | ~0.8 d | 12 |
| 100 km | 96 | 240 | 0.3 | can't hold | ~0.3 d | 55 |

Takeaways:

* **Thrust sets how deep you can go; total impulse sets how long.** With one ±45° burn window per orbit
  (~25% duty) the thrust needed to hold a perigee is roughly
  `F_min ≈ m · (Δv/day) / (86400 · 0.25)`: ~0.5 mN at 160 km, ~0.75 mN at 150 km, ~4 mN at 120 km,
  ~40 mN at 100 km. The 0.5 mN electric preset bottoms out at ~160 km; below that drag outruns it and
  the apogee decays while it burns (× markers). A ~100 mN chemical thruster can hold any perigee here.
* **Getting into the dip costs ~45–95 m/s** (the ideal impulsive Δv is ~5–10% less; the rest is the 45° burn windows).
  Cold gas with 0.2 kg can't even reach a 250 km perigee; it would need ≳0.45 kg of propellant just to
  get to 150 km, with nothing left to hold it.
* **Station-keeping cost grows steeply with depth**: ×5 from 200→150 km, ×6 from 150→120 km, ×10 from 120→100 km. With a 1U green monoprop
  (~170 m/s), a 3U gets ~3 weeks at 150 km or ~3 days at 120 km. Dips below ~120 km are an hours-to-days
  campaign, and ½ρv³ reaches several kW/m² (several times solar), so thermal design becomes a constraint too.
* **Deorbit is fast and passive**: once the burns stop, a 150 km perigee orbit re-enters in ~1–2 weeks,
  a 200 km one in ~1 month. Without propulsion the same 3U (end-on, 4 kg) would stay up ~4.4 years from 400 km.
* A sensible 3U plan: electric propulsion for a long ~160–200 km campaign, or chemical for short, deep
  (110–130 km) dips at the end of the mission that double as the deorbit.

Not modelled: attitude / tumbling (try `--area 0.02–0.034`), lift, thermal response, power for the
electric thruster (~15–30 W at 0.5 mN is a lot for a 3U), more than one burn window per orbit.
