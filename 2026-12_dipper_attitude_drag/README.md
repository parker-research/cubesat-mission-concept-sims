# 3U "Dipper" Orbit from Attitude-Controlled Drag Alone (2026-12)

Can a 3U CubeSat with **no propulsion** turn its orbit into a dipper (apogee high, perigee low) just by
choosing which face it points into the ram? Start: FrontierSat's TLE (NORAD 69015, epoch 2026-12-02,
~491 × 525 km, 97.4° SSO).

```sh
just                                         # all runs to re-entry, ~2 min -> out/orbits.csv, timelines.png
cargo run --release -- --area-high 0.1 --widths 90 --out out/panels   # e.g. with deployed panels
cargo test --release
```

## Mechanism

Drag only removes energy, but where it removes it sets the orbit's shape. Braking near apogee lowers the
perigee (eccentricity grows). Braking near perigee lowers the apogee (the orbit circularises). So:

* **broadside** (10 × 34 cm face into the ram, 0.034 m²) within ±w of argument of latitude around the
  apogee measured on the previous orbit (this tracks J2's ~3.5°/day apsidal rotation);
* **end-on** (0.01 m²) the rest of the orbit. Attitude changes are instantaneous.

w = 90° is the greedy law: brake wherever braking grows eccentricity (`e + cos ν < 0`).

## Model

* satkit high-precision propagator: EGM2008 4×4 gravity (J2 apsidal rotation, J3 frozen-eccentricity pull),
  NRLMSISE-00 drag with satkit's observed + forecast space weather (NOAA 45-day, then NASA MSAFE monthly
  to late 2041), co-rotating atmosphere. Sun/Moon gravity, tides, relativity and SRP are off.
* Initial state: SGP4 at the TLE epoch, TEME → GCRF.
* Propagated arc by arc at constant attitude, so the integrator never sees a step change in drag. Arc
  lengths come from mean motion, so switch points land a few degrees off at e ≈ 0.01; this doesn't matter
  for windows ≥ 20°.
* 4 kg, Cd 2.2 for both attitudes. FrontierSat's real mass and geometry weren't found; set them with
  `--mass/--area-low/--area-high/--cd`.
* "Depth" = largest apoapsis − periapsis *radius* over one orbit. The altitude difference also includes
  Earth's 21 km equator-to-pole flattening, which a 97° orbit sweeps through every orbit.

![timelines](timelines.png)

## Results

| attitude law | lifetime | deepest ra − rp | perigee / apogee alt at that point | when |
|---|---|---|---|---|
| always end-on (no control) | > 14.8 yr | 26 km (natural J2/J3 oscillation) | 495 / 528 km | start |
| always broadside | 7.4 yr | 36 km | 102 / 148 km | re-entry |
| broadside ±20° around apogee | 14.0 yr | 45 km | 332 / 380 km | day 4722 |
| broadside ±45° around apogee | 10.9 yr | 72 km | 276 / 350 km | day 3929 |
| **broadside ±90° around apogee** | **9.1 yr** | **84 km** | **198 / 288 km** | day 3324 (last ~week) |
| ±90°, 0.1 m² high-drag area (e.g. deployed panels) | 6.5 yr | 127 km | 172 / 299 km | last days |

Takeaways:

* **Attitude-only drag cannot make a real dipper from ~500 km.** The best law adds only ~15 km of
  apogee−perigee spread over the first ~7 years, on top of the ±10 km natural eccentricity oscillation
  (the ~100-day ripple in the plot). The orbit mostly decays as a near-circle.
* **The spread only opens up at the very end**, when the orbit is below ~350 km and drag is strong. The
  deepest dip (perigee ~200 km, apogee ~290 km) lasts days before re-entry.
* **The ceiling is set by the drag-area ratio, not by time.** Once ra − rp is about a density scale height
  times ln(A_high / A_low), the end-on perigee pass removes as much eccentricity as the broadside apogee
  pass adds: ln(3.4) × 40–60 km ≈ 50–75 km for a bare 3U. A 10:1 ratio (0.1 m² panels) only reaches
  ~127 km, because depth grows with the log of the ratio.
* **Wider windows are better** for depth (±90° > ±45° > ±20°), but they spend more time broadside, so they
  shorten the lifetime: 9.1 yr vs 14 yr.
* For comparison, `../2026-12_dipper_propulsion` gets a 150 km perigee under a 450 km apogee with
  ~100 m/s of propellant. Attitude-controlled drag isn't a substitute for that. It could still trim the
  eccentricity a little, or speed up deorbit (always broadside halves the lifetime).
