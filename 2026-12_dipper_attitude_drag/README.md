# 3U "Dipper" Orbit from Attitude-Controlled Drag Alone (2026-12)

Can a 3U CubeSat with **no propulsion** turn its orbit into a dipper (apogee high, perigee low) just by
choosing which face it points into the ram? Start: FrontierSat's TLE (NORAD 69015, epoch 2026-12-02,
~491 × 525 km, 97.4° SSO).

```sh
just                                         # all runs to re-entry, ~3 min -> out/, timelines*.png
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

The **sun-tracking** mode is a more realistic operations mode that ignores the apsides. In eclipse the
satellite flies end-on. In sunlight it points a 10 × 34 cm long face squarely at the sun, as a
body-mounted array would need. Its roll about the sun line is still free, so the long axis is rolled
into the velocity for the least drag. The ram cross-section is then
`A = A_long·|ŝ·v̂| + A_end·√(1 − (ŝ·v̂)²)`. It is flown in 10° arcs, with the attitude set at each arc's
midpoint. Eclipse uses satkit's `shadowfunc` (umbra plus half the penumbra).

## Model

* satkit high-precision propagator: EGM2008 4×4 gravity (J2 apsidal rotation, J3 frozen-eccentricity pull),
  NRLMSISE-00 drag with satkit's observed + forecast space weather (NOAA 45-day, then NASA MSAFE monthly
  to late 2041), co-rotating atmosphere. Sun/Moon gravity, tides, relativity and SRP are off.
* Initial state: SGP4 at the TLE epoch, TEME → GCRF.
* Propagated arc by arc at constant attitude, so the integrator never sees a step change in drag. Arc
  lengths come from mean motion, so switch points land a few degrees off at e ≈ 0.01; this doesn't matter
  for windows ≥ 20°.
* FrontierSat: 2.90 kg, 10 × 10 cm end face, 10 × 34 cm long face. Cd 2.2 for both attitudes (assumed).
  Change them with `--mass/--area-low/--area-high/--cd`.
* "Depth" = largest apoapsis − periapsis *radius* over one orbit. The altitude difference also includes
  Earth's 21 km equator-to-pole flattening, which a 97° orbit sweeps through every orbit.

![timelines](timelines.png)

## Results

| attitude law | lifetime | deepest ra − rp | perigee / apogee alt at that point | when |
|---|---|---|---|---|
| always end-on | 11.9 yr | 26 km (natural J2/J3 oscillation) | 495 / 528 km | start |
| always broadside | 6.4 yr | 26 km (natural J2/J3 oscillation) | 494 / 528 km | start |
| sun-tracking, end-on in eclipse | 7.6 yr | 19 km median over life (natural); 31 km on the re-entry orbit | 157 / 193 km | re-entry |
| broadside ±20° around apogee | 10.0 yr | 52 km | 260 / 317 km | day 3627 (26 days before re-entry) |
| broadside ±45° around apogee | 9.0 yr | 75 km | 305 / 380 km | day 3236 (60 days before) |
| **broadside ±90° around apogee** | **8.0 yr** | **81 km** | **320 / 402 km** | day 2839 (65 days before) |
| ±90°, 0.1 m² high-drag area (e.g. deployed panels) | 5.0 yr | 127 km | 260 / 387 km | day 1805 (36 days before) |

Takeaways:

* **Attitude-only drag cannot make a real dipper from ~500 km.** For the first ~6 years the best law
  barely changes the apogee−perigee spread: it stays within the natural 6–26 km eccentricity oscillation
  (the ~100-day ripple in the plot). The orbit mostly decays as a near-circle.
* **The spread only opens up in the last ~1.5 years**, once the orbit is below ~450 km and drag is strong.
  It then swings between ~30 and ~80 km with the same ~100-day cycle. The deepest dip (perigee ~320 km,
  apogee ~400 km) comes about two months before re-entry, and the perigee never gets near the
  lower thermosphere while the apogee is still high.
* **The ceiling is set by the drag-area ratio, not by time.** Once ra − rp is about a density scale height
  times ln(A_high / A_low), the end-on perigee pass removes as much eccentricity as the broadside apogee
  pass adds: ln(3.4) × 40–60 km ≈ 50–80 km for a bare 3U. A 10:1 ratio (0.1 m² panels) only reaches
  ~127 km, because depth grows with the log of the ratio.
* **Wider windows are better** for depth (±90° > ±45° > ±20°), but they spend more time broadside, so they
  shorten the lifetime: 8.0 yr vs 10.0 yr.
* For comparison, `../2026-12_dipper_propulsion` gets a 150 km perigee under a 450 km apogee with
  ~100 m/s of propellant. Attitude-controlled drag isn't a substitute for that. It could still trim the
  eccentricity a little, or speed up deorbit (always broadside cuts the lifetime from 11.9 to 6.4 yr).

* **Sun-tracking doesn't make a dipper either.** It gives a lifetime of 7.6 yr, between end-on and
  broadside, because a sun-facing long face is only partly in the ram. The orbit stays at its natural
  6–26 km spread until re-entry.

## Where perigee and apogee are

The orbit is sun-synchronous, so the longitude of an apsis drifts with every orbit. Latitude and local
solar time (LST) do not drift, so they pin the apsides down geographically. `orbits.csv` gives both for
the lowest and the highest point of each orbit (`perigee_lat_deg`, `perigee_lst_h`, `apogee_lat_deg`,
`apogee_lst_h`). The run table and the plot captions show them for the deepest orbit.

* **At the start, and for the whole life of the uncontrolled modes, perigee is at low northern latitudes
  and apogee is over the south pole.** At epoch the perigee is 491 km at 13°N, 23:00 LST (the descending,
  night-side pass), and the apogee is 525 km at 80°S. Under always end-on, always broadside and
  sun-tracking, 100% of orbits have their lowest point between 0° and 30°N and their highest point
  beyond 60°S. Two things add up here. J3's frozen eccentricity keeps the radius periapsis on the
  northern side (ω ≈ 90°). Earth's 21 km flattening then makes the polar passes higher in altitude, so the
  lowest point is pulled toward the equator and the highest point toward the pole. The flattening is about
  as large as the natural ra − rp, so it decides where the extremes are.
* **The apogee-window laws start moving the apsides as the spread grows.** For ±90°, 77% of orbits keep
  the northern-perigee/southern-apogee pattern, but only ~60% do in the last 10% of the life. When the
  orbit is deepest the perigee is at 35–70°N and the apogee stays at 81–83°S.
* **This affects the sun-tracking mode.** The low northern perigee is on the night pass, so it falls
  mostly in eclipse, where sun-tracking flies end-on. Some of its sunlit drag therefore lands near apogee.
  With the bare 3U this is too weak to see. With the 1 m² array it may be why sun-tracking reaches 110 km
  of depth against 35 km for always face-on (table below). That is seasonal geometry, not control: it would
  change with LTAN and with the time of year.

## Minor result: the extreme case, a 1 m² solar array

What if the premise is pushed as far as it goes? Hypothetically, give the 3U a ~1 m² deployable array that can
be turned face-on into the ram (1.0 m²) or edge-on (0.02 m², the body end plus the array edges):

```sh
cargo run --release -- --out out/1m2_array --area-low 0.02 --area-high 1.0
```

| attitude rule | lifetime | deepest apogee − perigee | perigee / apogee then | apogee when perigee crosses 250 km |
|---|---|---|---|---|
| always edge-on | 8.0 yr | 26 km (natural) | 494 / 528 km | ~282 km |
| always face-on | 53 days | 35 km | 452 / 492 km | ~280 km |
| sun-tracking (array at the sun), edge-on in eclipse | 111 days | 110 km | 132 / 242 km (re-entry orbit) | – |
| face-on ±20° around apogee | 2.0 yr | 161 km | 236 / 399 km | ~408 km |
| face-on ±45° around apogee | 340 days | 193 km | 260 / 453 km | ~442 km |
| face-on ±90° around apogee | 128 days | 197 km | 185 / 382 km | ~434 km |

![1 m² array timelines](timelines_1m2_array.png)

With a 50:1 area ratio the premise does make a dipper: a ~250 km perigee under a ~400–450 km apogee.
That geometry only lasts the final 6–26 days before re-entry (the right-hand plots), though. The ±20°
law is the best compromise: it reaches a 236 × 399 km orbit and the satellite lasts 2 years, against
months for the wider windows. Even here the apogee is dragged down with the perigee. A 50:1 ratio only
buys ~2.4× the bare-3U depth (197 vs 81 km); the log scaling, ln(50) / ln(3.4), predicts ~3×.
A sustained deep dip still needs propulsion.
