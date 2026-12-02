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

Mission profile simulated: a 450 km circular, **noon-midnight sun-synchronous orbit** (SSO: inclination
97.2°, set from J2 so the orbit plane keeps its angle to the Sun; ascending node at local noon on the start date,
`--ltan 12`) → retrograde burns around apogee drop the perigee to the target → station-keeping (prograde at
perigee restores the apogee when it falls >10 km; trims at apogee hold perigee within ±5 km) → propellant gone
(or `--dip-days` over) → coast to re-entry (80 km). Use `--h0`, `--incl` or `--ltan` for other orbits.

Where the dips happen: the first lowering burn is placed at the descending node (midnight side, equator), so
the first perigee is at the noon-side equator. J2 then turns the perigee backwards around the orbit at
~4°/day, so it passes over the south pole to the midnight-side equator in ~45 days and comes back in ~90.
Short campaigns sample one local time and latitude band; long ones sample them all.

## Model

* Rust, own Dormand–Prince 5(4) integrator; point mass + J2; altitude above the ellipsoid.
* NRLMSISE-00 density from [`satkit`](https://crates.io/crates/satkit), with its real/forecast
  space-weather record for `--epoch` (default 2027-06-01, declining Solar Cycle 25). Co-rotating
  atmosphere, constant Cd = 2.2, A = 0.01 m² (flying end-on, i.e. a ram-pointing, low-drag attitude), 4 kg wet.
* Finite thrust along ±velocity inside a ±45° true-anomaly window around each apsis (`--arc`), rocket-equation
  mass loss. Burns are planned once per pass from the measured apsis altitudes (vis-viva).
* Adaptive apogee maintenance: if a perigee burn can't finish inside its window and the next top-up isn't
  any smaller (i.e. drag is winning), the perigee window widens by 10° per orbit, up to ±90°. It narrows back
  by 2° per orbit once burns finish. Past ±90° a prograde burn raises the perigee more than the apogee.
  Wider windows are less efficient per m/s, so this costs low-thrust thrusters ~5% of their time at
  180–200 km, but lets the 0.5 mN electrospray hold 150–160 km, which it otherwise can't.
* "Peak heat" is the free-molecular stagnation energy flux ½ρv³ (no accommodation, no attitude).
* Thruster presets are **generic class numbers, not datasheets** (swap in a vendor with
  `--thrust/--isp/--prop`):

| preset | thrust | Isp | propellant | Δv capacity (4 kg wet) |
|---|---|---|---|---|
| coldgas | 10 mN | 65 s | 0.20 kg | 33 m/s |
| monoprop (green, ~1U) | 100 mN | 220 s | 0.30 kg | 168 m/s |
| electrospray / small ion | 0.5 mN | 1500 s | 0.08 kg | 297 m/s |
| resistojet (water, ~0.5U tank, ~20–30 W) | 5 mN | 120 s | 0.40 kg | 124 m/s |

![sweep](sweep.png)
![timelines](timelines.png)

## Results (default sweep: 450 km noon-midnight SSO, 2027-06 epoch)

| target perigee | Δv used to get there from 450 km (monoprop) | station-keeping Δv | monoprop: days at target perigee | electrospray: days at target perigee | water resistojet: days at target perigee | coast to re-entry after last burn* | peak ½ρv³ |
|---|---|---|---|---|---|---|---|
| 250 km | 59 m/s | 0.3–0.4 m/s/day | 263 | 810 | 167 | 131–187 days | 0.02 kW/m² |
| 200 km | 80 | 0.9 | 99 | 235 | 47 | 37–70 | 0.08 |
| 180 km | 87 | 1.4 | 58 | 130 | 26 | 24–41 | 0.12 |
| 160 km | 92 | 2.9 | 26 | 69 | 7.4 | 12–23 | 0.29 |
| 150 km | 95 | 3.8 | 19 | 46 | 4.9 | 9–16 | 0.41 |
| 140 km | 98 | 6.2 | 11 | can't hold (31 d, apogee sags)† | 2.5 | 7–11 | 0.75 |
| 130 km | 101 | 11 | 5.9 | can't hold | 1.2 | 4.5–6.1 | 1.5 |
| 120 km | 104 | 24 | 2.7 | can't hold | 0.3‡ | 2.0–2.9 | 4.6 |
| 110 km | 107 | 68 | 0.9 | can't hold | 0.05‡ | 0.6–1.2 | 18 |
| 100 km | 118 | 390 | can't hold‡ | can't hold | can't reach‡ | ~0.1 | 109 |

\* The coast time depends on where the orbit is in its control cycle when the burns stop, not just on the
target perigee. The apogee is somewhere in its 440–450 km sawtooth and the perigee within ±5 km of target.
J2 also keeps rotating the perigee toward or away from the equator, and because Earth is ~21 km fatter at the
equator, a perigee drifting equatorward loses altitude with no drag at all. The range is the monoprop
stopped at 10%, 30%, 50%, 70% and 90% of its propellant lifetime and at depletion
(`run --hp <km> --dip-days <d>`). Expect about ±25–30% around the middle of the range.

† Thrust-limited: even with the widest (±90°) perigee window, drag at a 140 km perigee takes out more per
orbit than 0.5 mN can put back, and the apogee sagged to 417 km by the time the propellant ran out.
Runs only count as holding if the apogee is still within 20 km of the start altitude when the burns stop.

‡ Propellant-limited, not thrust-limited: lowering the perigee this far leaves only a few to ~12 m/s, gone
within hours (the monoprop's apogee fell to 298 km in 0.13 days at 100 km; the resistojet can't even finish
lowering to 100 km). Wider burn windows don't help here (they make lowering less efficient); only more
propellant, or a lower starting orbit, does.

Takeaways:

* **Thrust sets how deep you can go; total impulse sets how long.** With the perigee burn window opened up
  to ±90° (~50% duty, ~85% efficient) the thrust needed to hold a perigee is roughly
  `F_min ≈ m · (Δv/day) / (86400 · 0.4)`: ~0.45 mN at 150 km, ~0.7 mN at 140 km, ~3 mN at 120 km,
  ~45 mN at 100 km. The 0.5 mN electric preset bottoms out at ~150 km; below that drag outruns it and
  the apogee decays while it burns (× markers). The 5 mN water resistojet and ~100 mN monoprop have the
  thrust to go deeper (~110 km); there they run out of propellant within hours instead.
* **Getting into the dip costs ~60–120 m/s** from 450 km, ~15 m/s more than from 400 km (the ideal impulsive
  Δv is 57–101 m/s; the rest is the 45° burn windows). Cold gas with 0.2 kg (33 m/s) can't even reach a
  250 km perigee.
* **The water resistojet is thrust-rich but Isp-poor.** At 5 mN it can go nearly as deep as the monoprop,
  but at 120 s it spends ~65–112 of its 124 m/s just lowering the perigee. That leaves a quarter to two-thirds
  of the monoprop's time at target: ~5 days at 150 km, ~47 days at 200 km. Water is safe, dense and cheap to
  fly, so more tank (propellant) buys time almost linearly; starting lower also helps.
* **Station-keeping cost grows steeply with depth**: ×4 from 200→150 km, ×6 from 150→120 km, ×16 from
  120→100 km. With a 1U green monoprop (~170 m/s), a 3U gets ~19 days at 150 km or ~3 days at 120 km. Dips
  below ~120 km are an hours-to-days campaign, and ½ρv³ reaches several kW/m² (several times solar), so
  thermal design becomes a constraint too.
* **Deorbit is fast and passive**: once the burns stop, a 150 km perigee orbit re-enters in ~1.5–2 weeks,
  a 200 km one in ~5–10 weeks. Without propulsion the same 3U (end-on, 4 kg) would stay up ~8 years from 450 km
  (`run --thruster none --max-days 9000`; rough, as it runs past the end of the space-weather forecast).
* A sensible 3U plan: electric propulsion for a long ~180–250 km campaign, or chemical for short, deep
  (110–130 km) dips at the end of the mission that double as the deorbit.

Not modelled: attitude / tumbling (try `--area 0.02–0.034`), lift, thermal response, power for the
electric thruster (~15–30 W at 0.5 mN is a lot for a 3U), more than one burn window per orbit.

### Do-it-yourself (DIY) thruster options

Options a university lab could plausibly build, with mid-range specs from a 2026-12 CubeSat propulsion
trade survey (not datasheets), at a 3.5 kg wet mass. Reaching 200 / 150 km from 450 km takes ~80 / 95 m/s;
holding the perigee takes ~0.1 mN at 200 km, ~0.4 mN at 150 km and ~1 mN at 130 km (F_min above, at 3.5 kg).

| DIY option | Verdict for a dipper | Sim result (3.5 kg) |
|---|---|---|
| **Water resistojet** (2 mN, Isp 80 s) | **Best DIY all-rounder, if the tank is big.** Thrust to hold 150 km; safest to handle. | 0.30 kg water = 70 m/s, can't reach 200 km. 0.45 kg = 108 m/s: 6.5 days lowering, **1.2 days at 150 km**, re-entry 11 days later. Can't reach 130 km. |
| **ABS/GOX hybrid** (5 N, Isp 220 s, 0.2 kg) | **Deepest dips**, if the pressurized oxygen clears launch safety. | 127 m/s: **8.4 days at 150 km** or 1.1 days at 120 km; lowering takes hours. But holding needs a burn about every orbit (~250 ignitions at 150 km), likely beyond any demonstrated relight count. |
| **Electrospray** (100 µN, Isp 1500 s, 0.05 kg) | **Longest campaign, shallow dips only:** bottoms out around 200 km at 100 µN. | 220 km: 100 days lowering, then **206 days holding**. |
| Liquefied / compressed cold gas | Plenty of thrust, far too little Δv (5–40 m/s). | Butane, 20 mN, Isp 65 s, 0.2 kg = 37 m/s: can't reach even 250 km. |
| PPT, vacuum arc, RF electrothermal | Out: ≤ 20 m/s can't lower from 450 km, and PPT / vacuum-arc thrust can't hold below ~250 km. | not run |

The biggest lever is the starting orbit, not the thruster: most of the Δv goes into getting down, not staying
down, so a lower deployment makes every option here (even cold gas) more usable. Not modelled: the hybrid's
ignition count and minimum impulse bit, and power limits on the electric options (2–5× longer in calendar time).
Reproduce a row with overrides, e.g.
`just run --mass 3.5 --thruster resistojet --thrust 0.002 --isp 80 --prop 0.45 --hp 150` (thrust in newtons).

## Glossary

Terms and abbreviations used in this README, the command-line flags, the console table and the CSV columns.

**Orbit and mission**

* **Apogee / perigee**: highest / lowest point of the orbit. **Apsis** (plural apsides): either one.
* **ha / hp** (`--hp`, `hp_*` columns): apogee / perigee altitude, in km above the Earth ellipsoid.
* **h0** (`--h0`): altitude of the circular starting orbit; the apogee is kept near it.
* **Dipper orbit**: an elliptical orbit whose perigee dips into the upper atmosphere to sample it.
* **Station-keeping**: the small, repeated burns that hold the orbit in place against drag.
* **Prograde / retrograde**: thrusting along / against the direction of travel.
* **True anomaly**: angle along the orbit measured from perigee; the burn windows are ±45° (`--arc`) around an apsis, and the perigee one can widen to ±90°.
* **Vis-viva**: the two-body equation for orbital speed at a given radius, used to plan each burn.
* **J2**: the main term of Earth's gravity due to its equatorial bulge (flattening).
* **Epoch** (`--epoch`): the simulated start date; it sets solar activity and so atmospheric density.
* **ESA Daedalus**: a proposed European Space Agency Earth Explorer mission that dips to ~150 km.
* **SSO, sun-synchronous orbit**: a near-polar orbit (~97° at 450 km) whose plane turns 360° per year with J2,
  so it keeps the same angle to the Sun. **Noon-midnight**: the plane contains the Sun line, so the orbit crosses
  the equator at local noon and midnight (the opposite of a dawn-dusk orbit along the terminator).
* **LTAN** (`--ltan`): local time of the ascending node, the local solar time where the orbit crosses the equator
  heading north. **RAAN**: right ascension of the ascending node, its direction in inertial space.

**Spacecraft and propulsion**

* **3U / 1U**: CubeSat size in 10 cm units; a 3U is 10 × 10 × 34 cm. **CDS**: the CubeSat Design Specification (it caps a 3U at 4 kg).
* **Wet / dry mass**: with / without propellant.
* **Δv, dv** (`dv_*` columns): delta-v, the velocity change a burn gives or a manoeuvre needs [m/s].
  **dv_cap / dv_capacity**: total Δv the propellant can give, from the rocket equation.
* **Isp** (`--isp`): specific impulse [s], how efficiently a thruster uses propellant (Δv = Isp · g₀ · ln(wet/dry)).
* **mN**: millinewton (thrust). **F_min**: the minimum thrust needed to hold a given perigee.
* **Cold gas**: compressed or liquefied gas (e.g. butane, R-236fa refrigerant) vented through a nozzle.
* **Monoprop / green monopropellant**: a single liquid propellant decomposed over a catalyst;
  **AF-M315E** (ASCENT) and **LMP-103S** are the low-toxicity ("green") propellants used in CubeSat modules.
* **Electrospray**: electric propulsion that accelerates ions from an ionic liquid; high Isp, very low thrust.
* **Resistojet**: an electrothermal thruster that heats propellant (here water, to steam) with an electric
  resistor before expanding it through a nozzle; better Isp than cold gas, more thrust than electrospray.
* **ABS/GOX hybrid**: a rocket burning a solid ABS-plastic grain with gaseous oxygen (GOX); restartable by re-igniting.
* **PPT, pulsed plasma thruster**: ablates PTFE (Teflon) with capacitor-driven sparks. **Vacuum arc**: the same idea
  with a metal cathode. **RF electrothermal**: heats gas with a radio-frequency plasma. **µN**: micronewton.
* **Minimum impulse bit**: the smallest single burn a thruster can reliably deliver.
* **Total impulse**: thrust × burn time summed over the mission; it sets how much Δv the propellant buys.
* **Duty cycle**: fraction of each orbit spent burning (~25% for one ±45° window, ~50% at ±90°).

**Atmosphere and model**

* **NRLMSISE-00**: the US Naval Research Laboratory empirical atmosphere model (density vs altitude, place, time and solar activity).
* **Space weather**: solar radio flux (F10.7) and geomagnetic indices that drive upper-atmosphere density.
* **Cd** (`--cd`): drag coefficient. **A** (`--area`): area facing the oncoming air [m²].
* **Ram / ram-pointing**: the direction of travel through the air; flying end-on into it gives the least drag.
* **FMF, free-molecular flow**: the regime where air molecules rarely collide with each other near the spacecraft (true above ~100–120 km).
* **½ρv³** (`peak_heat_*` columns): free-stream kinetic energy flux, an upper bound on aerodynamic heating
  in free-molecular flow (ρ = air density, v = speed relative to the air).
* **Dormand–Prince 5(4)**: the adaptive-step Runge–Kutta integrator used to propagate the orbit.

**Output columns** (`out/sweep.csv`; the console table uses shorter names for the same values)

* `days_to_dip` (`to_dip`): days from start until the perigee first reaches the target (±5 km).
* `dip_days` (`dip_d`): days holding the target perigee, from reaching it until the propellant is gone (or `--dip-days`).
* `hp_mean_km`, `hp_min_km`: mean / lowest measured perigee while holding.
* `dv_per_day_ms`, `prop_g_per_day`, `drag_dv_per_day_ms`: station-keeping Δv, propellant (grams) and Δv lost to drag, per day.
* `reached`: the target perigee was reached. `sustained`: it was held until the propellant ran out, with the apogee still within 20 km (2 × `--ha-band`) of the start altitude.
* `deorbit_days_after_stop` (`deorb_d`): days from the last burn to re-entry (80 km).
* `end`: `reentry` (re-entered after the last burn), `reentry_while_burning` (thrust could not hold the perigee),
  `max_days` (still in orbit at `--max-days`).
* Per-orbit logs (`out/sweep_runs/*.csv`, `out/run_*.csv`): one row per perigee pass with `phase` = `lower`
  (lowering perigee), `dip` (holding the target perigee) or `coast` (no more burns).
