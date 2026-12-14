# Orbit Propagation in the 2026-12 Dipper Sims (2026-12)

How the two 2026-12 dipper projects that model thrust or drag propagate their orbits, which approach to
use for future projects, and a timing comparison that propagates FrontierSat to re-entry with each one.

## 1. `2026-12_dipper_propulsion` (thruster scenarios)

**Propagator:** a hand-written one in Rust. The only thing it takes from the `satkit` crate (v0.24.3) is the
atmosphere model (NRLMSISE-00 density with space weather). The integrator is its own Dormand–Prince 5(4)
(`dp45`, `src/main.rs:176`).

**Equations** (`deriv`, `src/main.rs:150`). The state is position, velocity and mass in an Earth-centred
inertial frame:

- **Gravity:** point mass plus J2 only: a = −μr/r³ plus the J2 term, scaled by (1 − 5z²/r²), or
  (3 − 5z²/r²) for the z component. Constants: μ = 3.986004418e14, J2 = 1.08262668e-3, WGS-84 equatorial
  radius.
- **Drag:** a = −½ρ(CdA/m)|v_rel|·v_rel. The air rotates with the Earth (v_rel = v − ω_E × r), ρ comes from
  NRLMSISE-00, and Cd = 2.2 is constant.
- **Thrust:** F/m along ±velocity. Mass drops as ṁ = −F/(Isp·g₀), which is the rocket equation.
- **Burn planning:** vis-viva, using the apsis altitudes measured on each pass.
- Altitude is measured above the WGS-84 ellipsoid, and re-entry is declared at 80 km.

**Time step:** adaptive.

- The first step is 10 s. The step is capped at **60 s while coasting** and **5 s while burning**. It is also
  shortened so that it stops exactly when the planned Δv is reached or the propellant runs out, with a floor
  of 1 ms (`src/main.rs:419`).
- Error tolerance is 1 cm on position and 1e-5 m/s on velocity, checked component by component.
- After an accepted step the next step can grow or shrink by a factor of 0.2× to 5×. After a rejected step it
  shrinks by 0.1× to 0.9× (`src/main.rs:433–436`).

## 2. `2026-12_dipper_attitude_drag` (drag only: no thruster, the attitude changes the drag area)

**Propagator:** satkit's high-precision propagator (`satkit::orbitprop::propagate`). The starting state comes
from SGP4 on FrontierSat's TLE and is converted from the TEME frame to GCRF.

**Equations and force model** (`settings()`, `src/main.rs:115`):

- EGM2008 gravity to degree and order 4, which covers J2, J3 and J4.
- NRLMSISE-00 drag with space weather and an atmosphere that rotates with the Earth.
- Turned off: Sun and Moon gravity, tides, the relativistic correction, and solar radiation pressure.
- The drag area changes between arcs (broadside or end-on). Each arc is a separate `propagate` call, so the
  integrator never steps across a sudden change in drag.

**Time step:**

- **Integrator:** satkit's default, the adaptive **Verner 9(8) Runge–Kutta (RKV98)**, at its default
  tolerances of 1e-8 absolute and 1e-8 relative. The project sets no fixed step or step limit.
- **Between arcs:** each arc starts with the step the previous arc ended on
  (`initial_step_secs = next_step_secs`, minimum 1 s).
- **Arc length:** set from the mean motion. It is the attitude window, a fraction of an orbit.
- **Other fixed spacings:** the Earth-orientation and frame terms are precomputed on a **120 s** grid, and the
  results are sampled every **≤30 s** along each arc to find altitude and apsides. Neither of these is an
  integration step.

The RKV98 default and its tolerances were taken from satkit 0.24.3's source code, not from logging the step
sizes either simulation actually used.

## Which is better?

**Short answer:** use satkit's propagator, the one `2026-12_dipper_attitude_drag` uses, as the default for
future projects. Keep the hand-written Dormand–Prince only for quick parameter sweeps, where speed matters
more than accuracy.

### How the two compare

| | Hand-written DP5(4) (propulsion) | satkit RKV98 (attitude_drag) |
|---|---|---|
| Gravity | J2 only | EGM2008 4×4, which adds J3 and J4. Higher degree is one setting away |
| Starting state | Ideal circular orbit | Real TLE via SGP4, converted to GCRF |
| Earth orientation | None. Uses one constant rotation rate | Full: precession, nutation and Earth-orientation parameters |
| Accuracy control | 1 cm on position, 1e-5 m/s on velocity. Fine for this use | 1e-8 relative. Tighter than needed |
| Thrust and mass loss | Built in: mass is part of the state | Thrust is supported (`SatProperties::thrust_accel`, `ContinuousThrust`). Mass is not integrated |
| Burn start and stop | Window checked only at the start of each step, so a burn can start up to ~60 s (about 4° of orbit) late. Fine for ±45° windows | Each burn or attitude arc is a separate call, so no step crosses a switch |
| Testing | One energy-conservation test | A maintained library, tested against reference orbits |
| Speed | 1 min 41 s for FrontierSat to re-entry (see the timing section below) | 1 min 10 s for the same run, ~1.4× faster |

### Is the propulsion project's propagator good enough?

Yes, for the question it asks. Its results are rough design numbers: Δv per day, days spent at each perigee
and how deep it can dip. Those depend mostly on the atmosphere model and on J2, and the uncertainty in density
(±30% or more) is much bigger than the error from leaving out J3. The propulsion README already says the
deorbit times are only good to ±25–30%.

Where it would be weak:

- **Long campaigns.** J3 slowly shifts the eccentricity, which moves the perigee altitude by a few km over
  months. At 150 km, a few km is a big change in density.
- **Real launches or actual satellites.** It starts from an ideal circular orbit, not a measured one.
- **Equations to double-check.** These are hand-coded, including the J2 acceleration and Dormand–Prince
  coefficients, which a library gets right by default.

### What to do going forward

1. **Make satkit the default.** Follow the arc-by-arc pattern from `attitude_drag` (`src/main.rs:126`): one
   `propagate` call per burn or attitude arc, then reuse its final step size as the next call's first step
   (`initial_step_secs`). This gives clean on/off switches without having to detect them mid-step.
2. **Handling thrust in satkit:** set the thrust acceleration to F/m inside each burn arc, then update the
   mass between arcs with the rocket equation. The mass change within one arc is small but not zero: the
   100 mN monoprop at Isp 220 s burns about 2.8 g per minute, so a full ±45° burn window (~23 min) uses
   ~60 g, about 1.5% of a 4 kg satellite. Using the arc's starting mass would underestimate that burn's Δv
   by ~0.75%. Use the mass at the middle of the arc, or split long burns into a few sub-arcs, and the error
   becomes negligible. That is all that's lost by not integrating mass continuously as the hand-written
   version does. (An earlier version of this advice said "0.05 g per minute", which was an arithmetic error.)
3. **Keep the hand-written integrator for big sweeps.** It's good for screening many scenarios at once, like
   the 40+ runs in the propulsion sweep. Then re-run the few scenarios you care about in satkit.
4. **Validate before trusting it.** This hasn't been done yet. Run one propulsion scenario, such as the
   monoprop at a 150 km perigee, through satkit and compare the days held at target and the deorbit time. If
   they agree within ~10%, the existing propulsion results stand, and you'll know how much the J2-only model
   affects them.

The 10% threshold and the claim that J3 is a small error at this level are engineering judgement, not
measured results.

## Timing: FrontierSat to re-entry with each propagator

Setup: FrontierSat's TLE starting state (epoch 2026-12-02), 2.90 kg, end-on at 0.01 m², Cd 2.2, no thrust.
Both were release builds, each running single-threaded on the same 6-core machine at the same time.

| | Hand-written DP5(4) (propulsion) | satkit RKV98 (attitude_drag) |
|---|---|---|
| Lifetime to re-entry | **4831 days (13.2 yr)** | **4358 days (11.9 yr)** |
| Re-entry altitude, as each was written | 80 km | 100 km |
| Precompute of Earth-orientation terms | — | 10.3 s |
| Propagation | 100.6 s | 59.4 s |
| **Total wall time** | **1 min 41 s** | **1 min 10 s** |
| Compile (release, once) | 33 s | 32 s |

**Speed:** satkit is about 1.7× faster on propagation, or 1.4× including its precompute. The earlier guess
that the hand-written one would be faster was wrong for a long coast. Its step is capped at 60 s, while RKV98
is a 9th-order method that can take much longer steps between its many atmosphere calls per step. The
hand-written one is only faster when the thruster sweep runs dozens of scenarios in parallel.

**Accuracy:** the 470-day (11%) gap is much bigger than the 80 vs 100 km re-entry threshold can explain,
which accounts for well under a day. The likely causes are J2-only gravity versus the 4×4 field, and
differences in how each one evaluates altitude and position for NRLMSISE-00. That hasn't been pinned down yet.
satkit's 11.9 yr matches the lifetime already in the attitude_drag README. This is a third reason to prefer
satkit: the propulsion sim's coast-to-re-entry times may run about 10% long.

Each timing is from a single run, not averaged, and the two runs shared the CPU, so expect a few percent of
noise.

### How it was run

The runs used temporary copies of both projects. Only three things were changed:

- **Propulsion copy:** in `simulate`, the epoch and the circular starting state were replaced with
  FrontierSat's SGP4 → GCRF state at its TLE epoch. The code was copied from `initial_state()` in
  `attitude_drag`.
- **Attitude-drag copy:** the job list was cut to the "always end-on" case only.
- **Both copies:** a `std::time::Instant` timer was added around `simulate`, plus one around
  `settings()` in the attitude-drag copy, which is where satkit does its precompute.

Commands, wrapped in the shell's `time`:

```sh
./target/release/dipper_sim run --thruster none --mass 2.9 --area 0.01 --max-days 5400   # propulsion copy
./target/release/dipper_attitude_drag                                                   # attitude-drag copy
```
