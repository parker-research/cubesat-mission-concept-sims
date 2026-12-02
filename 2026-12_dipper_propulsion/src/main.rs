//! "Dipper" orbit propulsion sizing for a 3U CubeSat.
//!
//! Start in a circular orbit, use a thruster to drop perigee into the lower
//! thermosphere / ionosphere, then hold that perigee by burning prograde at
//! perigee to restore the apogee that drag eats. When the propellant runs out
//! (or the dip campaign ends) the satellite coasts until it re-enters.
//!
//! Model: point mass in an Earth-centred inertial frame, J2 gravity,
//! co-rotating atmosphere with NRLMSISE-00 density (satkit, with the real /
//! forecast space-weather record for the chosen epoch), constant Cd*A drag,
//! finite tangential thrust with rocket-equation mass loss, Dormand-Prince
//! 5(4) adaptive integration. Altitudes are above an ellipsoidal Earth.

use clap::{Args, Parser, Subcommand};
use satkit::{Duration, Instant};
use std::{fs, io::Write, path::PathBuf};

mod plots;

const MU: f64 = 3.986004418e14;
const RE: f64 = 6378137.0;
const FLAT: f64 = 1.0 / 298.257223563;
const J2: f64 = 1.08262668e-3;
const WE: f64 = 7.292115e-5;
const G0: f64 = 9.80665;
const H_END: f64 = 80e3; // treat as re-entered below this

#[derive(Parser)]
#[command(about = "Dipper-orbit propulsion sizing sims for a 3U CubeSat")]
struct Cli {
    #[command(subcommand)]
    cmd: Cmd,
    /// Output directory for CSVs
    #[arg(long, global = true, default_value = "out")]
    out: PathBuf,
}

#[derive(Subcommand)]
enum Cmd {
    /// One mission: lower perigee, hold it, run out of propellant, re-enter
    Run(Cfg),
    /// Sweep target perigee altitude x thruster class (runs in parallel)
    Sweep {
        #[command(flatten)]
        cfg: Cfg,
        /// Target perigee altitudes [km]
        #[arg(long, value_delimiter = ',', default_value = "100,110,120,130,140,150,160,180,200,250")]
        hps: Vec<f64>,
        /// Thruster presets (see --help of `run`)
        #[arg(long, value_delimiter = ',', default_value = "coldgas,monoprop,electrospray,resistojet")]
        thrusters: Vec<String>,
    },
}

#[derive(Args, Clone)]
struct Cfg {
    /// Initial circular altitude [km] (also the apogee we keep restoring)
    #[arg(long, default_value_t = 450.0)]
    h0: f64,
    /// Inclination [deg] (default: sun-synchronous at --h0)
    #[arg(long)]
    incl: Option<f64>,
    /// Local solar time of the ascending node at the start date [h]; 12 = noon-midnight orbit
    #[arg(long, default_value_t = 12.0)]
    ltan: f64,
    /// Start date (YYYY-MM-DD); sets solar activity via satkit's space-weather table
    #[arg(long, default_value = "2027-06-01")]
    epoch: String,
    /// Wet mass [kg] (CDS 3U limit is 4 kg)
    #[arg(long, default_value_t = 4.0)]
    mass: f64,
    /// Ram-facing area [m^2] (0.01 = flying end-on, 0.034 = broadside)
    #[arg(long, default_value_t = 0.01)]
    area: f64,
    #[arg(long, default_value_t = 2.2)]
    cd: f64,
    /// none | coldgas | monoprop | electrospray | resistojet (thrust/isp/prop override it)
    #[arg(long, default_value = "monoprop")]
    thruster: String,
    /// Thrust [N]
    #[arg(long)]
    thrust: Option<f64>,
    /// Specific impulse [s]
    #[arg(long)]
    isp: Option<f64>,
    /// Propellant mass [kg] (included in --mass)
    #[arg(long)]
    prop: Option<f64>,
    /// Target perigee altitude [km]
    #[arg(long, default_value_t = 150.0)]
    hp: f64,
    /// Re-target perigee when it is more than this far from target [km]
    #[arg(long, default_value_t = 5.0)]
    hp_band: f64,
    /// Restore apogee to h0 when it drops this far below it [km]
    #[arg(long, default_value_t = 10.0)]
    ha_band: f64,
    /// Half-width of the burn window around each apsis [deg true anomaly]; the perigee window widens to 90 when needed
    #[arg(long, default_value_t = 45.0)]
    arc: f64,
    /// Stop station-keeping after this many days of dipping (default: until propellant is gone)
    #[arg(long)]
    dip_days: Option<f64>,
    /// Give up after this many days
    #[arg(long, default_value_t = 1825.0)]
    max_days: f64,
}

/// shortcut: generic class numbers for a 3U-compatible module, not a vendor datasheet; pass --thrust/--isp/--prop for a real unit.
fn preset(name: &str) -> (f64, f64, f64) {
    match name {
        "none" => (0.0, 1.0, 0.0),
        "coldgas" => (0.010, 65.0, 0.20),     // butane / R-236fa, ~0.5-1U
        "monoprop" => (0.10, 220.0, 0.30),    // green monoprop (AF-M315E / LMP-103S), ~1U
        "electrospray" => (0.0005, 1500.0, 0.08), // ionic liquid / small ion engine, ~0.5U, ~15-30 W
        "resistojet" => (0.005, 120.0, 0.40),   // electrically superheated water steam, ~0.5U tank, ~20-30 W
        _ => panic!("unknown thruster preset {name}"),
    }
}

struct Ctx {
    epoch: Instant,
    gmst0: f64,
    cda: f64,
    thrust: f64,
    isp: f64,
}

type State = [f64; 7]; // r[3], v[3], mass

/// Geodetic-ish altitude [m] and NRLMSISE-00 density [kg/m^3].
fn atmos(c: &Ctx, t: f64, y: &State) -> (f64, f64) {
    let rn = (y[0] * y[0] + y[1] * y[1] + y[2] * y[2]).sqrt();
    let s = y[2] / rn;
    let h = rn - RE * (1.0 - FLAT * s * s);
    if h > 1500e3 {
        return (h, 0.0);
    }
    let lon = (y[1].atan2(y[0]) - c.gmst0 - WE * t).to_degrees().rem_euclid(360.0);
    let lon = if lon >= 180.0 { lon - 360.0 } else { lon };
    let tm = c.epoch + Duration::from_seconds(t);
    let rho = satkit::nrlmsise::nrlmsise(h.max(0.0) / 1e3, Some(s.asin().to_degrees()), Some(lon), Some(&tm), true).0;
    (h, rho)
}

fn vrel(y: &State) -> [f64; 3] {
    [y[3] + WE * y[1], y[4] - WE * y[0], y[5]]
}

/// State derivative; `dir` is +1 prograde burn, -1 retrograde, 0 coast.
fn deriv(c: &Ctx, t: f64, y: &State, dir: f64) -> State {
    let (x, yy, z) = (y[0], y[1], y[2]);
    let r2 = x * x + yy * yy + z * z;
    let r = r2.sqrt();
    let g = -MU / (r2 * r);
    let k = -1.5 * J2 * MU * RE * RE / (r2 * r2 * r);
    let z5 = 5.0 * z * z / r2;
    let (_, rho) = atmos(c, t, y);
    let vr = vrel(y);
    let vrn = (vr[0] * vr[0] + vr[1] * vr[1] + vr[2] * vr[2]).sqrt();
    let m = y[6];
    let kd = -0.5 * rho * c.cda / m * vrn;
    let vn = (y[3] * y[3] + y[4] * y[4] + y[5] * y[5]).sqrt();
    let kt = dir * c.thrust / m / vn;
    [
        y[3],
        y[4],
        y[5],
        g * x + k * x * (1.0 - z5) + kd * vr[0] + kt * y[3],
        g * yy + k * yy * (1.0 - z5) + kd * vr[1] + kt * y[4],
        g * z + k * z * (3.0 - z5) + kd * vr[2] + kt * y[5],
        -dir.abs() * c.thrust / (c.isp * G0),
    ]
}

/// One Dormand-Prince 5(4) step: (new state, scaled error; accept if <= 1).
fn dp45(c: &Ctx, t: f64, y: &State, h: f64, dir: f64) -> (State, f64) {
    const A: [[f64; 6]; 6] = [
        [1.0 / 5.0, 0.0, 0.0, 0.0, 0.0, 0.0],
        [3.0 / 40.0, 9.0 / 40.0, 0.0, 0.0, 0.0, 0.0],
        [44.0 / 45.0, -56.0 / 15.0, 32.0 / 9.0, 0.0, 0.0, 0.0],
        [19372.0 / 6561.0, -25360.0 / 2187.0, 64448.0 / 6561.0, -212.0 / 729.0, 0.0, 0.0],
        [9017.0 / 3168.0, -355.0 / 33.0, 46732.0 / 5247.0, 49.0 / 176.0, -5103.0 / 18656.0, 0.0],
        [35.0 / 384.0, 0.0, 500.0 / 1113.0, 125.0 / 192.0, -2187.0 / 6784.0, 11.0 / 84.0],
    ];
    const C: [f64; 6] = [0.2, 0.3, 0.8, 8.0 / 9.0, 1.0, 1.0];
    const E: [f64; 7] = [
        71.0 / 57600.0, 0.0, -71.0 / 16695.0, 71.0 / 1920.0, -17253.0 / 339200.0, 22.0 / 525.0, -1.0 / 40.0,
    ];
    let mut k = [[0.0; 7]; 7];
    k[0] = deriv(c, t, y, dir);
    let mut yn = *y;
    for s in 0..6 {
        for i in 0..7 {
            yn[i] = y[i] + h * (0..=s).map(|j| A[s][j] * k[j][i]).sum::<f64>();
        }
        k[s + 1] = deriv(c, t + C[s] * h, &yn, dir);
    }
    // yn is now the 5th-order solution (FSAL row); k[6] is its derivative
    let e = |i: usize| h * (0..7).map(|j| E[j] * k[j][i]).sum::<f64>();
    let err = (0..3).map(|i| e(i).abs() / 0.01).chain((3..6).map(|i| e(i).abs() / 1e-5)).fold(0.0, f64::max);
    (yn, err)
}

/// Sun-synchronous inclination [rad] for a circular orbit of radius a: J2 nodal drift = the Sun's 360 deg/year.
fn sso_incl(a: f64) -> f64 {
    let sun_rate = 2.0 * std::f64::consts::PI / (365.2422 * 86400.0);
    let n = (MU / a.powi(3)).sqrt();
    (-sun_rate / (1.5 * J2 * (RE / a).powi(2) * n)).acos()
}

/// Right ascension of the ascending node [rad] that puts it at local solar time `ltan` hours at `epoch`.
fn raan_for_ltan(epoch: &Instant, ltan: f64) -> f64 {
    let s = satkit::lpephem::sun::pos_gcrf(epoch);
    s[1].atan2(s[0]) + ((ltan - 12.0) * 15.0).to_radians()
}

/// Speed at radius r on an orbit with apsis radii r1, r2 (vis-viva).
fn vis(r: f64, r1: f64, r2: f64) -> f64 {
    (MU * (2.0 / r - 2.0 / (r1 + r2))).sqrt()
}

#[derive(Clone, Copy, PartialEq)]
enum Win {
    None,
    Peri,
    Apo,
}

#[derive(Default, Clone)]
struct Summary {
    thruster: String,
    hp_target: f64,
    thrust: f64,
    isp: f64,
    prop: f64,
    dv_capacity: f64,
    dv_lower: f64,
    days_to_dip: f64,
    dip_days: f64,
    hp_mean: f64,
    hp_min: f64,
    dv_per_day: f64,
    prop_g_per_day: f64,
    drag_dv_per_day: f64,
    peak_heat_kw: f64,
    reached: bool,
    sustained: bool,
    deorbit_days_after_stop: f64,
    total_days: f64,
    end: String,
    /// per perigee pass: (t_days, hp_km, ha_km, phase)
    track: Vec<(f64, f64, f64, &'static str)>,
}

fn simulate(cfg: &Cfg, log: Option<PathBuf>) -> Summary {
    let (pf, pi, pp) = preset(&cfg.thruster);
    let (thrust, isp, prop) = (cfg.thrust.unwrap_or(pf), cfg.isp.unwrap_or(pi), cfg.prop.unwrap_or(pp));
    assert!(prop < cfg.mass, "propellant must be less than wet mass");
    let epoch = Instant::from_string(&format!("{}T00:00:00Z", cfg.epoch)).expect("bad --epoch");
    let c = Ctx { epoch, gmst0: satkit::frametransform::gmst(&epoch), cda: cfg.cd * cfg.area, thrust, isp };
    let m_dry = cfg.mass - prop;
    let (hp_t, ha_t) = (cfg.hp * 1e3, cfg.h0 * 1e3);
    let (hp_band, ha_band, arc) = (cfg.hp_band * 1e3, cfg.ha_band * 1e3, cfg.arc.to_radians());

    let r0 = RE + ha_t;
    let v0 = (MU / r0).sqrt();
    let i = cfg.incl.map_or_else(|| sso_incl(r0), f64::to_radians);
    let raan = raan_for_ltan(&epoch, cfg.ltan);
    // start at the ascending node
    let (so, co) = raan.sin_cos();
    let mut y: State = [r0 * co, r0 * so, 0.0, -v0 * so * i.cos(), v0 * co * i.cos(), v0 * i.sin(), cfg.mass];
    let (mut t, mut dt) = (0.0f64, 10.0f64);

    let mut out = log.map(|p| {
        let mut f = fs::File::create(p).unwrap();
        writeln!(f, "t_days,hp_km,ha_km,mass_kg,dv_thrust_ms,drag_dv_orbit_ms,peak_heat_kw_m2,phase").unwrap();
        f
    });

    let (mut hp_meas, mut ha_meas) = (ha_t, ha_t);
    let (mut run_min, mut run_max) = (f64::MAX, f64::MIN);
    let mut prev_rv = 0.0;
    let (mut win, mut plan, mut done) = (Win::None, 0.0f64, 0.0f64);
    // apogee-maintenance window: starts at --arc, widens (to 90 deg) when a burn can't finish inside it
    let (mut peri_arc, mut next_peri_arc, mut last_peri_plan) = (arc, arc, 0.0f64);
    let (mut t_dip, mut t_stop): (Option<f64>, Option<f64>) = (None, None);
    let (mut dv_at_dip, mut dv_at_stop, mut drag_at_dip, mut drag_at_stop) = (0.0, 0.0, 0.0, 0.0);
    let mut ha_at_stop = 0.0;
    let (mut drag_dv, mut drag_orbit, mut heat_orbit, mut heat_dip) = (0.0, 0.0f64, 0.0f64, 0.0f64);
    let (mut hp_sum, mut hp_n, mut hp_min) = (0.0, 0usize, f64::MAX);
    let mut track = Vec::new();
    let dv_used = |m: f64| isp * G0 * (cfg.mass / m).ln();
    let s = |v: &str| v.to_string();
    let end;

    loop {
        let (h, rho) = atmos(&c, t, &y);
        if h < H_END {
            end = if t_stop.is_some() { s("reentry") } else { s("reentry_while_burning") };
            break;
        }
        if t > cfg.max_days * 86400.0 {
            end = s("max_days");
            break;
        }
        let vr = vrel(&y);
        let vrn2 = vr[0] * vr[0] + vr[1] * vr[1] + vr[2] * vr[2];
        let a_drag = 0.5 * rho * c.cda / y[6] * vrn2;
        let heat = 0.5 * rho * vrn2 * vrn2.sqrt(); // free-molecular stagnation energy flux, W/m^2
        heat_orbit = heat_orbit.max(heat);
        run_min = run_min.min(h);
        run_max = run_max.max(h);

        // apsis detection -> measured perigee/apogee altitudes
        let r = [y[0], y[1], y[2]];
        let v = [y[3], y[4], y[5]];
        let rv = r[0] * v[0] + r[1] * v[1] + r[2] * v[2];
        if prev_rv > 0.0 && rv <= 0.0 {
            ha_meas = run_max;
            run_max = f64::MIN;
        }
        if prev_rv < 0.0 && rv >= 0.0 {
            hp_meas = run_min;
            run_min = f64::MAX;
            if t_dip.is_none() && t_stop.is_none() && hp_meas <= hp_t + hp_band {
                t_dip = Some(t);
                dv_at_dip = dv_used(y[6]);
                drag_at_dip = drag_dv;
            }
            let phase = match (t_dip, t_stop) {
                (_, Some(_)) => "coast",
                (Some(_), None) => "dip",
                _ => "lower",
            };
            if phase == "dip" {
                hp_sum += hp_meas;
                hp_n += 1;
                hp_min = hp_min.min(hp_meas);
                heat_dip = heat_dip.max(heat_orbit); // completed orbits only, so a final plunge doesn't count
            }
            track.push((t / 86400.0, hp_meas / 1e3, ha_meas / 1e3, phase));
            if let Some(f) = out.as_mut() {
                let row = [t / 86400.0, hp_meas / 1e3, ha_meas / 1e3, y[6], dv_used(y[6]), drag_orbit, heat_orbit / 1e3];
                let row: Vec<String> = row.iter().map(|x| format!("{x:.6}")).collect();
                writeln!(f, "{},{phase}", row.join(",")).unwrap();
            }
            drag_orbit = 0.0;
            heat_orbit = 0.0;
        }
        prev_rv = rv;

        // stop station-keeping when out of propellant or the campaign is over
        if t_stop.is_none()
            && (y[6] <= m_dry + 1e-9 || thrust == 0.0 || matches!((t_dip, cfg.dip_days), (Some(td), Some(dd)) if t - td >= dd * 86400.0))
        {
            t_stop = Some(t);
            dv_at_stop = dv_used(y[6]);
            ha_at_stop = ha_meas;
            drag_at_stop = drag_dv;
        }

        // where are we on the orbit? (osculating true anomaly)
        let rn = (r[0] * r[0] + r[1] * r[1] + r[2] * r[2]).sqrt();
        let hv = [r[1] * v[2] - r[2] * v[1], r[2] * v[0] - r[0] * v[2], r[0] * v[1] - r[1] * v[0]];
        let ev: Vec<f64> = (0..3)
            .map(|k| [v[1] * hv[2] - v[2] * hv[1], v[2] * hv[0] - v[0] * hv[2], v[0] * hv[1] - v[1] * hv[0]][k] / MU - r[k] / rn)
            .collect();
        let e = (ev[0] * ev[0] + ev[1] * ev[1] + ev[2] * ev[2]).sqrt();
        let cosnu = ((ev[0] * r[0] + ev[1] * r[1] + ev[2] * r[2]) / (e * rn)).clamp(-1.0, 1.0);
        let nu = if e > 2e-3 {
            cosnu.acos() // 0..pi, symmetric about the apsides, which is all we need
        } else {
            // near-circular (J2 noise level): perigee is ill-defined, so place the windows by argument of
            // latitude; burning retrograde around u = 180 deg makes that point the apogee.
            let n = [-hv[1], hv[0]];
            let nn = (n[0] * n[0] + n[1] * n[1]).sqrt();
            let n = if nn > 1e-9 { [n[0] / nn, n[1] / nn] } else { [1.0, 0.0] };
            ((n[0] * r[0] + n[1] * r[1]) / rn).clamp(-1.0, 1.0).acos()
        };
        let new_win = if nu > std::f64::consts::PI - arc {
            Win::Apo
        } else if nu < peri_arc {
            Win::Peri
        } else {
            Win::None
        };
        if new_win != win {
            if win == Win::Peri && plan > 0.0 {
                // widen only when losing ground to drag (unfinished burn and the top-up isn't shrinking);
                // past 90 deg a prograde burn raises perigee more than apogee
                next_peri_arc = if done < plan && plan >= last_peri_plan {
                    (peri_arc + 10f64.to_radians()).min(std::f64::consts::FRAC_PI_2)
                } else if done >= plan {
                    (peri_arc - 2f64.to_radians()).max(arc)
                } else {
                    peri_arc
                };
                last_peri_plan = plan;
            }
            win = new_win;
            if win == Win::Apo {
                peri_arc = next_peri_arc; // applied from the next perigee pass, so the window can't grow mid-pass
            }
            done = 0.0;
            plan = 0.0;
            let (rp, ra) = (RE + hp_meas, RE + ha_meas);
            if t_stop.is_none() {
                match win {
                    Win::Peri if ha_meas < ha_t - ha_band => plan = vis(rp, rp, RE + ha_t) - vis(rp, rp, ra),
                    Win::Apo if (hp_meas - hp_t).abs() > hp_band => plan = vis(ra, RE + hp_t, ra) - vis(ra, rp, ra),
                    _ => {}
                }
            }
        }
        let acc = thrust / y[6];
        let burning = t_stop.is_none() && plan != 0.0 && done < plan.abs();
        let dir = if burning { plan.signum() } else { 0.0 };
        let mut cap = if burning { 5.0f64.min((plan.abs() - done) / acc).min((y[6] - m_dry) * isp * G0 / thrust) } else { 60.0 };
        cap = cap.max(1e-3);

        dt = dt.min(cap);
        loop {
            let (yn, err) = dp45(&c, t, &y, dt, dir);
            if err <= 1.0 {
                t += dt;
                y = yn;
                drag_dv += a_drag * dt;
                drag_orbit += a_drag * dt;
                if burning {
                    done += acc * dt;
                }
                dt *= (0.9 * err.max(1e-10).powf(-0.2)).clamp(0.2, 5.0);
                break;
            }
            dt *= (0.9 * err.powf(-0.25)).clamp(0.1, 0.9);
        }
    }

    if t_stop.is_none() {
        dv_at_stop = dv_used(y[6]);
        drag_at_stop = drag_dv;
    }
    let t_stop_v = t_stop.unwrap_or(t);
    let dip_days = t_dip.map_or(0.0, |td| (t_stop_v - td).max(0.0) / 86400.0);
    let per_day = |x: f64| if dip_days > 0.0 { x / dip_days } else { 0.0 };
    let dv_cap = isp * G0 * (cfg.mass / m_dry).ln();
    Summary {
        thruster: cfg.thruster.clone(),
        hp_target: cfg.hp,
        thrust,
        isp,
        prop,
        dv_capacity: dv_cap,
        dv_lower: if t_dip.is_some() { dv_at_dip } else { f64::NAN },
        days_to_dip: t_dip.map_or(f64::NAN, |td| td / 86400.0),
        dip_days,
        hp_mean: if hp_n > 0 { hp_sum / hp_n as f64 / 1e3 } else { f64::NAN },
        hp_min: if hp_n > 0 { hp_min / 1e3 } else { f64::NAN },
        dv_per_day: per_day(dv_at_stop - dv_at_dip),
        prop_g_per_day: per_day(cfg.mass * (1.0 - (-(dv_at_stop - dv_at_dip) / (isp * G0)).exp()) * 1e3),
        drag_dv_per_day: per_day(drag_at_stop - drag_at_dip),
        peak_heat_kw: heat_dip / 1e3,
        reached: t_dip.is_some(),
        // held = still dipping when the burns stopped, with the apogee kept near h0 (not sagging under drag)
        sustained: t_stop.is_some() && t_dip.is_some() && ha_at_stop >= ha_t - 2.0 * ha_band,
        deorbit_days_after_stop: if end == "reentry" { (t - t_stop_v) / 86400.0 } else { f64::NAN },
        total_days: t / 86400.0,
        end,
        track,
    }
}

const HEADER: &str = "thruster,hp_target_km,thrust_N,isp_s,prop_kg,dv_capacity_ms,dv_lower_ms,days_to_dip,dip_days,hp_mean_km,hp_min_km,dv_per_day_ms,prop_g_per_day,drag_dv_per_day_ms,peak_heat_kw_m2,reached,sustained,deorbit_days_after_stop,total_days,end";

fn row(s: &Summary) -> String {
    format!(
        "{},{},{},{},{},{:.1},{:.1},{:.2},{:.2},{:.1},{:.1},{:.3},{:.3},{:.3},{:.2},{},{},{:.2},{:.2},{}",
        s.thruster, s.hp_target, s.thrust, s.isp, s.prop, s.dv_capacity, s.dv_lower, s.days_to_dip, s.dip_days, s.hp_mean,
        s.hp_min, s.dv_per_day, s.prop_g_per_day, s.drag_dv_per_day, s.peak_heat_kw, s.reached, s.sustained,
        s.deorbit_days_after_stop, s.total_days, s.end
    )
}

fn print_table(rows: &[Summary]) {
    println!(
        "{:>12} {:>5} {:>8} {:>8} {:>8} {:>8} {:>9} {:>9} {:>9} {:>9} {:>9}  end",
        "thruster", "hp", "dv_cap", "dv_low", "to_dip", "dip_d", "hp_mean", "dv/day", "g/day", "kW/m2", "deorb_d"
    );
    for s in rows {
        println!(
            "{:>12} {:>5} {:>8.1} {:>8.1} {:>8.2} {:>8.2} {:>9.1} {:>9.3} {:>9.3} {:>9.2} {:>9.2}  {}",
            s.thruster, s.hp_target, s.dv_capacity, s.dv_lower, s.days_to_dip, s.dip_days, s.hp_mean, s.dv_per_day,
            s.prop_g_per_day, s.peak_heat_kw, s.deorbit_days_after_stop, s.end
        );
    }    println!(
        "\nhp = target perigee altitude [km] | dv_cap = total velocity change (delta-v) the propellant can give [m/s]\n\
         dv_low = delta-v spent lowering perigee to the target [m/s] | to_dip = days to reach the target perigee\n\
         dip_d = days holding the target perigee, from reaching it until propellant is gone\n\
         hp_mean = mean measured perigee altitude while holding [km] | dv/day = station-keeping delta-v [m/s per day]\n\
         g/day = propellant used [grams per day] | kW/m2 = peak free-molecular-flow heat flux at perigee\n\
         deorb_d = days from the last burn to re-entry | end: reentry = re-entered after the last burn,\n\
         reentry_while_burning = could not hold perigee, max_days = still in orbit at the time limit"
    );
}

fn main() {
    let cli = Cli::parse();
    satkit::earth_orientation_params::disable_eop_time_warning(); // UT1 error ~10-20 m, irrelevant here
    fs::create_dir_all(&cli.out).unwrap();
    match cli.cmd {
        Cmd::Run(cfg) => {
            let p = cli.out.join(format!("run_{}_hp{}.csv", cfg.thruster, cfg.hp));
            let s = simulate(&cfg, Some(p.clone()));
            print_table(std::slice::from_ref(&s));
            let png = p.with_extension("png");
            plots::timelines(&[&s], &png).expect("plot failed");
            println!("wrote {} and {}", p.display(), png.display());
        }
        Cmd::Sweep { cfg, hps, thrusters } => {
            let runs_dir = cli.out.join("sweep_runs");
            fs::create_dir_all(&runs_dir).unwrap();
            let mut jobs: Vec<Cfg> = vec![Cfg { thruster: "none".into(), ..cfg.clone() }];
            for th in &thrusters {
                for &hp in &hps {
                    jobs.push(Cfg { thruster: th.clone(), hp, ..cfg.clone() });
                }
            }
            let rows: Vec<Summary> = std::thread::scope(|sc| {
                let hs: Vec<_> = jobs
                    .iter()
                    .map(|j| {
                        let p = runs_dir.join(format!("{}_hp{}.csv", j.thruster, j.hp));
                        sc.spawn(move || simulate(j, Some(p)))
                    })
                    .collect();
                hs.into_iter().map(|h| h.join().unwrap()).collect()
            });
            let mut f = fs::File::create(cli.out.join("sweep.csv")).unwrap();
            writeln!(f, "{HEADER}").unwrap();
            rows.iter().for_each(|s| writeln!(f, "{}", row(s)).unwrap());
            print_table(&rows);
            plots::sweep(&rows, &cli.out.join("sweep.png")).expect("plot failed");
            // a few illustrative timelines: the deepest and shallowest held perigee per thruster
            let mut tl: Vec<&Summary> = Vec::new();
            for th in &thrusters {
                let held: Vec<&Summary> = rows.iter().filter(|s| &s.thruster == th && s.sustained).collect();
                tl.extend(held.first().into_iter().chain(held.last()).copied());
            }
            tl.dedup_by(|a, b| std::ptr::eq(*a, *b));
            if !tl.is_empty() {
                plots::timelines(&tl, &cli.out.join("timelines.png")).expect("plot failed");
            }
            println!("wrote {}/{{sweep.csv,sweep.png,timelines.png}}", cli.out.display());
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Drag-free, thrust-free check: the integrator conserves energy over a day.
    #[test]
    fn two_body_energy() {
        let c = Ctx { epoch: Instant::from_date(2027, 6, 1).unwrap(), gmst0: 0.0, cda: 0.0, thrust: 0.0, isp: 1.0 };
        let r0 = RE + 400e3;
        let mut y: State = [r0, 0.0, 0.0, 0.0, (MU / r0).sqrt() * 0.8, (MU / r0).sqrt() * 0.6, 4.0];
        let en = |y: &State| {
            let r = (y[0] * y[0] + y[1] * y[1] + y[2] * y[2]).sqrt();
            let s2 = (y[2] / r).powi(2);
            0.5 * (y[3] * y[3] + y[4] * y[4] + y[5] * y[5]) - MU / r * (1.0 - J2 * (RE / r).powi(2) * (3.0 * s2 - 1.0) / 2.0)
        };
        let e0 = en(&y);
        let (mut t, mut dt) = (0.0f64, 10.0f64);
        while t < 86400.0 {
            let (yn, err) = dp45(&c, t, &y, dt.min(60.0), 0.0);
            if err <= 1.0 {
                t += dt.min(60.0);
                y = yn;
                dt *= 1.5;
            } else {
                dt *= 0.5;
            }
        }
        // 1e-7 of orbital energy ~ 0.7 m/day of semi-major axis, far below drag decay
        assert!(((en(&y) - e0) / e0).abs() < 1e-7, "{}", (en(&y) - e0) / e0);
    }

    /// SSO at 450 km is ~97.2 deg, and a noon LTAN puts the start point on the sunward side of Earth.
    #[test]
    fn noon_midnight_sso() {
        let i = sso_incl(RE + 450e3).to_degrees();
        assert!((i - 97.2).abs() < 0.1, "{i}");
        let ep = Instant::from_date(2027, 6, 1).unwrap();
        let s = satkit::lpephem::sun::pos_gcrf(&ep);
        let raan = raan_for_ltan(&ep, 12.0);
        let cos = (raan.cos() * s[0] + raan.sin() * s[1]) / s.norm();
        assert!(cos > 0.9, "{cos}"); // = cos(solar declination, ~22 deg in June)
    }

    /// 0.5 mN can't restore the apogee at 150 km inside a 45 deg window; the window must widen so it holds.
    #[test]
    fn electrospray_holds_150km_with_adaptive_window() {
        let Cmd::Run(cfg) = Cli::parse_from(["x", "run", "--thruster", "electrospray", "--hp", "150", "--dip-days", "10"]).cmd else {
            unreachable!()
        };
        let s = simulate(&cfg, None);
        assert!(s.reached && s.sustained, "{}", s.end);
    }

    /// Hohmann-style perigee drop 400 -> 150 km needs ~73 m/s.
    #[test]
    fn vis_viva_perigee_drop() {
        let ra = RE + 400e3;
        let dv = vis(ra, ra, ra) - vis(ra, RE + 150e3, ra);
        assert!((dv - 73.0).abs() < 2.0, "{dv}");
    }
}
