//! How far can a 3U CubeSat turn its orbit into a "dipper" (high apogee, low perigee) using only
//! attitude-controlled drag, no propulsion?
//!
//! Drag only removes energy, but *where* it removes it shapes the orbit: braking near apogee lowers
//! the perigee (eccentricity grows), braking near perigee lowers the apogee (circularises). So the
//! satellite flies broadside (largest face into the ram) for ±w of argument of latitude around the
//! apogee measured on the previous orbit, and end-on (smallest face into the ram) for the rest.
//! Attitude changes are instantaneous. Starts from FrontierSat's TLE (NORAD 69015).
//!
//! Propagation is satkit's high-precision propagator (EGM2008 4x4 gravity, so J2 apsidal rotation and
//! the J3 frozen-eccentricity pull are in; NRLMSISE-00 drag with satkit's space-weather record and
//! forecast; co-rotating atmosphere). It is run arc by arc, each arc at constant attitude, so the
//! integrator never sees a discontinuity.

use clap::Parser;
use plotters::prelude::*;
use satkit::mathtypes::{Vector3, Vector6};
use satkit::lpephem::sun;
use satkit::orbitprop::{PropSettings, SatPropertiesSimple, TideModel, propagate};
use satkit::{Duration, Instant, TLE};
use std::f64::consts::{PI, TAU};
use std::{fs, io::Write, path::Path, path::PathBuf};

/// shortcut: TLE pasted from CelesTrak on 2026-12-02 (epoch 2026-12-02 11:21 UTC); refresh it by hand for a newer start.
const TLE_LINES: [&str; 2] = [
    "1 69015U 26100AM  26336.47323822  .00005142  00000+0  21589-3 0  9990",
    "2 69015  97.3828 231.6110 0008037 157.1624 202.9972 15.23867628 32439",
];
const MU: f64 = 3.986004418e14;
const RE: f64 = 6378137.0;
const FLAT: f64 = 1.0 / 298.257223563;
const H_END: f64 = 100e3; // treat as re-entered below this

#[derive(Parser, Clone)]
#[command(about = "Dipper orbit from attitude-controlled drag alone, 3U CubeSat from FrontierSat's TLE")]
struct Cfg {
    /// Output directory
    #[arg(long, default_value = "out")]
    out: PathBuf,
    /// Mass [kg] (FrontierSat: 2.90 kg)
    #[arg(long, default_value_t = 2.90)]
    mass: f64,
    /// Ram area when streamlined, end-on [m^2] (FrontierSat: 10 x 10 cm)
    #[arg(long, default_value_t = 0.01)]
    area_low: f64,
    /// Ram area with the highest-drag face forward [m^2] (FrontierSat: 10 x 34 cm long face; more with deployed panels)
    #[arg(long, default_value_t = 0.034)]
    area_high: f64,
    #[arg(long, default_value_t = 2.2)]
    cd: f64,
    /// Half-widths of the broadside window around apogee to try [deg argument of latitude]
    #[arg(long, value_delimiter = ',', default_value = "20,45,90")]
    widths: Vec<f64>,
    /// Stop after this many days if still in orbit (5400 = end of the NASA MSAFE solar forecast satkit uses, late 2041)
    #[arg(long, default_value_t = 5400.0)]
    max_days: f64,
}

#[derive(Clone, Copy)]
enum Mode {
    Fixed(f64),  // constant ram area [m^2]
    Dipper(f64), // broadside within this half-width [rad] of the last apogee, end-on elsewhere
    /// end-on in eclipse; in sunlight a long face squarely at the sun, rolled about the sun line for least drag
    SunTracking,
}

/// One orbit's extremes. "Where" = geocentric latitude [deg] and local solar time [h] of that point.
#[derive(Clone, Copy, Default)]
struct Orbit {
    days: f64,
    hp: f64, // perigee altitude [km]
    ha: f64, // apogee altitude [km]
    depth: f64, // apoapsis - periapsis radius [km]
    lat_p: f64,
    lst_p: f64,
    lat_a: f64,
    lst_a: f64,
}

struct Run {
    name: String,
    track: Vec<Orbit>,
    end: &'static str,
    /// days from TLE epoch to re-entry or the time limit
    days: f64,
}

impl Run {
    /// Orbit with the largest apoapsis - periapsis radius (orbit shape; altitudes also carry Earth's 21 km flattening).
    fn deepest(&self) -> Orbit {
        self.track.iter().copied().max_by(|a, b| a.depth.total_cmp(&b.depth)).unwrap_or_default()
    }
}

/// Altitude above the WGS-84 ellipsoid (geocentric-latitude approximation, < 100 m error) [m].
fn alt(r: &Vector3) -> f64 {
    let s = r[2] / r.norm();
    r.norm() - RE * (1.0 - FLAT * s * s)
}

/// Argument of latitude [rad, 0..2pi): angle from the ascending node to r in the orbit plane.
fn arg_lat(r: &Vector3, v: &Vector3) -> f64 {
    let h = r.cross(v);
    let n = Vector3::from_array([-h[1], h[0], 0.0]); // z x h: towards the ascending node
    let (n, h) = (n / n.norm(), h / h.norm());
    h.cross(&n).dot(r).atan2(n.dot(r)).rem_euclid(TAU)
}

/// Wrap an angle into (-pi, pi].
fn wrap(x: f64) -> f64 {
    let y = x.rem_euclid(TAU);
    if y > PI { y - TAU } else { y }
}

/// (geocentric latitude [deg], local solar time [h]) of r, given the sun position in the same frame.
fn where_(r: &Vector3, sun: &Vector3) -> (f64, f64) {
    ((r[2] / r.norm()).asin().to_degrees(), (12.0 + wrap(r[1].atan2(r[0]) - sun[1].atan2(sun[0])).to_degrees() / 15.0).rem_euclid(24.0))
}

/// Ram cross-section of a box with a long face (area a_long) normal to the sun and its long axis rolled
/// into the velocity, so the end face (a_end) takes the rest: c = cos(angle between sun and velocity).
fn sun_tracking_area(a_long: f64, a_end: f64, c: f64) -> f64 {
    a_long * c.abs() + a_end * (1.0 - c * c).max(0.0).sqrt()
}

fn split(pv: &Vector6) -> (Vector3, Vector3) {
    (Vector3::from_array([pv[0], pv[1], pv[2]]), Vector3::from_array([pv[3], pv[4], pv[5]]))
}

/// FrontierSat's GCRF state at its TLE epoch (SGP4 -> TEME -> GCRF).
fn initial_state() -> (Instant, Vector6) {
    let mut tle = TLE::load_2line(TLE_LINES[0], TLE_LINES[1]).expect("bad TLE");
    let t0 = tle.epoch;
    let st = satkit::sgp4::sgp4(&mut tle, &[t0]).expect("sgp4 failed");
    let q = satkit::frametransform::qteme2gcrf(&t0);
    let r = q * Vector3::from_slice(st.pos.col_slice(0));
    let v = q * Vector3::from_slice(st.vel.col_slice(0));
    (t0, Vector6::from_array([r[0], r[1], r[2], v[0], v[1], v[2]]))
}

fn settings(t0: &Instant, days: f64) -> PropSettings {
    let mut s = PropSettings::default();
    // luni-solar, tides, relativity: far below drag at 500 km and at this question's resolution
    s.use_sun_gravity = false;
    s.use_moon_gravity = false;
    s.tide_model = TideModel::None;
    s.use_relativistic_correction = false;
    s.precompute_terms_with_step(t0, &(*t0 + Duration::from_days(days + 1.0)), 120.0).expect("precompute failed");
    s
}

fn simulate(cfg: &Cfg, mode: Mode, name: String, settings: &PropSettings) -> Run {
    let (t0, mut pv) = initial_state();
    let mut s = settings.clone();
    let mut t = t0;
    let (mut track, mut end) = (Vec::new(), "max_days");
    let mut u_apo: Option<f64> = None; // apogee location measured over the previous orbit
    let mut broadside = false; // attitude of the arc just flown
    // per-orbit accumulators
    let (r0, v0) = split(&pv);
    let (mut prev_u, mut swept) = (arg_lat(&r0, &v0), 0.0);
    let (mut hmin, mut hmax, mut rmin, mut rmax, mut u_rmax) = (f64::MAX, f64::MIN, f64::MAX, 0.0, 0.0);
    let (mut at_p, mut at_a) = ((0.0, 0.0), (0.0, 0.0)); // where_() of the lowest / highest point

    'outer: while (t - t0).as_days() < cfg.max_days {
        let (r, v) = split(&pv);
        let a = 1.0 / (2.0 / r.norm() - v.norm_squared() / MU);
        let n = (MU / a.powi(3)).sqrt();
        let u = arg_lat(&r, &v);
        let sun_p = sun::pos_gcrf(&t); // moves < 0.1 deg per arc
        let (area, du) = match (mode, u_apo) {
            (Mode::SunTracking, _) => {
                // 10 deg arcs; attitude set from the arc midpoint, found by rotating r, v there (circular orbit)
                let phi = 5f64.to_radians();
                let (rh, vh) = (r / r.norm(), v / v.norm());
                let (rm, vm) = (r * phi.cos() + vh * (r.norm() * phi.sin()), vh * phi.cos() - rh * phi.sin());
                let lit = sun::shadowfunc(&sun_p, &rm) > 0.5;
                let area = if lit { sun_tracking_area(cfg.area_high, cfg.area_low, vm.dot(&sun_p) / sun_p.norm()) } else { cfg.area_low };
                (area, 2.0 * phi)
            }
            (Mode::Fixed(ar), _) => (ar, PI),
            (Mode::Dipper(_), None) => (cfg.area_low, TAU), // first orbit: just measure where the apogee is
            (Mode::Dipper(w), Some(ua)) => {
                let d = wrap(u - ua);
                broadside = !broadside;
                // the window may have moved under us (new u_apo); then start the next one fresh
                if broadside && d.abs() < w { (cfg.area_high, w - d) } else {
                    broadside = false;
                    (cfg.area_low, (-w - d).rem_euclid(TAU))
                }
            }
        };
        // shortcut: arc length from mean motion, so arc ends land a few deg off at e ~ 0.05; fine for a window >= 20 deg.
        let dt = du.clamp(0.02, TAU) / n;
        let props = SatPropertiesSimple::new(cfg.cd * area / cfg.mass, 0.0);
        let t1 = t + Duration::from_seconds(dt);
        let res = propagate(&pv, &t, &t1, &s, Some(&props)).expect("propagation failed");
        s.initial_step_secs = Some(res.next_step_secs.abs().max(1.0));

        let ns = (dt / 30.0).ceil() as usize;
        for k in 1..=ns {
            let pk = if k == ns { res.state_end } else { res.interp(&(t + Duration::from_seconds(dt * k as f64 / ns as f64))).unwrap() };
            let (rk, vk) = split(&pk);
            let (h, uk) = (alt(&rk), arg_lat(&rk, &vk));
            if h < H_END {
                end = "reentry";
                t = t + Duration::from_seconds(dt * k as f64 / ns as f64);
                break 'outer;
            }
            if h < hmin {
                (hmin, at_p) = (h, where_(&rk, &sun_p));
            }
            if h > hmax {
                (hmax, at_a) = (h, where_(&rk, &sun_p));
            }
            rmin = rmin.min(rk.norm());
            if rk.norm() > rmax {
                (rmax, u_rmax) = (rk.norm(), uk);
            }
            swept += wrap(uk - prev_u);
            prev_u = uk;
            if swept >= TAU {
                let days = (t - t0).as_days() + dt * k as f64 / ns as f64 / 86400.0;
                let (hp, ha, depth) = (hmin / 1e3, hmax / 1e3, (rmax - rmin) / 1e3);
                track.push(Orbit { days, hp, ha, depth, lat_p: at_p.0, lst_p: at_p.1, lat_a: at_a.0, lst_a: at_a.1 });
                u_apo = Some(u_rmax);
                swept -= TAU;
                (hmin, hmax, rmin, rmax) = (f64::MAX, f64::MIN, f64::MAX, 0.0);
            }
        }
        pv = res.state_end;
        t = t1;
    }
    eprintln!("{name}: {end} after {:.1} days", (t - t0).as_days());
    Run { name, track, end, days: (t - t0).as_days() }
}

fn plot(runs: &[Run], path: &Path) -> Result<(), Box<dyn std::error::Error>> {
    const C: [RGBColor; 2] = [RGBColor(31, 119, 180), RGBColor(214, 39, 40)];
    let root = BitMapBackend::new(path, (1800, 260 * runs.len() as u32)).into_drawing_area();
    root.fill(&WHITE)?;
    let tmax = runs.iter().filter_map(|r| r.track.last()).fold(1.0f64, |a, r| a.max(r.days));
    let ymax = runs.iter().flat_map(|r| &r.track).fold(0.0f64, |a, r| a.max(r.ha)) + 20.0;
    for (row, run) in root.split_evenly((runs.len(), 1)).iter().zip(runs) {
        let (area, zoom) = row.split_horizontally(1150);
        let o = run.deepest();
        let cap = format!(
            "{}: deepest ra-rp {:.0} km (perigee {:.0} km at {:.0}° lat / apogee {:.0} km at {:.0}° lat, day {:.0}); {}",
            run.name, o.depth, o.hp, o.lat_p, o.ha, o.lat_a, o.days, run.end
        );
        let mut ch = ChartBuilder::on(&area)
            .caption(cap, ("sans-serif", 18))
            .margin(10)
            .x_label_area_size(35)
            .y_label_area_size(60)
            .build_cartesian_2d(0.0..tmax, H_END / 1e3..ymax)?;
        ch.configure_mesh().x_desc("days since TLE epoch").y_desc("altitude [km]").draw()?;
        for (name, c, apo) in [("apogee", C[0], true), ("perigee", C[1], false)] {
            ch.draw_series(LineSeries::new(run.track.iter().map(|r| (r.days, if apo { r.ha } else { r.hp })), c.stroke_width(2)))?
                .label(name)
                .legend(move |(x, y)| PathElement::new(vec![(x, y), (x + 20, y)], c.stroke_width(2)));
        }
        ch.configure_series_labels().position(SeriesLabelPosition::LowerLeft).background_style(WHITE.mix(0.8)).draw()?;

        // zoom: from the first orbit with perigee below 250 km to re-entry, x = days before decay (negative)
        let Some(i0) = run.track.iter().position(|r| r.hp < 250.0).filter(|_| run.end == "reentry") else {
            zoom.titled("perigee never below 250 km before the time limit", ("sans-serif", 16))?;
            continue;
        };
        let tail: Vec<_> = run.track[i0..].iter().map(|r| (r.days - run.days, r.hp, r.ha)).collect();
        let ztop = tail.iter().fold(0.0f64, |a, r| a.max(r.2)) + 10.0;
        let mut zc = ChartBuilder::on(&zoom)
            .caption(format!("perigee < 250 km to re-entry: {:.1} days", -tail[0].0), ("sans-serif", 18))
            .margin(10)
            .x_label_area_size(35)
            .y_label_area_size(60)
            .build_cartesian_2d(tail[0].0..0.0, H_END / 1e3..ztop)?;
        zc.configure_mesh().x_desc("days until re-entry").y_desc("altitude [km]").draw()?;
        for (c, apo) in [(C[0], true), (C[1], false)] {
            zc.draw_series(LineSeries::new(tail.iter().map(|r| (r.0, if apo { r.2 } else { r.1 })), c.stroke_width(2)))?;
        }
    }
    root.present()?;
    Ok(())
}

/// Companion to plot(): per run, latitude (left) and local solar time (right) of each orbit's perigee and apogee.
fn plot_locations(runs: &[Run], path: &Path) -> Result<(), Box<dyn std::error::Error>> {
    const C: [RGBColor; 2] = [RGBColor(31, 119, 180), RGBColor(214, 39, 40)];
    let root = BitMapBackend::new(path, (1800, 300 * runs.len() as u32)).into_drawing_area();
    root.fill(&WHITE)?;
    let tmax = runs.iter().filter_map(|r| r.track.last()).fold(1.0f64, |a, r| a.max(r.days));
    for (row, run) in root.split_evenly((runs.len(), 1)).iter().zip(runs) {
        let cols = row.split_evenly((1, 2));
        for (col, (title, y, lst)) in cols.iter().zip([("latitude [deg]", -90.0..90.0, false), ("local solar time [h]", 0.0..24.0, true)]) {
            let mut ch = ChartBuilder::on(col)
                .caption(format!("{}: {title}", run.name), ("sans-serif", 18))
                .margin(10)
                .x_label_area_size(35)
                .y_label_area_size(60)
                .build_cartesian_2d(0.0..tmax, y)?;
            ch.configure_mesh().x_desc("days since TLE epoch").y_desc(title).draw()?;
            for (name, c, apo) in [("apogee", C[0], true), ("perigee", C[1], false)] {
                let pick = move |r: &Orbit| match (apo, lst) {
                    (true, false) => r.lat_a,
                    (false, false) => r.lat_p,
                    (true, true) => r.lst_a,
                    (false, true) => r.lst_p,
                };
                // dots, not lines: LST wraps 24 -> 0 and perigee jumps between day and night passes
                ch.draw_series(run.track.iter().map(|r| Circle::new((r.days, pick(r)), 1, c.filled())))?
                    .label(name)
                    .legend(move |(x, y)| Circle::new((x + 10, y), 4, c.filled()));
            }
            ch.configure_series_labels().position(SeriesLabelPosition::UpperRight).background_style(WHITE.mix(0.8)).draw()?;
        }
    }
    root.present()?;
    Ok(())
}

fn main() {
    let cfg = Cfg::parse();
    satkit::earth_orientation_params::disable_eop_time_warning(); // runs past the EOP table; metres, irrelevant here
    fs::create_dir_all(&cfg.out).unwrap();
    let (t0, _) = initial_state();
    let settings = settings(&t0, cfg.max_days);
    let mut jobs = vec![
        (Mode::Fixed(cfg.area_low), "always end-on".to_string()),
        (Mode::Fixed(cfg.area_high), "always broadside".to_string()),
        (Mode::SunTracking, "sun-tracking (end-on in eclipse)".to_string()),
    ];
    jobs.extend(cfg.widths.iter().map(|w| (Mode::Dipper(w.to_radians()), format!("broadside ±{w}° around apogee"))));
    let runs: Vec<Run> = std::thread::scope(|sc| {
        let hs: Vec<_> = jobs.into_iter().map(|(m, name)| sc.spawn({
            let (cfg, settings) = (&cfg, &settings);
            move || simulate(cfg, m, name, settings)
        })).collect();
        hs.into_iter().map(|h| h.join().unwrap()).collect()
    });

    let mut f = fs::File::create(cfg.out.join("orbits.csv")).unwrap();
    writeln!(f, "run,t_days,hp_km,ha_km,ra_minus_rp_km,perigee_lat_deg,perigee_lst_h,apogee_lat_deg,apogee_lst_h").unwrap();
    let o = runs[0].track[0];
    println!(
        "start: TLE epoch {t0}, perigee {:.0} km at {:.0}° lat {:.1} h LST / apogee {:.0} km at {:.0}° lat {:.1} h LST",
        o.hp, o.lat_p, o.lst_p, o.ha, o.lat_a, o.lst_a
    );
    println!("{:<34} {:>9} {:>8} {:>8} {:>8} {:>9} {:>6} {:>6} {:>6} {:>6}  end", "run", "lifetime", "depth", "hp", "ha", "at_day", "lat_p", "lst_p", "lat_a", "lst_a");
    for r in &runs {
        for o in &r.track {
            let row = [o.days, o.hp, o.ha, o.depth, o.lat_p, o.lst_p, o.lat_a, o.lst_a].map(|x| format!("{x:.2}")).join(",");
            writeln!(f, "{},{row}", r.name).unwrap();
        }
        let o = r.deepest();
        let life = r.track.last().map_or(0.0, |o| o.days);
        println!(
            "{:<34} {:>9.0} {:>8.1} {:>8.1} {:>8.1} {:>9.0} {:>6.0} {:>6.1} {:>6.0} {:>6.1}  {}",
            r.name, life, o.depth, o.hp, o.ha, o.days, o.lat_p, o.lst_p, o.lat_a, o.lst_a, r.end
        );
    }
    println!("lifetime [days] | depth = largest apoapsis - periapsis radius over one orbit [km], with that orbit's perigee / apogee altitude [km], day,");
    println!("and where they are: geocentric latitude [deg] and local solar time [h] of the lowest / highest point");
    plot(&runs, &cfg.out.join("timelines.png")).expect("plot failed");
    plot_locations(&runs, &cfg.out.join("locations.png")).expect("plot failed");
    println!("wrote {}/orbits.csv, timelines.png and locations.png", cfg.out.display());
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn geometry_helpers() {
        assert!((wrap(1.5 * PI) + 0.5 * PI).abs() < 1e-12);
        // polar orbit, node on +x, satellite over the north pole: u = 90 deg
        let (r, v) = (Vector3::from_array([0.0, 0.0, 7e6]), Vector3::from_array([-7.5e3, 0.0, 0.0]));
        assert!((arg_lat(&r, &v) - PI / 2.0).abs() < 1e-12);
        // over the north pole is +90 deg; under the sun is local noon, opposite it midnight
        let sun = Vector3::from_array([1.5e11, 0.0, 0.0]);
        assert!((where_(&r, &sun).0 - 90.0).abs() < 1e-9);
        assert!((where_(&Vector3::from_array([7e6, 0.0, 0.0]), &sun).1 - 12.0).abs() < 1e-9);
        assert!(where_(&Vector3::from_array([-7e6, 0.0, 0.0]), &sun).1.abs() < 1e-9);
        // sun along the velocity: long face in the ram; sun across it: only the end face
        assert!((sun_tracking_area(0.034, 0.01, 1.0) - 0.034).abs() < 1e-12);
        assert!((sun_tracking_area(0.034, 0.01, 0.0) - 0.01).abs() < 1e-12);
    }

    /// Braking around apogee must stretch the orbit more than flying end-on does (0.3 m² to make 20 days enough).
    #[test]
    fn apogee_braking_grows_eccentricity() {
        let cfg = Cfg::parse_from(["x", "--max-days", "20", "--area-high", "0.3"]);
        let (t0, _) = initial_state();
        let s = settings(&t0, 20.0);
        let depth = |m| {
            let r = simulate(&cfg, m, String::new(), &s);
            r.track.last().unwrap().depth
        };
        let (lo, dip) = (depth(Mode::Fixed(cfg.area_low)), depth(Mode::Dipper(PI / 2.0)));
        assert!(dip > lo + 1.0, "end-on {lo:.2} km vs dipper {dip:.2} km");
    }
}
