//! Interactive perigee/apogee history of satellites by NORAD id, from every TLE in the Space-Track
//! history (huggingface.co/datasets/juliensimon/space-track-tle-history), plus derived quantities
//! such as free-molecular aerodynamic heating.
//!
//! Each TLE is propagated with satkit's SGP4 over one orbit from its epoch (`SAMPLES` points). The
//! perigee/apogee are the min/max altitude above the WGS84 ellipsoid along that orbit. Along the
//! same orbit, NRLMSISE-00 density (satkit, with the historical space weather record) and the speed
//! relative to a co-rotating atmosphere give the free-molecular heat flux q = ½ ρ v³ (accommodation
//! coefficient 1: the upper bound, all incident kinetic energy becomes heat) and ½ ρ v² dynamic pressure.

use clap::Parser;
use duckdb::Connection;
use eframe::egui;
use egui_plot::{Legend, Line, LineStyle, Plot, PlotPoints};
use satkit::frametransform::qteme2itrf;
use satkit::itrfcoord::ITRFCoord;
use satkit::mathtypes::Vector3;
use satkit::nrlmsise::nrlmsise;
use satkit::sgp4::{SGP4Error, sgp4};
use satkit::{Duration, Instant, TLE};
use std::path::{Path, PathBuf};
use std::sync::mpsc::{Receiver, Sender, channel};
use std::{fs, thread};

type Res<T> = Result<T, Box<dyn std::error::Error + Send + Sync>>;

const HF: &str = "hf://datasets/juliensimon/space-track-tle-history/data";
const SAMPLES: usize = 72; // per orbit: 5° of mean anomaly
const RHO_MAX_ALT_KM: f64 = 1000.0; // above this the heating is negligible; skip NRLMSISE
const OMEGA_E: f64 = 7.292115e-5; // rad/s

#[derive(Parser)]
#[command(about = "Plot perigee/apogee (and derived quantities) of satellites over their whole TLE history")]
struct Cli {
    /// Cache directory for per-satellite TLE parquet files and the SATCAT
    #[arg(long, default_value = "data")]
    data: PathBuf,
    /// NORAD ids to load at start (more can be added in the UI)
    ids: Vec<i32>,
}

/// One TLE propagated over one orbit.
#[derive(Clone, Copy)]
struct Row {
    year: f64,
    hp: f64,
    ha: f64,
    q_peak: f64,
    q_avg: f64,
    rho_peak: f64,
    pdyn: f64,
}

/// Derived quantities: label, value, all plotted as log10 since they span decades.
const DERIVED: [(&str, fn(&Row) -> f64); 4] = [
    ("Peak free-molecular heat flux ½ρv³ [W/m²]", |r| r.q_peak),
    ("Orbit-average free-molecular heat flux [W/m²]", |r| r.q_avg),
    ("Density at peak heating [kg/m³]", |r| r.rho_peak),
    ("Peak dynamic pressure ½ρv² [Pa]", |r| r.pdyn),
];

struct Sat {
    id: i32,
    name: String,
    rows: Vec<Row>,
}

fn hf_token() -> Option<String> {
    std::env::var("HF_TOKEN").ok().or_else(|| {
        let env = fs::read_to_string("../.env").ok()?;
        env.lines()
            .find_map(|l| l.strip_prefix("HF_TOKEN="))
            .map(|t| t.trim().trim_matches(['"', '\'']).to_string())
    })
}

/// Name and cached TLE parquet for `id`, downloading the SATCAT and the satellite's TLEs on first use.
/// Only the years between launch and decay (SATCAT) are read from the dataset.
fn fetch(id: i32, data: &Path) -> Res<(String, PathBuf)> {
    fs::create_dir_all(data)?;
    let db = Connection::open_in_memory()?;
    db.execute_batch("INSTALL httpfs; LOAD httpfs;")?;
    let satcat = data.join("satcat.csv");
    if !satcat.exists() {
        db.execute_batch(&format!(
            "COPY (SELECT * FROM read_csv('https://celestrak.org/pub/satcat.csv', all_varchar = true)) TO '{}' (HEADER)",
            satcat.display()
        ))?;
    }
    let (name, y0, y1): (String, i64, i64) = db
        .query_row(
            &format!(
                "SELECT OBJECT_NAME, coalesce(year(try_cast(LAUNCH_DATE AS DATE)), 1959),
                        least(coalesce(year(try_cast(DECAY_DATE AS DATE)), 9999), year(current_date))
                 FROM read_csv('{}', all_varchar = true) WHERE try_cast(NORAD_CAT_ID AS INT) = ?",
                satcat.display()
            ),
            [id],
            |r| Ok((r.get(0)?, r.get(1)?, r.get(2)?)),
        )
        .map_err(|e| format!("NORAD {id} not in SATCAT: {e}"))?;
    let out = data.join(format!("tle_{id}.parquet"));
    if !out.exists() {
        let token = hf_token().ok_or("set HF_TOKEN or put it in ../.env")?;
        db.execute("CREATE SECRET hf (TYPE huggingface, TOKEN ?)", [token])?;
        let files: Vec<String> = (y0..=y1).map(|y| format!("'{HF}/tle_{y}.parquet'")).collect();
        let tmp = out.with_extension("part");
        db.execute_batch(&format!(
            "COPY (SELECT * FROM read_parquet([{}], union_by_name = true) WHERE norad_id = {id} ORDER BY epoch)
             TO '{}' (FORMAT parquet)",
            files.join(","),
            tmp.display()
        ))?;
        fs::rename(tmp, &out)?;
    }
    Ok((name, out))
}

/// TLEs from a cached parquet, rebuilt from the dataset's element columns (it has no raw TLE lines).
fn load_tles(path: &Path) -> Res<Vec<TLE>> {
    let db = Connection::open_in_memory()?;
    let mut st = db.prepare(&format!(
        "SELECT epoch(epoch)::DOUBLE, mean_motion, eccentricity, inclination, raan, arg_perigee, mean_anomaly, bstar
         FROM read_parquet('{}') WHERE mean_motion > 0 ORDER BY epoch",
        path.display()
    ))?;
    let rows = st.query_map([], |r| {
        let v: [f64; 8] = [r.get(0)?, r.get(1)?, r.get(2)?, r.get(3)?, r.get(4)?, r.get(5)?, r.get(6)?, r.get(7)?];
        Ok(v)
    })?;
    rows.map(|r| {
        let [t, n, e, i, raan, argp, ma, bstar] = r?;
        let mut tle = TLE::new();
        tle.epoch = Instant::from_unixtime(t);
        (tle.mean_motion, tle.eccen, tle.inclination, tle.raan) = (n, e, i, raan);
        (tle.arg_of_perigee, tle.mean_anomaly, tle.bstar) = (argp, ma, bstar);
        Ok(tle)
    })
    .collect()
}

/// Propagate one TLE over one orbit from its epoch. None if SGP4 fails (e.g. decayed).
fn propagate(tle: &mut TLE) -> Option<Row> {
    if !(tle.mean_motion > 0.0) {
        return None;
    }
    let period = 86400.0 / tle.mean_motion;
    let t0 = tle.epoch;
    let times: Vec<Instant> =
        (0..SAMPLES).map(|k| t0 + Duration::from_seconds(period * k as f64 / SAMPLES as f64)).collect();
    let st = sgp4(tle, &times).ok()?;
    if st.errcode.iter().any(|e| *e != SGP4Error::SGP4Success) {
        return None;
    }
    let (mut hp, mut ha, mut q_peak, mut q_sum, mut rho_peak, mut pdyn) = (f64::MAX, f64::MIN, 0.0, 0.0, 0.0, 0.0f64);
    for (k, t) in times.iter().enumerate() {
        let r = Vector3::from_array([st.pos[(0, k)], st.pos[(1, k)], st.pos[(2, k)]]);
        let (lat, lon, h) = ITRFCoord::from_slice((qteme2itrf(t) * r).as_slice()).ok()?.to_geodetic_deg();
        let h = h / 1e3;
        (hp, ha) = (hp.min(h), ha.max(h));
        if h < RHO_MAX_ALT_KM {
            let rho = nrlmsise(h.max(0.0), Some(lat), Some(lon), Some(t), true).0;
            // velocity relative to an atmosphere co-rotating about TEME z: v - ω×r
            let v = [st.vel[(0, k)] + OMEGA_E * r[1], st.vel[(1, k)] - OMEGA_E * r[0], st.vel[(2, k)]];
            let v2 = v.iter().map(|x| x * x).sum::<f64>();
            let q = 0.5 * rho * v2 * v2.sqrt();
            q_sum += q;
            pdyn = pdyn.max(0.5 * rho * v2);
            if q > q_peak {
                (q_peak, rho_peak) = (q, rho);
            }
        }
    }
    // shortcut: decimal year as 1970 + days/365.25 (off by < 1 day); fine for a decades-long axis
    let year = 1970.0 + t0.as_unixtime() / (365.25 * 86400.0);
    Some(Row { year, hp, ha, q_peak, q_avg: q_sum / SAMPLES as f64, rho_peak, pdyn })
}

/// Propagate all TLEs on all cores, keeping epoch order.
fn propagate_all(mut tles: Vec<TLE>) -> Vec<Row> {
    let n = thread::available_parallelism().map_or(4, |n| n.get());
    let chunk = tles.len().div_ceil(n).max(1);
    thread::scope(|s| {
        let hs: Vec<_> = tles
            .chunks_mut(chunk)
            .map(|c| s.spawn(move || c.iter_mut().filter_map(propagate).collect::<Vec<_>>()))
            .collect();
        hs.into_iter().flat_map(|h| h.join().unwrap()).collect()
    })
}

fn load_sat(id: i32, data: &Path) -> Res<Sat> {
    let (name, path) = fetch(id, data)?;
    let tles = load_tles(&path)?;
    if tles.is_empty() {
        return Err(format!("no TLEs for NORAD {id}").into());
    }
    Ok(Sat { id, name, rows: propagate_all(tles) })
}

struct App {
    data: PathBuf,
    sats: Vec<Sat>,
    pending: Vec<i32>,
    errors: Vec<String>,
    input: String,
    derived: usize,
    show_hp: bool,
    show_ha: bool,
    tx: Sender<(i32, Result<Sat, String>)>,
    rx: Receiver<(i32, Result<Sat, String>)>,
}

impl App {
    fn request(&mut self, id: i32, ctx: &egui::Context) {
        if self.pending.contains(&id) || self.sats.iter().any(|s| s.id == id) {
            return;
        }
        self.pending.push(id);
        let (tx, data, ctx) = (self.tx.clone(), self.data.clone(), ctx.clone());
        thread::spawn(move || {
            let _ = tx.send((id, load_sat(id, &data).map_err(|e| e.to_string())));
            ctx.request_repaint();
        });
    }
}

/// Fixed colour per satellite so its perigee, apogee and derived curves match.
fn color(i: usize) -> egui::Color32 {
    const C: [(u8, u8, u8); 8] = [
        (31, 119, 180), (255, 127, 14), (44, 160, 44), (214, 39, 40),
        (148, 103, 189), (140, 86, 75), (227, 119, 194), (23, 190, 207),
    ];
    let (r, g, b) = C[i % C.len()];
    egui::Color32::from_rgb(r, g, b)
}

impl eframe::App for App {
    fn ui(&mut self, ui: &mut egui::Ui, _frame: &mut eframe::Frame) {
        let ctx = ui.ctx().clone();
        while let Ok((id, r)) = self.rx.try_recv() {
            self.pending.retain(|&p| p != id);
            match r {
                Ok(s) => self.sats.push(s),
                Err(e) => self.errors.push(format!("{id}: {e}")),
            }
        }
        egui::Panel::left("controls").show(ui, |ui| {
            ui.heading("Satellites");
            ui.horizontal(|ui| {
                let r = ui.add(egui::TextEdit::singleline(&mut self.input).hint_text("NORAD id").desired_width(80.0));
                let enter = r.lost_focus() && ui.input(|i| i.key_pressed(egui::Key::Enter));
                if ui.button("Add").clicked() || enter {
                    match self.input.trim().parse() {
                        Ok(id) => self.request(id, &ctx),
                        Err(_) => self.errors.push(format!("not a NORAD id: {:?}", self.input)),
                    }
                    self.input.clear();
                }
            });
            let mut remove = None;
            for (i, s) in self.sats.iter().enumerate() {
                ui.horizontal(|ui| {
                    if ui.small_button("✕").clicked() {
                        remove = Some(i);
                    }
                    ui.colored_label(color(i), format!("{} {} ({} TLEs)", s.id, s.name, s.rows.len()));
                });
            }
            if let Some(i) = remove {
                self.sats.remove(i);
            }
            for id in &self.pending {
                ui.horizontal(|ui| {
                    ui.spinner();
                    ui.label(format!("{id}: fetching + propagating…"));
                });
            }
            for e in &self.errors {
                ui.colored_label(egui::Color32::RED, e);
            }
            if !self.errors.is_empty() && ui.small_button("clear errors").clicked() {
                self.errors.clear();
            }
            ui.separator();
            ui.checkbox(&mut self.show_hp, "Perigee (solid)");
            ui.checkbox(&mut self.show_ha, "Apogee (dashed)");
            ui.label("Lower plot (log10):");
            for (i, (label, _)) in DERIVED.iter().enumerate() {
                ui.radio_value(&mut self.derived, i, *label);
            }
            ui.separator();
            ui.small("Drag to pan, scroll / ctrl-scroll to zoom, double-click to reset. X axes are linked.");
        });
        egui::CentralPanel::default().show(ui, |ui| {
            let link = egui::Id::unique("apsides_x_link");
            let h = ui.available_height() / 2.0 - 4.0;
            Plot::new("alt")
                .height(h)
                .legend(Legend::default())
                .link_axis(link, [true, false])
                .link_cursor(link, [true, false])
                .y_axis_label("altitude [km]")
                .show(ui, |p| {
                    for (i, s) in self.sats.iter().enumerate() {
                        let name = format!("{} {}", s.id, s.name);
                        if self.show_hp {
                            let pts: PlotPoints = s.rows.iter().map(|r| [r.year, r.hp]).collect();
                            p.line(Line::new(name.clone(), pts).color(color(i)));
                        }
                        if self.show_ha {
                            let pts: PlotPoints = s.rows.iter().map(|r| [r.year, r.ha]).collect();
                            p.line(Line::new(name, pts).color(color(i)).style(LineStyle::dashed_loose()));
                        }
                    }
                });
            let (label, f) = DERIVED[self.derived];
            Plot::new("derived")
                .height(h)
                .link_axis(link, [true, false])
                .link_cursor(link, [true, false])
                .x_axis_label("year")
                .y_axis_label(format!("log10 {label}"))
                .show(ui, |p| {
                    for (i, s) in self.sats.iter().enumerate() {
                        let pts: PlotPoints =
                            s.rows.iter().filter(|r| f(r) > 0.0).map(|r| [r.year, f(r).log10()]).collect();
                        p.line(Line::new(format!("{} {}", s.id, s.name), pts).color(color(i)));
                    }
                });
        });
    }
}

fn main() -> eframe::Result {
    let cli = Cli::parse();
    let (tx, rx) = channel();
    let mut app = App {
        data: cli.data,
        sats: vec![],
        pending: vec![],
        errors: vec![],
        input: String::new(),
        derived: 0,
        show_hp: true,
        show_ha: true,
        tx,
        rx,
    };
    eframe::run_native(
        "Apsides viewer",
        eframe::NativeOptions::default(),
        Box::new(move |cc| {
            for id in cli.ids {
                app.request(id, &cc.egui_ctx);
            }
            Ok(Box::new(app))
        }),
    )
}

#[cfg(test)]
mod tests {
    use super::*;

    /// ISS-like TLE: perigee/apogee near 415-425 km, heat flux of order 1e-1..1 W/m².
    #[test]
    fn iss_altitudes_and_heating() {
        let mut tle = TLE::load_2line(
            "1 25544U 98067A   24001.50000000  .00016717  00000-0  30163-3 0  9990",
            "2 25544  51.6416 208.9163 0005487  31.3020 328.8410 15.49884158432871",
        )
        .unwrap();
        let r = propagate(&mut tle).unwrap();
        assert!((390.0..440.0).contains(&r.hp) && (400.0..450.0).contains(&r.ha), "{} {}", r.hp, r.ha);
        assert!(r.ha >= r.hp && r.q_peak >= r.q_avg && r.q_avg > 0.0);
        assert!((1e-3..10.0).contains(&r.q_peak), "q_peak {}", r.q_peak);
    }

    /// A cached parquet in the dataset's schema gives the same orbit as the equivalent TLE text.
    #[test]
    fn load_dataset_schema() {
        let path = std::env::temp_dir().join(format!("apsides_test_{}.parquet", std::process::id()));
        Connection::open_in_memory()
            .unwrap()
            .execute_batch(&format!(
                "COPY (SELECT 25544 AS norad_id, TIMESTAMPTZ '2024-01-01 12:00:00+00' AS epoch, 51.6416::FLOAT AS inclination,
                   208.9163::FLOAT AS raan, 0.0005487::FLOAT AS eccentricity, 31.3020::FLOAT AS arg_perigee,
                   328.8410::FLOAT AS mean_anomaly, 15.49884158 AS mean_motion, 0.00030163 AS bstar)
                   TO '{}' (FORMAT parquet)",
                path.display()
            ))
            .unwrap();
        let rows = propagate_all(load_tles(&path).unwrap());
        fs::remove_file(&path).unwrap();
        let mut tle = TLE::load_2line(
            "1 25544U 98067A   24001.50000000  .00016717  00000-0  30163-3 0  9990",
            "2 25544  51.6416 208.9163 0005487  31.3020 328.8410 15.49884158432871",
        )
        .unwrap();
        let want = propagate(&mut tle).unwrap();
        assert_eq!(rows.len(), 1);
        assert!((rows[0].hp - want.hp).abs() < 0.5 && (rows[0].ha - want.ha).abs() < 0.5);
        assert!((rows[0].year - 2024.0).abs() < 0.01, "{}", rows[0].year);
    }
}
