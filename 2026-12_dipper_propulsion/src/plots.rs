//! PNG figures: the sweep summary (2x2) and apogee/perigee timelines.

use crate::Summary;
use plotters::prelude::*;
use std::{error::Error, path::Path};

type Res = Result<(), Box<dyn Error>>;

/// Spelled-out names for figures (the short ids stay as CLI/CSV values).
fn thruster_name(id: &str) -> &str {
    match id {
        "coldgas" => "cold gas",
        "monoprop" => "green monopropellant",
        "electrospray" => "electrospray (electric)",
        "resistojet" => "water resistojet",
        "none" => "no propulsion",
        other => other,
    }
}

fn end_name(id: &str) -> &str {
    match id {
        "reentry" => "re-entered after the last burn",
        "reentry_while_burning" => "re-entered while still burning: could not hold perigee",
        "max_days" => "still in orbit when the simulation stopped",
        other => other,
    }
}

const COLORS: [RGBColor; 4] = [RGBColor(31, 119, 180), RGBColor(255, 127, 14), RGBColor(44, 160, 44), RGBColor(214, 39, 40)];

/// 2x2: dip days, station-keeping dv/day, coast-to-reentry days, peak heat vs target perigee (log y).
/// Circles+line = perigee held until propellant ran out; crosses = thrust could not hold it.
pub fn sweep(rows: &[Summary], path: &Path) -> Res {
    let root = BitMapBackend::new(path, (1560, 1040)).into_drawing_area();
    root.fill(&WHITE)?;
    let title = match rows.iter().find(|s| s.thruster == "none") {
        Some(n) => format!(
            "3U CubeSat dipper-orbit sweep  (lifetime from the start orbit with no propulsion: {}{:.0} days)",
            if n.end == "max_days" { "more than " } else { "" },
            n.total_days
        ),
        None => "3U CubeSat dipper-orbit sweep".into(),
    };
    let root = root.titled(&title, ("sans-serif", 26))?;
    let thrusters: Vec<&str> = {
        let mut v: Vec<&str> = rows.iter().filter(|s| s.thruster != "none" && s.reached).map(|s| s.thruster.as_str()).collect();
        v.dedup();
        v
    };
    let (xlo, xhi) = rows.iter().fold((f64::MAX, f64::MIN), |(a, b), s| (a.min(s.hp_target), b.max(s.hp_target)));
    let panels: [(&str, fn(&Summary) -> f64); 4] = [
        ("days at target perigee (from reaching it until propellant is gone)", |s| s.dip_days),
        ("station-keeping velocity change Δv [m/s per day]", |s| s.dv_per_day),
        ("days to re-entry after last burn", |s| s.deorbit_days_after_stop),
        ("peak free-molecular-flow heat flux ½ρv³ at perigee [kW/m²]", |s| s.peak_heat_kw),
    ];
    for (k, (area, (ylabel, f))) in root.split_evenly((2, 2)).iter().zip(panels).enumerate() {
        let vals: Vec<f64> = rows.iter().filter(|s| s.reached && s.thruster != "none").map(f).filter(|v| *v > 0.0).collect();
        if vals.is_empty() {
            continue;
        }
        let (lo, hi) = vals.iter().fold((f64::MAX, f64::MIN), |(a, b), &v| (a.min(v), b.max(v)));
        let mut ch = ChartBuilder::on(area)
            .margin(15)
            .x_label_area_size(45)
            .y_label_area_size(70)
            .build_cartesian_2d((xlo - 10.0)..(xhi + 10.0), (lo / 2.0..hi * 2.0).log_scale())?;
        ch.configure_mesh().x_desc("target perigee altitude [km]").y_desc(ylabel).label_style(("sans-serif", 16)).draw()?;
        for (i, th) in thrusters.iter().enumerate() {
            let c = COLORS[i % COLORS.len()];
            let pts = |held: bool| -> Vec<(f64, f64)> {
                rows.iter()
                    .filter(|s| s.thruster == *th && s.reached && s.sustained == held && f(s) > 0.0)
                    .map(|s| (s.hp_target, f(s)))
                    .collect()
            };
            let held = pts(true);
            ch.draw_series(LineSeries::new(held.clone(), c.stroke_width(2)))?
                .label(thruster_name(th))
                .legend(move |(x, y)| PathElement::new(vec![(x, y), (x + 20, y)], c.stroke_width(2)));
            ch.draw_series(held.into_iter().map(|p| Circle::new(p, 5, c.filled())))?;
            ch.draw_series(pts(false).into_iter().map(|p| Cross::new(p, 7, c.stroke_width(2))))?;
        }
        if k == 0 {
            ch.configure_series_labels()
                .position(SeriesLabelPosition::UpperLeft)
                .label_font(("sans-serif", 18))
                .background_style(WHITE.mix(0.8))
                .border_style(BLACK)
                .draw()?;
            ch.draw_series([Text::new("× = could not hold perigee", (xhi - 60.0, lo), ("sans-serif", 16))])?;
        }
    }
    root.present()?;
    Ok(())
}

/// One panel per run: measured apogee/perigee vs time, lowering and dipping phases shaded.
pub fn timelines(runs: &[&Summary], path: &Path) -> Res {
    let root = BitMapBackend::new(path, (1200, 280 * runs.len() as u32)).into_drawing_area();
    root.fill(&WHITE)?;
    for (area, s) in root.split_evenly((runs.len(), 1)).iter().zip(runs) {
        let tr = &s.track;
        let tmax = tr.last().map_or(1.0, |r| r.0);
        let ymax = tr.iter().fold(0.0f64, |a, r| a.max(r.2)) + 20.0;
        let mut ch = ChartBuilder::on(area)
            .caption(format!("{}, target perigee {} km  ({})", thruster_name(&s.thruster), s.hp_target, end_name(&s.end)), ("sans-serif", 20))
            .margin(10)
            .x_label_area_size(35)
            .y_label_area_size(60)
            .build_cartesian_2d(0.0..tmax, 80.0..ymax)?;
        ch.configure_mesh().x_desc("days since start date (--epoch)").y_desc("altitude [km]").draw()?;
        // same phase boundaries as the results table: start -> days_to_dip -> +dip_days
        let spans = [
            ("lowering perigee", COLORS[1], 0.0, s.days_to_dip),
            ("holding target perigee", COLORS[2], s.days_to_dip, s.days_to_dip + s.dip_days),
        ];
        for (label, c, a, b) in spans {
            if a.is_finite() && b.is_finite() {
                ch.draw_series([Rectangle::new([(a, 80.0), (b, ymax)], c.mix(0.15).filled())])?
                    .label(format!("{label} ({:.1} days)", b - a))
                    .legend(move |(x, y)| Rectangle::new([(x, y - 6), (x + 20, y + 6)], c.mix(0.3).filled()));
            }
        }
        for (name, c, idx) in [("apogee", COLORS[0], 2), ("perigee", COLORS[3], 1)] {
            ch.draw_series(LineSeries::new(tr.iter().map(|r| (r.0, if idx == 2 { r.2 } else { r.1 })), c.stroke_width(2)))?
                .label(name)
                .legend(move |(x, y)| PathElement::new(vec![(x, y), (x + 20, y)], c.stroke_width(2)));
        }
        ch.configure_series_labels().position(SeriesLabelPosition::LowerLeft).background_style(WHITE.mix(0.8)).draw()?;
    }
    root.present()?;
    Ok(())
}
