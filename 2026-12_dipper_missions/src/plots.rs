use crate::{Cli, Obj};
use plotters::coord::Shift;
use plotters::prelude::*;
use std::{error::Error, path::Path};

type Res = Result<(), Box<dyn Error>>;

const PERIGEE: RGBColor = RGBColor(200, 60, 40);
const APOGEE: RGBColor = RGBColor(40, 90, 180);
/// Mission plots whose apogee goes above this get a log altitude axis, so the perigee stays readable.
const LOG_Y_ABOVE_KM: f64 = 1000.;

/// Perigee and apogee vs days since the object's first TLE, zoomed to its dips (dives shaded).
fn draw<DB: DrawingBackend>(area: &DrawingArea<DB, Shift>, o: &Obj, c: &Cli, font: u32) -> Res
where
    DB::ErrorType: 'static,
{
    let p = &o.pts;
    let t0 = p[0].t;
    let (d0, d1) = (p[o.dips[0].i0].t, p[o.dips.last().unwrap().i1].t);
    let pad = 0.25 * (d1 - d0) + 15.;
    let (x0, x1) = ((d0 - pad).max(t0) - t0, (d1 + pad).min(p[p.len() - 1].t) - t0);
    let shown: Vec<_> = p.iter().filter(|q| (x0..=x1).contains(&(q.t - t0))).collect();
    let ymax = shown.iter().map(|q| q.ha).fold(c.hp_max, f64::max) * 1.08;
    let name = if o.name.is_empty() { "?" } else { &o.name };
    let mut cb = ChartBuilder::on(area);
    cb.caption(format!("{name} — NORAD {} ({} {})", o.id, o.intl, o.owner), ("sans-serif", font))
        .margin(8)
        .x_label_area_size(font * 2)
        .y_label_area_size(font * 3);
    // Linear and log y are different coordinate types, so the drawing below is a macro used for both.
    macro_rules! plot {
        ($ch:expr) => {{
            let mut ch = $ch;
            ch.configure_mesh()
                .x_desc("days since first TLE")
                .y_desc("altitude [km]")
                .label_style(("sans-serif", font * 3 / 4))
                .x_label_formatter(&|x| format!("{x:.0}"))
                .y_label_formatter(&|y| format!("{y:.0}"))
                .light_line_style(WHITE.mix(0.0))
                .draw()?;
            for &(i0, i1) in o.dips.iter().flat_map(|d| &d.dives) {
                let (a, b) = (p[i0].t - t0, p[i1].t - t0);
                ch.draw_series([Rectangle::new([(a, 80.), (b, ymax)], RGBColor(255, 200, 0).mix(0.18).filled())])?;
            }
            ch.draw_series(LineSeries::new([(x0, c.hp_max), (x1, c.hp_max)], BLACK.mix(0.4)))?
                .label(format!("{:.0} km", c.hp_max))
                .legend(|(x, y)| PathElement::new([(x, y), (x + 15, y)], BLACK.mix(0.4)));
            for (lbl, col, f) in [("apogee", APOGEE, (|q| q.ha) as fn(&crate::Pt) -> f64), ("perigee", PERIGEE, |q| q.hp)] {
                ch.draw_series(LineSeries::new(shown.iter().map(|q| (q.t - t0, f(q))), col.stroke_width(2)))?
                    .label(lbl)
                    .legend(move |(x, y)| PathElement::new([(x, y), (x + 15, y)], col.stroke_width(2)));
            }
            ch.configure_series_labels()
                .position(SeriesLabelPosition::UpperRight)
                .label_font(("sans-serif", font * 3 / 4))
                .background_style(WHITE.mix(0.8))
                .border_style(BLACK.mix(0.3))
                .draw()?;
        }};
    }
    if ymax > LOG_Y_ABOVE_KM {
        plot!(cb.build_cartesian_2d(x0..x1, (80f64..ymax).log_scale())?);
    } else {
        plot!(cb.build_cartesian_2d(x0..x1, 80f64..ymax)?);
    }
    Ok(())
}

pub fn mission(path: &Path, o: &Obj, c: &Cli) -> Res {
    let root = BitMapBackend::new(path, (1000, 500)).into_drawing_area();
    root.fill(&WHITE)?;
    draw(&root, o, c, 20)?;
    root.present()?;
    Ok(())
}

pub fn grid(path: &Path, objs: &[&Obj], c: &Cli) -> Res {
    let cols = 3;
    let rows = objs.len().div_ceil(cols).max(1);
    let root = BitMapBackend::new(path, (cols as u32 * 640, rows as u32 * 360)).into_drawing_area();
    root.fill(&WHITE)?;
    for (a, o) in root.split_evenly((rows, cols)).iter().zip(objs) {
        draw(a, o, c, 16)?;
    }
    root.present()?;
    Ok(())
}

/// Every dip found: when it started vs how long it lasted, coloured by its lowest perigee.
pub fn overview(path: &Path, objs: &[Obj]) -> Res {
    let root = BitMapBackend::new(path, (1200, 600)).into_drawing_area();
    root.fill(&WHITE)?;
    let pts: Vec<(f64, f64, f64)> = objs
        .iter()
        .flat_map(|o| o.dips.iter().map(move |d| (&o.pts[d.i0..=d.i1], d.days)))
        .map(|(w, days)| {
            let lo = w.iter().map(|p| p.hp).fold(f64::INFINITY, f64::min);
            (1970. + w[0].t / 365.25, days, lo)
        })
        .collect();
    let dmax = pts.iter().map(|p| p.1).fold(30., f64::max) * 1.1;
    let mut ch = ChartBuilder::on(&root)
        .caption(format!("Intentional ignorosphere dips in the TLE record ({} dips)", pts.len()), ("sans-serif", 24))
        .margin(10)
        .x_label_area_size(40)
        .y_label_area_size(60)
        .build_cartesian_2d(1958f64..2027f64, 0f64..dmax)?;
    ch.configure_mesh()
        .x_desc("dip start (year)")
        .y_desc("days with perigee in the ignorosphere")
        .x_label_formatter(&|y| format!("{y:.0}"))
        .y_label_formatter(&|d| format!("{d:.0}"))
        .light_line_style(WHITE.mix(0.0))
        .draw()?;
    // Lowest perigee: 120 km (red) .. 200 km (blue)
    let col = |hp: f64| {
        let k = ((hp - 120.) / 80.).clamp(0., 1.);
        RGBColor((220. - 180. * k) as u8, (50. + 40. * k) as u8, (40. + 140. * k) as u8)
    };
    ch.draw_series(pts.iter().map(|&(x, y, hp)| Circle::new((x, y), 4, col(hp).mix(0.7).filled())))?;
    for (hp, lbl) in [(120., "lowest perigee 120 km or less"), (160., "160 km"), (200., "200 km")] {
        ch.draw_series([Circle::new((0., 1.), 0, col(hp).filled())])?
            .label(lbl)
            .legend(move |(x, y)| Circle::new((x + 5, y), 5, col(hp).filled()));
    }
    ch.configure_series_labels()
        .position(SeriesLabelPosition::UpperLeft)
        .background_style(WHITE.mix(0.8))
        .border_style(BLACK.mix(0.3))
        .draw()?;
    root.present()?;
    Ok(())
}
