//! Find satellites that intentionally flew "dipper" orbits: perigee held down in the ignorosphere
//! (below ~200 km) for weeks or more, in the Space-Track TLE history (see fetch.py).
//!
//! A dive is a stretch where the perigee is below `--hp-max` and the apogee below `--ha-max`.
//! Short gaps and brief excursions above `--hp-max` don't end it. Dives no more than
//! `--campaign-gap` apart form one dip (campaign), so repeated short dives count together.
//! A dip is kept if its dives add up to `--min-days` and the semi-major axis rises at least
//! `--min-boosts` times during it. Drag can
//! only lower the semi-major axis, so each rise means thrust, i.e. the dip was held on purpose.
//! Altitudes come from the TLE mean elements (a from mean motion, spherical Earth).

use clap::Parser;
use duckdb::Connection;
use std::{collections::HashMap, error::Error, fs, io::Write, path::PathBuf};

mod plots;

const MU: f64 = 398600.4418; // km^3/s^2
const RE: f64 = 6378.137; // km

#[derive(Parser)]
#[command(about = "Find intentional ignorosphere 'dipper' missions in the TLE history")]
pub struct Cli {
    /// Directory with tle_*.parquet and satcat.csv (from fetch.sh)
    #[arg(long, default_value = "data")]
    data: PathBuf,
    #[arg(long, default_value = "out")]
    out: PathBuf,
    /// Top of the ignorosphere: perigee below this counts as dipping [km]
    #[arg(long, default_value_t = 200.0)]
    pub hp_max: f64,
    /// Ignore dips with apogee above this (excludes GTO/HEO objects decaying slowly) [km]
    #[arg(long, default_value_t = 6000.0)]
    ha_max: f64,
    /// Least total time below --hp-max in a dip (summed over its dives) [days]
    #[arg(long, default_value_t = 21.0)]
    min_days: f64,
    /// Gaps / excursions above --hp-max up to this long don't end a dive [days]
    #[arg(long, default_value_t = 5.0)]
    gap_days: f64,
    /// Dives at most this far apart are one dip campaign (repeated short dives) [days]
    #[arg(long, default_value_t = 30.0)]
    campaign_gap: f64,
    /// A rise in semi-major axis above this between TLEs counts as a boost [km]
    #[arg(long, default_value_t = 1.0)]
    boost_km: f64,
    /// Boosts needed inside a dip to call it intentional
    #[arg(long, default_value_t = 2)]
    min_boosts: usize,
    /// Missions (longest dips first) in the README grid figure
    #[arg(long, default_value_t = 12)]
    grid: usize,
    /// At most this many of the grid's missions are military (the rest are the others)
    #[arg(long, default_value_t = 3)]
    grid_military: usize,
    /// Name mission plots just <norad>.png instead of <norad>_<name>_<cospar>.png
    #[arg(long)]
    plain_filenames: bool,
}

/// One TLE: time [days since 1970], perigee / apogee altitude and semi-major axis [km].
#[derive(Clone, Copy)]
pub struct Pt {
    pub t: f64,
    pub hp: f64,
    pub ha: f64,
    pub a: f64,
}

/// A dip campaign: TLE index span `i0..=i1`, its dives (index spans) and their summed length.
pub struct Dip {
    pub i0: usize,
    pub i1: usize,
    pub dives: Vec<(usize, usize)>,
    pub days: f64,
    pub boosts: usize,
    pub boost_km: f64,
}

pub struct Obj {
    pub id: i32,
    pub name: String,
    pub kind: String,
    pub owner: String,
    pub intl: String,
    pub pts: Vec<Pt>,
    pub dips: Vec<Dip>,
}

/// Median of 3 on each series, so one bad TLE can't fake a boost or a dip.
fn median3(p: &mut [Pt]) {
    let m = |a: f64, b: f64, c: f64| a.max(b).min(a.min(b).max(c));
    let q = p.to_vec();
    for i in 1..q.len().saturating_sub(1) {
        let (x, y, z) = (q[i - 1], q[i], q[i + 1]);
        p[i] = Pt { t: y.t, hp: m(x.hp, y.hp, z.hp), ha: m(x.ha, y.ha, z.ha), a: m(x.a, y.a, z.a) };
    }
}

const CATEGORIES: [&str; 2] = ["military", "potentially_scientific"];

/// Known military by name: US NRO reconnaissance cover names ("OPS ...") and Soviet/Russian
/// "COSMOS ..." satellites, which among objects held this low for weeks are Yantar/Kobalt
/// photo-reconnaissance. Everything else (science, tech demos, China's dual-use FSW) is
/// potentially scientific.
fn category(o: &Obj) -> &'static str {
    let mil = o.name.starts_with("OPS ") || (o.name.starts_with("COSMOS ") && o.owner == "CIS");
    CATEGORIES[if mil { 0 } else { 1 }]
}

/// Mission plot file name: `<norad>_<name>_<cospar>.png`, name made filesystem-safe.
fn plot_file(o: &Obj, plain: bool) -> String {
    let mut parts = vec![o.id.to_string()];
    if !plain {
        let safe: String = o.name.chars().map(|ch| if ch.is_ascii_alphanumeric() { ch } else { '-' }).collect();
        let safe = safe.split('-').filter(|w| !w.is_empty()).collect::<Vec<_>>().join("-");
        parts.extend([safe, o.intl.clone()].into_iter().filter(|s| !s.is_empty()));
    }
    format!("{}.png", parts.join("_"))
}

fn find_dips(p: &[Pt], c: &Cli) -> Vec<Dip> {
    let mut wins: Vec<(usize, usize)> = vec![];
    for (i, q) in p.iter().enumerate() {
        if q.hp >= c.hp_max || q.ha >= c.ha_max {
            continue;
        }
        match wins.last_mut() {
            Some(w) if q.t - p[w.1].t <= c.gap_days => w.1 = i,
            _ => wins.push((i, i)),
        }
    }
    let mut camps: Vec<Vec<(usize, usize)>> = vec![];
    for w in wins {
        match camps.last_mut() {
            Some(cp) if p[w.0].t - p[cp.last().unwrap().1].t <= c.campaign_gap => cp.push(w),
            _ => camps.push(vec![w]),
        }
    }
    camps
        .into_iter()
        .map(|dives| {
            let (i0, i1) = (dives[0].0, dives.last().unwrap().1);
            let days = dives.iter().map(|&(a, b)| p[b].t - p[a].t).sum();
            let ups: Vec<f64> =
                (i0 + 1..=i1).map(|i| p[i].a - p[i - 1].a).filter(|&d| d > c.boost_km).collect();
            Dip { i0, i1, dives, days, boosts: ups.len(), boost_km: ups.iter().sum() }
        })
        .filter(|d| d.days >= c.min_days && d.boosts >= c.min_boosts)
        .collect()
}

fn main() -> Result<(), Box<dyn Error>> {
    let c = Cli::parse();
    for cat in CATEGORIES {
        fs::create_dir_all(c.out.join("missions").join(cat))?;
    }
    let db = Connection::open_in_memory()?;
    let glob = c.data.join("tle_*.parquet");
    let t0 = std::time::Instant::now();
    // Pass 1 (whole archive): objects with any low-perigee TLEs spread over >= min_days.
    // Pass 2: the full TLE history of just those objects, duplicates averaged.
    db.execute_batch(&format!(
        "CREATE VIEW raw AS SELECT norad_id AS id, epoch(epoch)::DOUBLE / 86400 AS t,
             pow({MU} / pow(mean_motion * 2 * pi() / 86400, 2), 1 / 3) AS a, eccentricity::DOUBLE AS e
           FROM read_parquet('{}') WHERE mean_motion > 0 AND eccentricity BETWEEN 0 AND 0.99;
         CREATE TABLE cand AS SELECT id FROM raw
           WHERE a * (1 - e) - {RE} < {} AND a * (1 + e) - {RE} < {}
           GROUP BY id HAVING max(t) - min(t) >= {};",
        glob.display(), c.hp_max, c.ha_max, c.min_days
    ))?;
    let n: i64 = db.query_row("SELECT count(*) FROM cand", [], |r| r.get(0))?;
    eprintln!("{n} candidate objects ({:.0} s)", t0.elapsed().as_secs_f64());

    let mut st = db.prepare(
        "SELECT id, t, avg(a), avg(e) FROM raw WHERE id IN (SELECT id FROM cand)
         GROUP BY id, t ORDER BY id, t",
    )?;
    let mut hist: Vec<(i32, Vec<Pt>)> = vec![];
    let mut rows = st.query([])?;
    while let Some(r) = rows.next()? {
        let (id, t, a, e): (i32, f64, f64, f64) = (r.get(0)?, r.get(1)?, r.get(2)?, r.get(3)?);
        if hist.last().is_none_or(|h| h.0 != id) {
            hist.push((id, vec![]));
        }
        hist.last_mut().unwrap().1.push(Pt { t, hp: a * (1. - e) - RE, ha: a * (1. + e) - RE, a });
    }
    eprintln!("histories loaded ({:.0} s)", t0.elapsed().as_secs_f64());

    let satcat = c.data.join("satcat.csv");
    let mut names: HashMap<i32, [String; 4]> = HashMap::new();
    if satcat.exists() {
        let mut st = db.prepare(&format!(
            "SELECT NORAD_CAT_ID::INT, OBJECT_NAME, OBJECT_TYPE, OWNER, OBJECT_ID
             FROM read_csv('{}', all_varchar = true)",
            satcat.display()
        ))?;
        let mut rows = st.query([])?;
        while let Some(r) = rows.next()? {
            let s = |i| r.get::<_, Option<String>>(i).map(|s| s.unwrap_or_default());
            names.insert(r.get(0)?, [s(1)?, s(2)?, s(3)?, s(4)?]);
        }
    }

    let mut objs: Vec<Obj> = hist
        .into_iter()
        .filter_map(|(id, mut pts)| {
            median3(&mut pts);
            let dips = find_dips(&pts, &c);
            let [name, kind, owner, intl] = names.get(&id).cloned().unwrap_or_default();
            // Rocket bodies / debris can't hold a dip; their "boosts" are TLE noise during decay.
            (!dips.is_empty() && kind != "R/B" && kind != "DEB").then_some(Obj { id, name, kind, owner, intl, pts, dips })
        })
        .collect();
    let days = |o: &Obj| o.dips.iter().map(|d| d.days).sum::<f64>();
    objs.sort_by(|a, b| days(b).total_cmp(&days(a)));

    let date = |t: f64| -> Result<String, duckdb::Error> {
        db.query_row("SELECT strftime(to_timestamp(? * 86400), '%Y-%m-%d')", [t], |r| r.get(0))
    };
    let mut csv = fs::File::create(c.out.join("dips.csv"))?;
    writeln!(csv, "norad_id,name,type,owner,intl_designator,category,dip_start,dip_end,days_below,span_days,dives,min_perigee_km,median_perigee_km,median_apogee_km,boosts,boost_total_km,reentered")?;
    for o in &objs {
        for d in &o.dips {
            let w: Vec<Pt> = d.dives.iter().flat_map(|&(a, b)| o.pts[a..=b].to_vec()).collect();
            let med = |f: fn(&Pt) -> f64| {
                let mut v: Vec<f64> = w.iter().map(f).collect();
                v.sort_by(f64::total_cmp);
                v[v.len() / 2]
            };
            let min_hp = w.iter().map(|p| p.hp).fold(f64::INFINITY, f64::min);
            writeln!(
                csv,
                "{},\"{}\",{},{},{},{},{},{},{:.0},{:.0},{},{:.0},{:.0},{:.0},{},{:.1},{}",
                o.id, o.name, o.kind, o.owner, o.intl, category(o),
                date(o.pts[d.i0].t)?, date(o.pts[d.i1].t)?, d.days, o.pts[d.i1].t - o.pts[d.i0].t, d.dives.len(),
                min_hp, med(|p| p.hp), med(|p| p.ha), d.boosts, d.boost_km,
                d.i1 + 1 == o.pts.len()
            )?;
        }
        plots::mission(&c.out.join(format!("missions/{}/{}", category(o), plot_file(o, c.plain_filenames))), o, &c)?;
    }
    plots::overview(&c.out.join("overview.png"), &objs)?;
    // Grid: the longest non-military missions, then at most --grid-military military ones.
    let (mil, sci): (Vec<&Obj>, Vec<&Obj>) = objs.iter().partition(|o| category(o) == CATEGORIES[0]);
    let n_mil = c.grid_military.min(c.grid).min(mil.len());
    let mut top: Vec<&Obj> = sci.into_iter().take(c.grid - n_mil).collect();
    top.extend(mil.into_iter().take(n_mil));
    plots::grid(&c.out.join("top_missions.png"), &top, &c)?;
    eprintln!(
        "{} objects, {} dips -> {}/dips.csv, overview.png, top_missions.png, missions/<category>/*.png",
        objs.len(),
        objs.iter().map(|o| o.dips.len()).sum::<usize>(),
        c.out.display()
    );
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    fn cli() -> Cli {
        Cli::parse_from(["x"])
    }
    fn orbit(t: f64, hp: f64, ha: f64) -> Pt {
        Pt { t, hp, ha, a: RE + (hp + ha) / 2. }
    }

    #[test]
    fn held_dip_found_decay_ignored() {
        // 60 days at 170 x 400 km, re-boosted by 5 km every 10 days; perigee above 200 km before/after.
        let mut held: Vec<Pt> = (0..100).map(|d| orbit(d as f64, 250., 400.)).collect();
        for d in 20..80 {
            held[d] = orbit(d as f64, 170., 395. + 5. * ((d % 10 == 0) as u8 as f64) - (d % 10) as f64 * 0.5);
        }
        let dips = find_dips(&held, &cli());
        assert_eq!(dips.len(), 1);
        assert!(dips[0].boosts >= 5);
        assert_eq!((dips[0].i0, dips[0].i1), (20, 79));

        // Natural decay: 60 days below 200 km but the orbit only ever shrinks.
        let decay: Vec<Pt> = (0..60).map(|d| orbit(d as f64, 190. - d as f64, 600. - 5. * d as f64)).collect();
        assert!(find_dips(&decay, &cli()).is_empty());
    }

    #[test]
    fn repeated_short_dives_form_one_campaign() {
        // Five 6-day dives to 170 km, 20 days apart, climbing back to 250 km in between.
        // Each is under --min-days alone; together they are 30 days below 200 km.
        let p: Vec<Pt> = (0..100)
            .map(|d| orbit(d as f64, if (10..=16).contains(&(d % 20)) { 170. } else { 250. }, 400.))
            .collect();
        let dips = find_dips(&p, &cli());
        assert_eq!(dips.len(), 1);
        assert_eq!(dips[0].dives.len(), 5);
        assert_eq!(dips[0].days, 30.);
        assert!(dips[0].boosts >= 4);

        // Same dives, but campaigns split at 10 days: no single dip is long enough.
        let mut c = cli();
        c.campaign_gap = 10.;
        assert!(find_dips(&p, &c).is_empty());
    }

    #[test]
    fn categories() {
        let o = |name: &str, owner: &str| Obj {
            id: 1, name: name.into(), kind: String::new(), owner: owner.into(),
            intl: String::new(), pts: vec![], dips: vec![],
        };
        assert_eq!(category(&o("OPS 5642", "US")), "military");
        assert_eq!(category(&o("COSMOS 2495", "CIS")), "military");
        assert_eq!(category(&o("EXPLORER 55 (AE-5)", "US")), "potentially_scientific");
        assert_eq!(category(&o("FSW-3 4", "PRC")), "potentially_scientific");
    }

    #[test]
    fn plot_file_names() {
        let o = |name: &str, intl: &str| Obj {
            id: 43066, name: name.into(), kind: String::new(), owner: String::new(),
            intl: intl.into(), pts: vec![], dips: vec![],
        };
        assert_eq!(plot_file(&o("SLATS (TSUBAME)", "2017-082B"), false), "43066_SLATS-TSUBAME_2017-082B.png");
        assert_eq!(plot_file(&o("", ""), false), "43066.png");
        assert_eq!(plot_file(&o("SLATS (TSUBAME)", "2017-082B"), true), "43066.png");
    }

    #[test]
    fn median3_kills_single_outlier() {
        let mut p: Vec<Pt> = (0..5).map(|d| orbit(d as f64, 170., 300.)).collect();
        p[2] = orbit(2., 170., 900.);
        median3(&mut p);
        assert_eq!(p[2].ha, 300.);
    }
}
