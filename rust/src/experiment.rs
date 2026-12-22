//! The ten configurations and summaries of the paper's Numerical example.
use crate::{
    branch_and_bound::{self, Search, LABELS, TOLERANCES},
    fit,
    interval::Interval,
    recovery,
    reference::{self, Reference},
    screening, source,
};
use std::{collections::BTreeMap, io, path::Path, time::Instant};
/// One configuration of Table 2, with independently computed values.
pub struct Case {
    /// Macro-grid size per axis, Table 2.
    pub n: usize,
    /// Spline degree, Table 2.
    pub p: usize,
    /// Positive sample range, arithmetic contract.
    pub scale: f64,
    /// Upper-observation evaluation allowance, source interface.
    pub delta: f64,
    /// Normalized recovery-bound extrema, Online Resource 1, “Fixed recovery rule”.
    pub epsilon: Interval,
    /// Sampled midpoint field range used in the summary tables.
    pub field_range: f64,
    /// Unscreened physical interval, Table 2.
    pub b2: Interval,
    /// Screened physical interval, Table 2.
    pub ds: Interval,
    /// Physical root bracket, Online Resource 1, B&B root comparison.
    pub root: Interval,
    /// Retained fit-cell count, Section 3, screened bounds.
    pub active_fit: usize,
    /// Retained source-cell count, Section 3, screened bounds.
    pub active_source: usize,
    /// Retained union count, Algorithm 1.
    pub active_union: usize,
    /// Adaptive fit/source searches and physical error interval, in tolerance order.
    pub bnb: Vec<(Search, Search, Interval)>,
    /// Independent reference bracket, Online Resource 1, “Reference minima”.
    pub reference: Reference,
}
/// Compute both spline degrees for a grid, sharing only the source samples.
pub fn grid(n: usize) -> Vec<Case> {
    let time = Instant::now();
    let s = source::sample(n);
    let e = recovery::bounds(&s);
    let extrema = Interval::new(
        e.iter().copied().fold(f64::INFINITY, f64::min),
        e.iter().copied().fold(0.0, f64::max),
    );
    let (h, hr) = s.normalized();
    let mut results = Vec::new();
    for p in [2, 3] {
        let maps = fit::stencils(n, p);
        let cells = fit::apply(n, p, &h, &hr, &maps);
        let prep = screening::prepare(&cells, e.clone(), p);
        drop(cells);
        let powers = fit::fitted_powers(n, p, &h, &maps);
        let r = reference::compute(&powers, p, s.offset, s.scale, prep.ds.bound());
        drop(powers);
        let mut bnb = Vec::new();
        for tol in TOLERANCES {
            let mp = branch_and_bound::minimum(&prep.fit, None, p, f64::INFINITY, tol);
            let mf = branch_and_bound::minimum(&prep.recovery, Some(&prep.epsilon), 5, 0.0, tol);
            let interval = mp.interval.sub(mf.interval).physical(s.scale);
            bnb.push((mp, mf, interval));
        }
        results.push(Case {
            n,
            p,
            scale: s.scale,
            delta: s.delta,
            epsilon: extrema,
            field_range: s.field_range,
            b2: prep.b2.physical(s.scale),
            ds: prep.ds.physical(s.scale),
            root: prep.root.physical(s.scale),
            active_fit: prep.active_fit,
            active_source: prep.active_source,
            active_union: prep.active_union,
            bnb,
            reference: r,
        });
        eprintln!(
            "computed n={n} p={p} ({:.3}s for this grid so far)",
            time.elapsed().as_secs_f64()
        );
    }
    results
}
/// Recompute a selected set of grids; results are ordered as in Table 2.
pub fn run(grids: &[usize]) -> Vec<Case> {
    let mut out = Vec::new();
    for &n in grids {
        out.extend(grid(n));
    }
    out.sort_by_key(|r| (r.p, r.n));
    out
}
fn median(mut v: Vec<f64>) -> f64 {
    v.sort_by(f64::total_cmp);
    let n = v.len();
    if n % 2 == 1 {
        v[n / 2]
    } else {
        (v[n / 2 - 1] + v[n / 2]) / 2.0
    }
}
fn methods(c: &Case) -> Vec<(String, Interval)> {
    let mut out = vec![
        ("B2".into(), c.b2),
        ("SD".into(), c.ds),
        ("root".into(), c.root),
    ];
    for (i, &t) in LABELS.iter().enumerate() {
        let b = c.bnb[i].2;
        out.push((format!("BNB_{t}"), b));
        out.push((format!("BNBcapSD_{t}"), b.intersect(c.ds)));
    }
    out
}
/// Scalar values checked against archived and printed numbers, Numerical example.
pub fn numbers(cases: &[Case]) -> BTreeMap<String, f64> {
    let mut v = BTreeMap::new();
    let mut put = |k: String, x: f64| {
        v.insert(k, x);
    };
    for c in cases {
        let key = format!("p{}.n{}", c.p, c.n);
        let r = &c.reference;
        for (k, x) in [
            ("n", c.n as f64),
            ("p", c.p as f64),
            ("N", (c.n * c.n) as f64),
            ("scale", c.scale),
            ("delta", c.delta),
            ("epsilon_min", c.epsilon.lo),
            ("epsilon_max", c.epsilon.hi),
            ("E_star", r.midpoint),
            ("e_lower", r.error.lo),
            ("e_upper", r.error.hi),
            ("ref_width", r.error.width()),
            ("ref_relative_width", r.error.width() / r.midpoint),
            ("active_fit", c.active_fit as f64),
            ("active_source", c.active_source as f64),
            ("active_union", c.active_union as f64),
            ("ratio_B2_DS", c.b2.width() / c.ds.width()),
            ("dw_DS_pct", 100.0 * (1.0 - c.ds.width() / c.b2.width())),
        ] {
            put(format!("{key}.{k}"), x);
        }
        for (m, i) in methods(c) {
            for (k, x) in [
                ("lower", i.lo),
                ("upper", i.hi),
                ("width", i.width()),
                ("B", i.bound()),
                ("w_over_E", i.width() / r.midpoint),
                ("B_over_E", i.bound() / r.midpoint),
                (
                    "covers",
                    f64::from(i.lo <= r.error.lo && i.hi >= r.error.hi),
                ),
            ] {
                put(format!("{key}.{m}.{k}"), x);
            }
        }
        for (j, &t) in LABELS.iter().enumerate() {
            let (mp, mf, _) = &c.bnb[j];
            for (k, x) in [
                ("boxes_P", mp.boxes as f64),
                ("boxes_f", mf.boxes as f64),
                ("boxes_total", (mp.boxes + mf.boxes) as f64),
                ("boxes_beyond", (mp.boxes + mf.boxes - 2 * c.n * c.n) as f64),
                ("depth_P", mp.depth as f64),
                ("depth_f", mf.depth as f64),
                ("mP_width_norm", mp.interval.width()),
                ("mf_width_norm", mf.interval.width()),
            ] {
                put(format!("{key}.{k}_{t}"), x);
            }
        }
    }
    let fourth = source::fourth_sum();
    put("source.S".into(), fourth);
    put("source.leading_lower".into(), 5.0 * fourth / 288.0);
    put("source.leading_upper".into(), 23.0 * fourth / 1152.0);
    put("source.leading_width".into(), fourth / 384.0);
    for (j, &(m, n, w)) in source::MODES.iter().enumerate() {
        put(format!("source.mode{}.m", j + 1), m as f64);
        put(format!("source.mode{}.n", j + 1), n as f64);
        put(format!("source.mode{}.w", j + 1), w as f64 / 100.0);
    }
    for (k, x) in [
        ("source.modes", source::MODES.len() as f64),
        ("source.kappa", 0.025),
        ("source.time", 0.12),
        ("source.mean", 0.5),
        ("source.mobility", 1.0),
        ("source.a", -1.0),
        ("source.amplitude", 0.001),
        ("source.zx", 2.0 / 5.0),
        ("source.zy", 3.0 / 7.0),
        ("source.rx_lower_over_L", -2.0 / 5.0),
        ("source.rx_upper_over_L", 3.0 / 5.0),
        ("source.ry_lower_over_L", -3.0 / 7.0),
        ("source.ry_upper_over_L", 4.0 / 7.0),
    ] {
        put(k.into(), x);
    }
    for c in cases {
        if c.n == 512 {
            let key = format!("p{}.n512", c.p);
            put(
                format!("{key}.scaled_DS_lower"),
                c.ds.lo * (c.n as f64).powi(4),
            );
            put(
                format!("{key}.scaled_DS_upper"),
                c.ds.hi * (c.n as f64).powi(4),
            );
        }
    }
    let field_range = cases
        .iter()
        .max_by_key(|c| c.n)
        .map_or(0.0, |c| c.field_range);
    put("Delta_f".into(), field_range);
    put("configurations".into(), cases.len() as f64);
    for p in [2, 3] {
        let cs: Vec<_> = cases.iter().filter(|c| c.p == p).collect();
        for pair in cs.windows(2) {
            let (a, b) = (pair[0], pair[1]);
            for (m, x, y) in [
                ("DS", a.ds.width(), b.ds.width()),
                ("B2", a.b2.width(), b.b2.width()),
                ("E", a.reference.midpoint, b.reference.midpoint),
                ("B_DS", a.ds.bound(), b.ds.bound()),
            ] {
                put(format!("p{p}.rate_{m}.n{}", b.n), (x / y).log2());
            }
        }
        if cs.len() > 1 {
            let rates: Vec<_> = cs
                .windows(2)
                .map(|w| (w[0].reference.midpoint / w[1].reference.midpoint).log2())
                .collect();
            put(
                format!("p{p}.E_rate_min"),
                rates.iter().copied().fold(f64::INFINITY, f64::min),
            );
            put(
                format!("p{p}.E_rate_max"),
                rates.iter().copied().fold(f64::NEG_INFINITY, f64::max),
            );
        }
        put(
            format!("p{p}.B_equal_count"),
            cs.iter().filter(|c| c.ds.bound() == c.b2.bound()).count() as f64,
        );
        put(
            format!("p{p}.max_boxes_beyond_6_8"),
            cs.iter()
                .flat_map(|c| {
                    [2, 3].map(|j| (c.bnb[j].0.boxes + c.bnb[j].1.boxes - 2 * c.n * c.n) as f64)
                })
                .fold(0.0, f64::max),
        );
        put(
            format!("p{p}.min_boxes_beyond_6_8"),
            cs.iter()
                .flat_map(|c| {
                    [2, 3].map(|j| (c.bnb[j].0.boxes + c.bnb[j].1.boxes - 2 * c.n * c.n) as f64)
                })
                .fold(f64::INFINITY, f64::min),
        );
    }
    if let Some(first) = cases.first() {
        for (name, _) in methods(first) {
            let pairs: Vec<_> = cases
                .iter()
                .map(|c| {
                    (
                        c,
                        methods(c).into_iter().find(|(m, _)| m == &name).unwrap().1,
                    )
                })
                .collect();
            let key = format!("summary.{name}");
            let at512: Vec<_> = pairs.iter().filter(|(c, _)| c.n == 512).collect();
            for (k, x) in [
                (
                    "coverage",
                    pairs
                        .iter()
                        .filter(|(c, i)| {
                            i.lo <= c.reference.error.lo && i.hi >= c.reference.error.hi
                        })
                        .count() as f64,
                ),
                (
                    "narrower_than_B2",
                    pairs
                        .iter()
                        .filter(|(c, i)| i.width() < c.b2.width())
                        .count() as f64,
                ),
                (
                    "median_dw_pct",
                    median(
                        pairs
                            .iter()
                            .map(|(c, i)| 100.0 * (1.0 - i.width() / c.b2.width()))
                            .collect(),
                    ),
                ),
                (
                    "median_w_over_Df",
                    median(pairs.iter().map(|(_, i)| i.width() / field_range).collect()),
                ),
                (
                    "median_w_over_E",
                    median(
                        pairs
                            .iter()
                            .map(|(c, i)| i.width() / c.reference.midpoint)
                            .collect(),
                    ),
                ),
                (
                    "median_B_over_E",
                    median(
                        pairs
                            .iter()
                            .map(|(c, i)| i.bound() / c.reference.midpoint)
                            .collect(),
                    ),
                ),
                (
                    "B_over_E_le_10",
                    pairs
                        .iter()
                        .filter(|(c, i)| i.bound() / c.reference.midpoint <= 10.0)
                        .count() as f64,
                ),
            ] {
                put(format!("{key}.{k}"), x);
            }
            if !at512.is_empty() {
                put(
                    format!("{key}.median_dw512_pct"),
                    median(
                        at512
                            .iter()
                            .map(|(c, i)| 100.0 * (1.0 - i.width() / c.b2.width()))
                            .collect(),
                    ),
                );
                put(
                    format!("{key}.DS_narrower_at_512"),
                    at512
                        .iter()
                        .filter(|(c, i)| c.ds.width() < i.width())
                        .count() as f64,
                );
            }
        }
    }
    for (j, &t) in LABELS.iter().enumerate() {
        for (k, x) in [
            (
                "both_converged",
                cases
                    .iter()
                    .filter(|c| {
                        c.bnb[j].0.status == "converged" && c.bnb[j].1.status == "converged"
                    })
                    .count(),
            ),
            (
                "capped",
                cases
                    .iter()
                    .filter(|c| c.bnb[j].0.status == "box_cap" || c.bnb[j].1.status == "box_cap")
                    .count(),
            ),
            (
                "refined",
                cases
                    .iter()
                    .filter(|c| c.bnb[j].0.boxes > c.n * c.n || c.bnb[j].1.boxes > c.n * c.n)
                    .count(),
            ),
            (
                "max_boxes",
                cases
                    .iter()
                    .map(|c| c.bnb[j].0.boxes + c.bnb[j].1.boxes)
                    .max()
                    .unwrap_or(0),
            ),
        ] {
            put(format!("status.{t}.{k}"), x as f64);
        }
        put(
            format!("hybrid_vs_root_all.{t}"),
            cases
                .iter()
                .filter(|c| c.ds.intersect(c.bnb[j].2).width() <= c.root.width())
                .count() as f64,
        );
    }
    for (k, x) in [
        (
            "root_equals_B2",
            cases.iter().filter(|c| c.root == c.b2).count(),
        ),
        (
            "DS_vs_root_win",
            cases
                .iter()
                .filter(|c| c.ds.width() < c.root.width())
                .count(),
        ),
        (
            "B_vs_root_win",
            cases
                .iter()
                .filter(|c| c.ds.bound() < c.root.bound())
                .count(),
        ),
        (
            "B_vs_root_tie",
            cases
                .iter()
                .filter(|c| c.ds.bound() == c.root.bound())
                .count(),
        ),
        (
            "max_retained_union_bound",
            cases
                .iter()
                .map(|c| c.active_fit + c.active_source)
                .max()
                .unwrap_or(0),
        ),
        (
            "max_retained_union",
            cases.iter().map(|c| c.active_union).max().unwrap_or(0),
        ),
        (
            "reference_converged",
            cases
                .iter()
                .filter(|c| c.reference.status == "converged")
                .count(),
        ),
    ] {
        put(k.into(), x as f64);
    }
    put(
        "max_ref_rel_width".into(),
        cases
            .iter()
            .map(|c| c.reference.error.width() / c.reference.midpoint)
            .fold(0.0, f64::max),
    );
    v
}
/// Search termination labels checked exactly against the archive.
pub fn statuses(cases: &[Case]) -> BTreeMap<String, String> {
    let mut out = BTreeMap::new();
    for c in cases {
        for (j, &t) in LABELS.iter().enumerate() {
            out.insert(
                format!("p{}.n{}.status_{t}", c.p, c.n),
                format!("{}/{}", c.bnb[j].0.status, c.bnb[j].1.status),
            );
        }
    }
    out
}
/// Print Table 2 from the new computation, at the paper's displayed precision.
pub fn print_table(cases: &[Case]) {
    println!("p    n       E_star         w_B2         w_DS   ratio        w_BNB_1e-6     w_BNB_1e-8   (A_P,A_f)");
    for c in cases {
        println!(
            "{} {:4}  {:12.2e} {:12.2e} {:12.2e} {:7.1}   {:12.2e}   {:12.2e}   ({},{})",
            c.p,
            c.n,
            c.reference.midpoint,
            c.b2.width(),
            c.ds.width(),
            c.b2.width() / c.ds.width(),
            c.bnb[2].2.width(),
            c.bnb[3].2.width(),
            c.active_fit,
            c.active_source
        );
    }
}
/// Write table and normalized panel (b),(c) series, Figure 1.
pub fn write_results(cases: &[Case], directory: &Path) -> io::Result<()> {
    std::fs::create_dir_all(directory)?;
    let mut table=String::from("p,n,E_star,e_lower,e_upper,B2_lower,B2_upper,B2_width,DS_lower,DS_upper,DS_width,B2_over_DS,BNB_1e-6_width,BNB_1e-8_width,active_fit,active_source\n");
    let mut figure=String::from("panel,p,n,h,B2_width,DS_width,E_star,B2_normalized,DS_normalized,E_normalized,h3_guide,h4_guide\n");
    for c in cases {
        table+=&format!("{},{},{:.17e},{:.17e},{:.17e},{:.17e},{:.17e},{:.17e},{:.17e},{:.17e},{:.17e},{:.17e},{:.17e},{:.17e},{},{}\n",c.p,c.n,c.reference.midpoint,c.reference.error.lo,c.reference.error.hi,c.b2.lo,c.b2.hi,c.b2.width(),c.ds.lo,c.ds.hi,c.ds.width(),c.b2.width()/c.ds.width(),c.bnb[2].2.width(),c.bnb[3].2.width(),c.active_fit,c.active_source);
        let base = cases
            .iter()
            .find(|a| a.p == c.p && a.n == 32)
            .map_or(f64::NAN, |a| a.b2.width());
        let h = 1.0 / c.n as f64;
        figure += &format!(
            "{},{},{},{:.17e},{:.17e},{:.17e},{:.17e},{:.17e},{:.17e},{:.17e},{:.17e},{:.17e}\n",
            if c.p == 2 { "b" } else { "c" },
            c.p,
            c.n,
            h,
            c.b2.width(),
            c.ds.width(),
            c.reference.midpoint,
            c.b2.width() / base,
            c.ds.width() / base,
            c.reference.midpoint / base,
            (32.0 * h).powi(3),
            (32.0 * h).powi(4)
        );
    }
    std::fs::write(directory.join("table.csv"), table)?;
    std::fs::write(directory.join("figure.csv"), figure)?;
    let mut metrics = String::from("item,value\n");
    for (k, v) in numbers(cases) {
        metrics += &format!("{k},{v:.17e}\n");
    }
    for (k, v) in statuses(cases) {
        metrics += &format!("{k},{v}\n");
    }
    std::fs::write(directory.join("metrics.csv"), metrics)
}
