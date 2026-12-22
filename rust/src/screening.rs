//! Double Screening and the unscreened bound, Algorithm 1 and Algorithm S1.
use crate::{
    bernstein::{Maps, Net},
    fit::Cell,
    interval::{down, up, Interval, EPS, TINY},
    parallel,
};
/// Prepared cell information shared by B2, DS, and adaptive B&B.
pub struct Prepared {
    /// Fit Bernstein nets, Section 3, screened bounds.
    pub fit: Vec<Net>,
    /// Recovered-source Bernstein nets, surrogate B&B.
    pub recovery: Vec<Net>,
    /// Per-cell normalized recovery bounds, Online Resource 1, “Fixed recovery rule”.
    pub epsilon: Vec<f64>,
    /// Unscreened interval with two subdivisions, Numerical example.
    pub b2: Interval,
    /// Double Screening interval, Section 3, screened bounds.
    pub ds: Interval,
    /// Root value-bracket intersection, Online Resource 1, “B&B root bracket”.
    pub root: Interval,
    /// Number of cells retained for the fitted minimum, Section 3, screened bounds.
    pub active_fit: usize,
    /// Number of cells retained for the source minimum, Section 3, screened bounds.
    pub active_source: usize,
    /// Number of cells in the union of the retained sets, Algorithm 1.
    pub active_union: usize,
}
/// Compute the shared outward nets, local defect intervals, and screening tests.
pub fn prepare(cells: &[Cell], epsilon: Vec<f64>, p: usize) -> Prepared {
    let pm = Maps::new(p);
    let dm = Maps::new(5);
    let local = parallel::map(cells.len(), |i| {
        let c = &cells[i];
        let e = epsilon[i];
        let sum = c
            .defect
            .iter()
            .zip(c.defect_radius)
            .map(|(&c, r)| up(c.abs() + r))
            .sum::<f64>();
        let r = up(up(
            sum * (1.0 + 8.0 * 36.0 * EPS / (1.0 - 8.0 * 36.0 * EPS)) + 16.0 * 36.0 * TINY
        ) + e);
        let pb = pm.convert_fit(Net {
            c: c.fit,
            r: c.fit_radius,
        });
        let db = dm.convert(Net {
            c: c.defect,
            r: c.defect_radius,
        });
        let z = dm.range(&db);
        let two = dm.range_at_depth(&db, 2);
        let signed = Interval::new(
            down(z.lo - e).max(down(two.lo - e)).max(-r),
            up(z.hi + e).min(up(two.hi + e)).min(r),
        );
        let mut jc = [0.0; 36];
        let mut jr = [0.0; 36];
        for k in 0..36 {
            jc[k] = c.fit[k] - c.defect[k];
            jr[k] = up(up(c.fit_radius[k] + c.defect_radius[k]) + EPS * jc[k].abs() + 2.0 * TINY);
        }
        let jb = dm.convert(Net { c: jc, r: jr });
        let lower = pm.range(&pb).lo;
        let upper = pm.corners(&pb).0;
        (pb, jb, signed, lower, upper, r)
    });
    let upper = local.iter().map(|v| v.4).fold(f64::INFINITY, f64::min);
    let mut blo = f64::INFINITY;
    let mut bhi = f64::NEG_INFINITY;
    let mut slo = f64::INFINITY;
    let mut shi = f64::NEG_INFINITY;
    let mut ap = 0;
    let mut af = 0;
    let mut union = 0;
    let mut lp = f64::INFINITY;
    let mut lf = f64::INFINITY;
    let mut fit = Vec::new();
    let mut recovery = Vec::new();
    for (pb, jb, signed, l, _, r) in local {
        let inp = l <= upper;
        let inf = down(l - r) <= up(0.0);
        ap += usize::from(inp);
        af += usize::from(inf);
        union += usize::from(inp || inf);
        blo = blo.min(signed.lo);
        bhi = bhi.max(signed.hi);
        if inp {
            slo = slo.min(signed.lo);
        }
        if inf {
            shi = shi.max(signed.hi);
        }
        lp = lp.min(l);
        lf = lf.min(down(l - signed.hi));
        fit.push(pb);
        recovery.push(jb);
    }
    let b2 = Interval::new(blo, bhi);
    Prepared {
        fit,
        recovery,
        epsilon,
        b2,
        ds: Interval::new(slo, shi),
        root: b2.intersect(Interval::new(down(lp), up(upper - lf))),
        active_fit: ap,
        active_source: af,
        active_union: union,
    }
}
