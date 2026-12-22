//! Surrogate adaptive B&B, Online Resource 1, “Surrogate B&B and hybrid enclosures”.
use crate::{
    bernstein::{Maps, Net},
    interval::{down, up, Interval},
    parallel,
};
/// Requested normalized stopping tolerances, Numerical example and B&B tables.
pub const TOLERANCES: [f64; 5] = [1e-2, 1e-4, 1e-6, 1e-8, 1e-12];
/// CSV names of the five normalized stopping tolerances.
pub const LABELS: [&str; 5] = ["1e-02", "1e-04", "1e-06", "1e-08", "1e-12"];
/// A value bracket with the adaptive-search diagnostics reported in the supplement.
#[derive(Clone, Debug)]
pub struct Search {
    /// Enclosure of the minimum value, surrogate B&B definition.
    pub interval: Interval,
    /// Total boxes processed, including the initial mesh.
    pub boxes: usize,
    /// Maximum subdivision depth reached by the level search.
    pub depth: usize,
    /// Convergence, box-cap, or depth-cap termination.
    pub status: &'static str,
    /// Processed boxes at each refinement level.
    pub levels: Vec<usize>,
}
#[derive(Clone)]
struct BoxCell {
    net: Net,
    eps: f64,
}
/// Enclose a surrogate minimum with caps of 400000 splits per level and depth 60.
pub fn minimum(nets: &[Net], eps: Option<&[f64]>, degree: usize, upper0: f64, tol: f64) -> Search {
    let maps = Maps::new(degree);
    let mut cells: Vec<_> = nets
        .iter()
        .enumerate()
        .map(|(i, n)| BoxCell {
            net: n.clone(),
            eps: eps.map_or(0.0, |e| e[i]),
        })
        .collect();
    let mut upper = upper0;
    let mut lhat = f64::INFINITY;
    let mut final_lo = f64::INFINITY;
    let mut boxes = 0;
    let mut depth = 0;
    let mut status = "converged";
    let mut levels = Vec::new();
    while !cells.is_empty() {
        boxes += cells.len();
        levels.push(cells.len());
        let bounds = parallel::map(cells.len(), |i| {
            let b = &cells[i];
            let lo = maps.range(&b.net).lo;
            let (hi, mid) = maps.corners(&b.net);
            (
                if b.eps == 0.0 { lo } else { down(lo - b.eps) },
                if b.eps == 0.0 { hi } else { up(hi + b.eps) },
                mid - b.eps,
            )
        });
        upper = upper.min(bounds.iter().map(|v| v.1).fold(f64::INFINITY, f64::min));
        lhat = lhat
            .min(bounds.iter().map(|v| v.2).fold(f64::INFINITY, f64::min))
            .min(upper);
        let mut split = Vec::new();
        for (i, &(lo, _, _)) in bounds.iter().enumerate() {
            let alive = lo <= upper;
            let want = alive && lo < lhat - tol;
            if want {
                split.push(i);
            } else if alive {
                final_lo = final_lo.min(lo);
            }
        }
        if split.is_empty() {
            break;
        }
        if depth >= 60 || split.len() > 400000 {
            status = if depth >= 60 { "max_depth" } else { "box_cap" };
            for &i in &split {
                final_lo = final_lo.min(bounds[i].0);
            }
            break;
        }
        let children = parallel::map(split.len(), |j| {
            let b = &cells[split[j]];
            maps.split(&b.net).map(|net| BoxCell { net, eps: b.eps })
        });
        // Minima and split decisions are permutation invariant; keep child-major order.
        let mut children: Vec<_> = children.into_iter().map(|a| a.map(Some)).collect();
        cells.clear();
        cells.reserve(split.len() * 4);
        for side in 0..4 {
            for a in &mut children {
                cells.push(a[side].take().unwrap());
            }
        }
        depth += 1;
    }
    Search {
        interval: Interval::new(final_lo.min(upper), upper),
        boxes,
        depth,
        status,
        levels,
    }
}
