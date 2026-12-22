//! Independent reference brackets, Online Resource 1, “Reference minima”.
use crate::{
    interval::{down, up, Interval},
    rational::Rational as Q,
    recovery::choose,
    source,
};
use std::{cmp::Ordering, collections::BinaryHeap, time::Instant};
#[derive(Clone, Debug)]
struct RangeNet {
    lo: [f64; 36],
    hi: [f64; 36],
}
fn convert(c: &[f64; 36], p: usize) -> RangeNet {
    let mut net = RangeNet { lo: *c, hi: *c };
    for axis in 0..2 {
        let mut out = net.clone();
        for i in 0..=p {
            for j in 0..=p {
                let end = if axis == 0 { i } else { j };
                let index = |k| if axis == 0 { k * 6 + j } else { i * 6 + k };
                let mut lo = net.lo[index(0)];
                let mut hi = net.hi[index(0)];
                for k in 1..=end {
                    let w = choose(end, k) as f64 / choose(p, k) as f64;
                    let t = if w == 1.0 {
                        Interval::new(net.lo[index(k)], net.hi[index(k)])
                    } else {
                        Interval::new(net.lo[index(k)], net.hi[index(k)])
                            .mul(Interval::new(down(w), up(w)))
                    };
                    lo = down(lo + t.lo);
                    hi = up(hi + t.hi);
                }
                out.lo[i * 6 + j] = lo;
                out.hi[i * 6 + j] = hi;
            }
        }
        net = out;
    }
    net
}
fn lower(net: &RangeNet, p: usize) -> f64 {
    (0..=p)
        .flat_map(|i| (0..=p).map(move |j| net.lo[i * 6 + j]))
        .fold(f64::INFINITY, f64::min)
}
fn upper(net: &RangeNet, p: usize) -> f64 {
    let mut best = f64::INFINITY;
    for i in [0, p] {
        for j in [0, p] {
            best = best.min(net.hi[i * 6 + j]);
        }
    }
    let mut a = net.hi;
    for axis in [1, 0] {
        if axis == 1 {
            for i in 0..=p {
                for step in 0..p {
                    for j in 0..p - step {
                        a[i * 6 + j] = up(up(a[i * 6 + j] + a[i * 6 + j + 1]) * 0.5);
                    }
                }
            }
        } else {
            for step in 0..p {
                for i in 0..p - step {
                    a[i * 6] = up(up(a[i * 6] + a[(i + 1) * 6]) * 0.5);
                }
            }
        }
    }
    best.min(a[0])
}
fn split(net: &RangeNet, p: usize, axis: usize) -> [RangeNet; 2] {
    let mut left = net.clone();
    let mut right = net.clone();
    for line in 0..=p {
        let index = |k| {
            if axis == 0 {
                k * 6 + line
            } else {
                line * 6 + k
            }
        };
        let mut lo: Vec<_> = (0..=p).map(|k| net.lo[index(k)]).collect();
        let mut hi: Vec<_> = (0..=p).map(|k| net.hi[index(k)]).collect();
        for step in 0..=p {
            left.lo[index(step)] = lo[0];
            left.hi[index(step)] = hi[0];
            right.lo[index(p - step)] = lo[p - step];
            right.hi[index(p - step)] = hi[p - step];
            for k in 0..p - step {
                lo[k] = down(down(lo[k] + lo[k + 1]) * 0.5);
                hi[k] = up(up(hi[k] + hi[k + 1]) * 0.5);
            }
        }
    }
    [left, right]
}
struct Node {
    lower: f64,
    serial: usize,
    net: RangeNet,
    depth: [usize; 2],
}
impl PartialEq for Node {
    fn eq(&self, b: &Self) -> bool {
        self.serial == b.serial
    }
}
impl Eq for Node {}
impl PartialOrd for Node {
    fn partial_cmp(&self, b: &Self) -> Option<Ordering> {
        Some(self.cmp(b))
    }
}
impl Ord for Node {
    fn cmp(&self, b: &Self) -> Ordering {
        b.lower
            .total_cmp(&self.lower)
            .then_with(|| b.serial.cmp(&self.serial))
    }
}
/// Independently recomputed reference error bracket and midpoint magnitude.
pub struct Reference {
    /// Outward physical signed-error interval, Numerical example.
    pub error: Interval,
    /// Magnitude of the exact rational bracket midpoint, E_star.
    pub midpoint: f64,
    /// Final reference-search status, Online Resource 1, “Reference minima”.
    pub status: &'static str,
    /// Reference nodes created, including the initial mesh.
    pub nodes: usize,
}
/// Best-first outward B&B on stored fitted pieces, followed by exact source subtraction.
pub fn compute(
    coefficients: &[[f64; 36]],
    p: usize,
    offset: f64,
    scale: f64,
    screened_bound: f64,
) -> Reference {
    let start = Instant::now();
    let tolerance = 1e-12f64.min(1e-17f64.max(1e-3 * screened_bound));
    let max_nodes = 100000.max(2 * coefficients.len());
    let mut heap = BinaryHeap::new();
    let mut best = f64::INFINITY;
    let mut serial = 0;
    for c in coefficients {
        let net = convert(c, p);
        best = best.min(upper(&net, p));
        heap.push(Node {
            lower: lower(&net, p),
            serial,
            net,
            depth: [0, 0],
        });
        serial += 1;
    }
    let mut status = "converged";
    loop {
        while heap.peek().is_some_and(|v| v.lower >= best) {
            heap.pop();
        }
        let Some(node) = heap.peek() else { break };
        if best - node.lower <= tolerance {
            break;
        }
        if serial + 2 > max_nodes {
            status = "unresolved_node_cap";
            break;
        }
        if start.elapsed().as_secs_f64() > 120.0 {
            status = "unresolved_time_cap";
            break;
        }
        let node = heap.pop().unwrap();
        let mut variation = [0.0f64; 2];
        for axis in 0..2 {
            for i in 0..=p {
                for j in 0..=p {
                    if (axis == 0 && i == p) || (axis == 1 && j == p) {
                        continue;
                    }
                    let k = i * 6 + j;
                    let next = k + if axis == 0 { 6 } else { 1 };
                    let a = (node.net.lo[k] + node.net.hi[k]) / 2.0;
                    let b = (node.net.lo[next] + node.net.hi[next]) / 2.0;
                    variation[axis] = variation[axis].max((a - b).abs());
                }
            }
        }
        let axis = if variation[0].max(variation[1]) > 0.0 {
            usize::from(variation[1] > variation[0])
        } else {
            usize::from(node.depth[1] < node.depth[0])
        };
        let mut depth = node.depth;
        depth[axis] += 1;
        for net in split(&node.net, p, axis) {
            best = best.min(upper(&net, p));
            let lo = lower(&net, p);
            if lo < best {
                heap.push(Node {
                    lower: lo,
                    serial,
                    net,
                    depth,
                });
            }
            serial += 1;
        }
    }
    let lo = heap.peek().map_or(best, |v| v.lower.min(best));
    let (mf_lo, mf_hi) = source::minimum();
    let low = Q::float(offset)
        .add(&Q::float(scale).mul(&Q::float(lo)))
        .sub(&mf_hi);
    let high = Q::float(offset)
        .add(&Q::float(scale).mul(&Q::float(best)))
        .sub(&mf_lo);
    let midpoint = low.add(&high).div(&Q::int(2)).abs().nearest();
    Reference {
        error: Interval::new(low.lower(), high.upper()),
        midpoint,
        status,
        nodes: serial,
    }
}
