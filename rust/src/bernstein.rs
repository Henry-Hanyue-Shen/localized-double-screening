//! Tensor Bernstein conversion and midpoint subdivision, Online Resource 1 formulas.
use crate::{
    interval::{dot_bound, down, gamma, up, Interval, EPS, TINY},
    rational::Rational as Q,
    recovery::choose,
};
/// Coefficient centers and radii, stored with stride six in both tensor axes.
#[derive(Clone, Debug)]
pub struct Net {
    /// Tensor Bernstein coefficient centers, arithmetic contract.
    pub c: [f64; 36],
    /// Outward coefficient radii, arithmetic contract.
    pub r: [f64; 36],
}
/// Fixed Bernstein conversion and halving maps, the midpoint subdivision formula in Online Resource 1.
pub struct Maps {
    degree: usize,
    power: Matrix,
    left: Matrix,
    right: Matrix,
}
struct Matrix {
    a: [f64; 36],
    ulp: [f64; 36],
    err: [f64; 36],
}
impl Matrix {
    fn new(m: usize, f: impl Fn(usize, usize) -> Q) -> Self {
        let mut a = [0.0; 36];
        let mut ulp = [0.0; 36];
        let mut err = [0.0; 36];
        for i in 0..=m {
            for j in 0..=m {
                let k = i * 6 + j;
                (a[k], err[k]) = f(i, j).center_radius();
                ulp[k] = (up(a[k]) - a[k]).abs().max((a[k] - down(a[k])).abs());
            }
        }
        Self { a, ulp, err }
    }
}
impl Maps {
    /// Build the exact rational conversion and dyadic halving matrices.
    pub fn new(m: usize) -> Self {
        Self {
            degree: m,
            power: Matrix::new(m, |j, k| {
                if k <= j {
                    Q::ratio(choose(j, k), choose(m, k))
                } else {
                    Q::int(0)
                }
            }),
            left: Matrix::new(m, |j, k| {
                if k <= j {
                    Q::ratio(choose(j, k), 1 << j)
                } else {
                    Q::int(0)
                }
            }),
            right: Matrix::new(m, |j, k| {
                if k >= j {
                    Q::ratio(choose(m - j, m - k), 1 << (m - j))
                } else {
                    Q::int(0)
                }
            }),
        }
    }
    fn map(&self, net: &Net, a: &Matrix, axis: usize, exact: bool) -> Net {
        let m = self.degree;
        let k = m + 1;
        let mut out = Net {
            c: [0.0; 36],
            r: [0.0; 36],
        };
        for i in 0..=m {
            for j in 0..=m {
                let mut c = 0.0;
                let mut mag = 0.0;
                let mut rad = 0.0;
                let mut rad2 = 0.0;
                for v in 0..=m {
                    let mi = if axis == 0 { i * 6 + v } else { j * 6 + v };
                    let ni = if axis == 0 { v * 6 + j } else { i * 6 + v };
                    let w = a.a[mi];
                    let x = net.c[ni];
                    let r = net.r[ni];
                    c += w * x;
                    if exact {
                        mag += x.abs() * w.abs();
                        rad += r * up(w.abs() + a.err[mi]);
                        rad2 += x.abs() * a.err[mi];
                    } else {
                        mag += (w.abs() + a.ulp[mi]) * (x.abs() + r);
                        rad += w.abs() * r;
                        rad2 += a.ulp[mi] * (x.abs() + r);
                    }
                }
                let r = if exact {
                    up(up(dot_bound(rad, k) + dot_bound(rad2, k))
                        + up(up(gamma(2 * k) * dot_bound(mag, k)) + 4.0 * k as f64 * TINY))
                } else {
                    up((rad + rad2)
                        + 8.0 * k as f64 * EPS / (1.0 - 8.0 * k as f64 * EPS) * mag
                        + 32.0 * k as f64 * TINY)
                };
                out.c[i * 6 + j] = c;
                out.r[i * 6 + j] = r;
            }
        }
        out
    }
    /// Convert a power net using full-ULP matrix allowances (arithmetic contract).
    pub fn convert(&self, power: Net) -> Net {
        self.map(
            &self.map(&power, &self.power, 0, false),
            &self.power,
            1,
            false,
        )
    }
    /// Convert the fit with exact rational matrix-entry radii (direct-map arithmetic).
    pub fn convert_fit(&self, power: Net) -> Net {
        self.map(
            &self.map(&power, &self.power, 0, true),
            &self.power,
            1,
            true,
        )
    }
    /// Four tensor children, the midpoint subdivision formula in Online Resource 1, ordered LL, LR, RL, RR.
    pub fn split(&self, net: &Net) -> [Net; 4] {
        let l = self.map(net, &self.left, 0, false);
        let r = self.map(net, &self.right, 0, false);
        [
            self.map(&l, &self.left, 1, false),
            self.map(&l, &self.right, 1, false),
            self.map(&r, &self.left, 1, false),
            self.map(&r, &self.right, 1, false),
        ]
    }
    /// Convex-hull range enclosure, the Bernstein range bound in Online Resource 1.
    pub fn range(&self, net: &Net) -> Interval {
        let mut lo = f64::INFINITY;
        let mut hi = f64::NEG_INFINITY;
        for i in 0..=self.degree {
            for j in 0..=self.degree {
                let k = i * 6 + j;
                lo = lo.min(down(net.c[k] - net.r[k]));
                hi = hi.max(up(net.c[k] + net.r[k]));
            }
        }
        Interval::new(lo, hi)
    }
    /// Smallest outward corner value and smallest center value, adaptive B&B test.
    pub fn corners(&self, net: &Net) -> (f64, f64) {
        let mut hi = f64::INFINITY;
        let mut mid = f64::INFINITY;
        for i in [0, self.degree] {
            for j in [0, self.degree] {
                let k = i * 6 + j;
                hi = hi.min(up(net.c[k] + net.r[k]));
                mid = mid.min(net.c[k]);
            }
        }
        (hi, mid)
    }
    /// Range after fixed midpoint subdivision, Section 2, local defect bounds.
    pub fn range_at_depth(&self, net: &Net, depth: usize) -> Interval {
        if depth == 0 {
            return self.range(net);
        }
        let mut lo = f64::INFINITY;
        let mut hi = f64::NEG_INFINITY;
        for child in self.split(net) {
            let r = self.range_at_depth(&child, depth - 1);
            lo = lo.min(r.lo);
            hi = hi.max(r.hi);
        }
        Interval::new(lo, hi)
    }
}
