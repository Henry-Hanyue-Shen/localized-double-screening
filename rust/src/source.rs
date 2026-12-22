//! Eighteen-mode Cahn–Hilliard field, Online Resource 1, “The linearized Cahn–Hilliard target”.
use crate::{
    interval::{up, Interval},
    parallel,
    rational::Rational as Q,
};
use std::{cmp::Ordering, collections::HashMap, sync::OnceLock};

/// Exact integer mode vectors and weights in hundredths, Table of modal spectrum.
pub const MODES: [(i64, i64, i64); 18] = [
    (1, 0, 80),
    (0, 1, 70),
    (3, 3, 65),
    (3, -3, 55),
    (4, 1, 80),
    (1, 4, 70),
    (4, -1, 50),
    (1, -4, 40),
    (2, 4, 60),
    (4, 2, 45),
    (5, 0, 35),
    (0, 5, 30),
    (5, 3, 25),
    (3, 5, 20),
    (6, -2, 20),
    (2, 6, 18),
    (7, 1, 20),
    (1, 7, 15),
];
#[derive(Clone)]
struct ExactInterval {
    lo: Q,
    hi: Q,
}
impl ExactInterval {
    fn point(v: Q) -> Self {
        Self {
            lo: v.clone(),
            hi: v,
        }
    }
    fn rounded(self, bits: usize) -> Self {
        Self {
            lo: self.lo.dyadic(bits, false),
            hi: self.hi.dyadic(bits, true),
        }
    }
    fn add(&self, b: &Self) -> Self {
        Self {
            lo: self.lo.add(&b.lo),
            hi: self.hi.add(&b.hi),
        }
    }
    fn sub(&self, b: &Self) -> Self {
        Self {
            lo: self.lo.sub(&b.hi),
            hi: self.hi.sub(&b.lo),
        }
    }
    fn mul(&self, b: &Self) -> Self {
        let v = [
            self.lo.mul(&b.lo),
            self.lo.mul(&b.hi),
            self.hi.mul(&b.lo),
            self.hi.mul(&b.hi),
        ];
        Self {
            lo: v.iter().min_by(|a, b| a.cmp(b)).unwrap().clone(),
            hi: v.iter().max_by(|a, b| a.cmp(b)).unwrap().clone(),
        }
    }
    fn div(&self, d: i64) -> Self {
        Self {
            lo: self.lo.div(&Q::int(d)),
            hi: self.hi.div(&Q::int(d)),
        }
    }
    fn floats(&self) -> Interval {
        Interval::new(self.lo.lower(), self.hi.upper())
    }
}
fn pi_precise() -> &'static ExactInterval {
    static PI: OnceLock<ExactInterval> = OnceLock::new();
    PI.get_or_init(|| {
        let atan = |d: i64| {
            let mut s = Q::int(0);
            let mut power = Q::int(d);
            for k in 0..120 {
                let t = Q::int(if k % 2 == 0 { 1 } else { -1 }).div(&power.mul(&Q::int(2 * k + 1)));
                s = s.add(&t);
                power = power.mul(&Q::int(d * d));
            }
            let last = Q::int(1).div(&power.mul(&Q::int(241)));
            ExactInterval {
                lo: s.clone(),
                hi: s.add(&last),
            }
        };
        atan(5)
            .mul(&ExactInterval::point(Q::int(16)))
            .sub(&atan(239).mul(&ExactInterval::point(Q::int(4))))
            .rounded(224)
    })
}
/// Rational outward pi bounds at 160 bits, Online Resource 1, “Recovery and source arithmetic”.
pub fn pi_bounds() -> (Q, Q) {
    let p = pi_precise().clone().rounded(160);
    (p.lo, p.hi)
}
fn factorial(n: i64) -> Q {
    (1..=n).fold(Q::int(1), |a, b| a.mul(&Q::int(b)))
}
fn cosine(t: Q) -> Interval {
    let t = t.sub(&Q::int(t.add(&Q::ratio(1, 2)).floor()));
    let a = pi_precise()
        .mul(&ExactInterval::point(t.mul(&Q::int(2))))
        .rounded(160);
    let mut sq = a.mul(&a).rounded(160);
    if a.lo.cmp(&Q::int(0)) != Ordering::Greater && a.hi.cmp(&Q::int(0)) != Ordering::Less {
        sq.lo = Q::int(0);
    }
    let mut term = ExactInterval::point(Q::int(1));
    let mut sum = term.clone();
    for k in 1..30 {
        term = term
            .mul(&sq)
            .rounded(160)
            .div((2 * k - 1) * (2 * k))
            .rounded(160);
        sum = if k % 2 == 1 {
            sum.sub(&term)
        } else {
            sum.add(&term)
        };
    }
    static TAIL: OnceLock<Q> = OnceLock::new();
    let tail = TAIL.get_or_init(|| Q::int(4).pow(60).div(&factorial(60)).dyadic(160, true));
    ExactInterval {
        lo: sum.lo.sub(tail),
        hi: sum.hi.add(tail),
    }
    .floats()
}
fn exponential(mut a: Q) -> ExactInterval {
    let mut count = 0;
    while a.abs().cmp(&Q::int(1)) == Ordering::Greater {
        a = a.div(&Q::int(2));
        count += 1;
    }
    let x = ExactInterval::point(a).rounded(160);
    let mut term = ExactInterval::point(Q::int(1));
    let mut out = term.clone();
    for j in 1..100 {
        term = term.mul(&x).rounded(160).div(j).rounded(160);
        out = out.add(&term);
    }
    let tail = Q::int(8)
        .mul(&Q::int(2).pow(100))
        .div(&factorial(100))
        .dyadic(160, true);
    out.lo = out.lo.sub(&tail);
    out.hi = out.hi.add(&tail);
    for _ in 0..count {
        out = out.mul(&out).rounded(160);
    }
    out
}
fn coefficients() -> &'static Vec<ExactInterval> {
    static COEFF: OnceLock<Vec<ExactInterval>> = OnceLock::new();
    COEFF.get_or_init(|| {
        MODES
            .iter()
            .map(|&(m, n, w)| {
                let k = m * m + n * n;
                exponential(Q::ratio(3 * k * (40 - k), 1000))
                    .mul(&ExactInterval::point(Q::ratio(w, 100000)))
                    .rounded(160)
            })
            .collect()
    })
}
/// Exact rational upper sixth-derivative bounds, Online Resource 1, “Uniform pure sixth-derivative bounds”.
pub fn derivative_bounds() -> [Q; 2] {
    let (_, pi) = pi_bounds();
    std::array::from_fn(|a| {
        MODES
            .iter()
            .zip(coefficients())
            .fold(Q::int(0), |s, (&(m, n, _), b)| {
                s.add(
                    &b.hi.mul(
                        &pi.mul(&Q::int(2 * if a == 0 { m.abs() } else { n.abs() }))
                            .pow(6),
                    ),
                )
            })
    })
}
/// Independent global source minimum at z_star, Online Resource 1, “Analytic geometry on the complete observation rectangle”.
pub fn minimum() -> (Q, Q) {
    let s = coefficients()
        .iter()
        .fold(ExactInterval::point(Q::ratio(1, 2)), |s, b| s.sub(b))
        .rounded(160);
    (s.lo, s.hi)
}
fn gcd(mut a: i64, mut b: i64) -> i64 {
    while b != 0 {
        let r = a % b;
        a = b;
        b = r;
    }
    a.abs()
}
fn turn_key(num: i64, den: i64) -> (i64, i64) {
    let v = num.rem_euclid(den);
    let v = v.min(den - v);
    let g = gcd(v, den);
    (v / g, den / g)
}
/// Outward half-grid samples and their common normalization (source interface).
pub struct Samples {
    /// Number of macro cells per axis, Numerical example.
    pub n: usize,
    /// Upper observations in row-major half-grid order, source interface.
    pub raw: Vec<f64>,
    /// Maximum upper-minus-lower sample enclosure, source interface.
    pub delta: f64,
    /// Minimum upper observation used as offset, arithmetic contract.
    pub offset: f64,
    /// Upper-observation range used as positive scale, arithmetic contract.
    pub scale: f64,
    /// Sampled midpoint range, the numerical field range in the tables.
    pub field_range: f64,
}
/// Evaluate the field with 160-bit Taylor bounds and outward binary64 arrays.
pub fn sample(n: usize) -> Samples {
    assert!(n >= 3);
    let m = 2 * n;
    let side = m + 1;
    let freqs = [-4, -3, -2, -1, 0, 1, 2, 3, 4, 5, 6, 7];
    let mut keys = Vec::new();
    let mut lookup = HashMap::new();
    let mut ids = Vec::new();
    for (sn, sd) in [(2, 5), (3, 7)] {
        for f in freqs {
            for sine in 0..2 {
                for j in 0..=m {
                    let key = turn_key(
                        4 * f * (j as i64 * sd - sn * m as i64) - sine * m as i64 * sd,
                        4 * m as i64 * sd,
                    );
                    let id = *lookup.entry(key).or_insert_with(|| {
                        let id = keys.len();
                        keys.push(key);
                        id
                    });
                    ids.push(id);
                }
            }
        }
    }
    // Initialize shared constants before worker launch.
    let bs: Vec<_> = coefficients().iter().map(ExactInterval::floats).collect();
    let _ = pi_precise();
    let values = parallel::map(keys.len(), |k| cosine(Q::ratio(keys[k].0, keys[k].1)));
    let table = |axis: usize, f: i64, sine: usize, j: usize| {
        let f = freqs.iter().position(|&x| x == f).unwrap();
        values[ids[((axis * freqs.len() + f) * 2 + sine) * side + j]]
    };
    let rows = parallel::map(side, |i| {
        let mut v = Vec::with_capacity(side);
        for j in 0..side {
            let mut sum = Interval::new(0.0, 0.0);
            for (k, &(mx, my, _)) in MODES.iter().enumerate() {
                let phase = table(0, mx, 0, i)
                    .mul(table(1, my, 0, j))
                    .sub(table(0, mx, 1, i).mul(table(1, my, 1, j)));
                sum = sum.add(bs[k].mul(phase));
            }
            v.push(Interval::new(0.5, 0.5).sub(sum));
        }
        v
    });
    let all: Vec<_> = rows.into_iter().flatten().collect();
    let raw: Vec<_> = all.iter().map(|v| v.hi).collect();
    let delta = all.iter().map(|v| up(v.hi - v.lo)).fold(0.0, f64::max);
    let offset = raw.iter().copied().fold(f64::INFINITY, f64::min);
    let scale = raw.iter().copied().fold(f64::NEG_INFINITY, f64::max) - offset;
    let mid_min = all
        .iter()
        .map(|v| (v.lo + v.hi) * 0.5)
        .fold(f64::INFINITY, f64::min);
    let mid_max = all
        .iter()
        .map(|v| (v.lo + v.hi) * 0.5)
        .fold(f64::NEG_INFINITY, f64::max);
    Samples {
        n,
        raw,
        delta,
        offset,
        scale,
        field_range: mid_max - mid_min,
    }
}
impl Samples {
    /// Normalize midpoint observations and their outward radii (arithmetic contract).
    pub fn normalized(&self) -> (Vec<f64>, Vec<f64>) {
        let c: Vec<_> = self
            .raw
            .iter()
            .map(|&v| (v - self.offset) / self.scale)
            .collect();
        let r = self
            .raw
            .iter()
            .zip(&c)
            .map(|(&v, &y)| {
                up(
                    8.0 * f64::EPSILON * (v.abs() + self.offset.abs()) / self.scale
                        + 8.0 * f64::EPSILON * y.abs(),
                )
            })
            .collect();
        (c, r)
    }
}
/// Positive fourth-derivative sum S at the minimizer, Online Resource 1, the leading screened endpoint formula.
pub fn fourth_sum() -> f64 {
    let (lo, hi) = pi_bounds();
    let pi = lo.add(&hi).div(&Q::int(2));
    MODES
        .iter()
        .zip(coefficients())
        .fold(Q::int(0), |s, (&(m, n, _), b)| {
            s.add(
                &b.lo
                    .add(&b.hi)
                    .div(&Q::int(2))
                    .mul(&pi.mul(&Q::int(2)).pow(4))
                    .mul(&Q::int(m.pow(4) + n.pow(4))),
            )
        })
        .nearest()
}
