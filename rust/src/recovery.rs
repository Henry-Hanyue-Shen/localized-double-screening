//! Degree-five Lagrange recovery and Online Resource 1, “Fixed recovery rule”.
use crate::{
    rational::Rational as Q,
    source::{derivative_bounds, Samples},
};
use std::cmp::Ordering;
/// Binomial coefficient used in the Bernstein conversion formula.
pub fn choose(n: usize, k: usize) -> i64 {
    if k > n {
        return 0;
    }
    let mut r = 1;
    for j in 0..k {
        r = r * (n - j) as i64 / (j + 1) as i64;
    }
    r
}
/// Exact coefficients of the nodal product, Online Resource 1, “Setting, Bernstein form and algorithm”.
pub fn product(nodes: &[Q]) -> Vec<Q> {
    let mut p = vec![Q::int(1)];
    for x in nodes {
        let mut q = vec![Q::int(0); p.len() + 1];
        for (i, c) in p.iter().enumerate() {
            q[i] = q[i].sub(&x.mul(c));
            q[i + 1] = q[i + 1].add(c);
        }
        p = q;
    }
    p
}
/// Exact univariate power-to-Bernstein conversion, the Bernstein conversion formula in Online Resource 1.
pub fn exact_bernstein(power: &[Q]) -> Vec<Q> {
    let m = power.len() - 1;
    (0..=m)
        .map(|j| {
            (0..=j).fold(Q::int(0), |s, k| {
                s.add(&power[k].mul(&Q::ratio(choose(j, k), choose(m, k))))
            })
        })
        .collect()
}
/// Six-node recovery map and its raw-grid start, “Fixed recovery rule”.
pub fn map(n: usize, cell: usize) -> (usize, Vec<Q>) {
    let start = (2 * cell).saturating_sub(1).min(2 * n - 5);
    let nodes: Vec<_> = (start..start + 6)
        .map(|j| Q::ratio(j as i64, 2).sub(&Q::int(cell as i64)))
        .collect();
    let mut a = vec![Q::int(0); 36];
    for j in 0..6 {
        let other: Vec<_> = (0..6)
            .filter(|&k| k != j)
            .map(|k| nodes[k].clone())
            .collect();
        let den = other.iter().fold(Q::int(1), |s, x| s.mul(&nodes[j].sub(x)));
        for (k, v) in product(&other).iter().enumerate() {
            a[k * 6 + j] = v.div(&den);
        }
    }
    (start, a)
}
/// Exact nodal-product and operator-norm constants, Online Resource 1, “Fixed recovery rule”.
pub fn constants(n: usize, cell: usize) -> (Q, Q) {
    let (start, a) = map(n, cell);
    let nodes: Vec<_> = (start..start + 6)
        .map(|j| Q::ratio(j as i64, 2).sub(&Q::int(cell as i64)))
        .collect();
    let alpha = exact_bernstein(&product(&nodes))
        .iter()
        .map(Q::abs)
        .max_by(Q::cmp)
        .unwrap()
        .div(&Q::int(720));
    let lambda = (0..6).fold(Q::int(0), |s, j| {
        let p: Vec<_> = (0..6).map(|k| a[k * 6 + j].clone()).collect();
        s.add(
            &exact_bernstein(&p)
                .iter()
                .map(Q::abs)
                .max_by(Q::cmp)
                .unwrap(),
        )
    });
    (alpha, lambda)
}
/// Per-cell normalized recovery bounds, including upper-observation uncertainty.
pub fn bounds(samples: &Samples) -> Vec<f64> {
    let n = samples.n;
    let [mx, my] = derivative_bounds();
    let types = [constants(n, 0), constants(n, 1), constants(n, n - 1)];
    let mut values = [[0.0; 3]; 3];
    for i in 0..3 {
        for j in 0..3 {
            let (ax, lx) = &types[i];
            let (ay, ly) = &types[j];
            let x = mx.mul(ax).div(&Q::int(n as i64).pow(6));
            let y = my.mul(ay).div(&Q::int(n as i64).pow(6));
            let a = x.add(&lx.mul(&y));
            let b = y.add(&ly.mul(&x));
            let interp = if a.cmp(&b) == Ordering::Less { a } else { b };
            let data = lx.mul(ly).add(&Q::int(1)).mul(&Q::float(samples.delta));
            values[i][j] = interp.add(&data).div(&Q::float(samples.scale)).upper();
        }
    }
    let kind = |i| {
        if i == 0 {
            0
        } else if i == n - 1 {
            2
        } else {
            1
        }
    };
    (0..n * n)
        .map(|i| values[kind(i / n)][kind(i % n)])
        .collect()
}
