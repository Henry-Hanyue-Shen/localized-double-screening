//! Sampled-dual spline rule and direct (I-J) map, Online Resource 1, “The implemented fitting and prediction maps”.
use crate::{
    interval::{dot_bound, gamma, up, TINY},
    parallel,
    rational::Rational as Q,
    recovery::{self, choose},
};
use std::collections::HashMap;
/// One univariate spline/recovery stencil in cell coordinates, sampled-dual rule.
#[derive(Clone)]
pub struct Stencil {
    /// First raw half-grid index in this stencil.
    pub start: usize,
    /// Number of raw nodes in this stencil.
    pub width: usize,
    /// Spline power map, row-major (power, sample).
    pub f: Vec<f64>,
    /// Outward reconstruction allowance for the spline map.
    pub radius: Vec<f64>,
    /// Exact degree-five recovery map in the same stencil.
    pub h: Vec<Q>,
    /// Upward absolute row sums for the tensor execution allowance.
    pub row_norm: Vec<f64>,
}
fn multiply(a: &[f64], b: &[f64], rows: usize, inner: usize, cols: usize) -> Vec<f64> {
    let mut out = vec![0.0; rows * cols];
    for i in 0..rows {
        for j in 0..cols {
            for k in 0..inner {
                out[i * cols + j] += a[i * inner + k] * b[k * cols + j];
            }
        }
    }
    out
}
fn solve(mut a: Vec<f64>, mut b: Vec<f64>, n: usize, cols: usize) -> Vec<f64> {
    for k in 0..n {
        let pivot = (k..n)
            .max_by(|&i, &j| a[i * n + k].abs().total_cmp(&a[j * n + k].abs()))
            .unwrap();
        assert!(a[pivot * n + k] != 0.0);
        for j in 0..n {
            a.swap(k * n + j, pivot * n + j);
        }
        for j in 0..cols {
            b.swap(k * cols + j, pivot * cols + j);
        }
        for i in k + 1..n {
            a[i * n + k] /= a[k * n + k];
            for j in k + 1..n {
                a[i * n + j] -= a[i * n + k] * a[k * n + j];
            }
        }
    }
    for k in 0..n {
        for i in k + 1..n {
            for j in 0..cols {
                b[i * cols + j] -= a[i * n + k] * b[k * cols + j];
            }
        }
    }
    for k in (0..n).rev() {
        for j in 0..cols {
            b[k * cols + j] /= a[k * n + k];
        }
        for i in 0..k {
            for j in 0..cols {
                b[i * cols + j] -= a[i * n + k] * b[k * cols + j];
            }
        }
    }
    b
}
fn basis(knots: &[f64], p: usize, x: f64) -> Vec<f64> {
    let mut b: Vec<f64> = knots
        .windows(2)
        .map(|k| if x >= k[0] && x < k[1] { 1.0 } else { 0.0 })
        .collect();
    for d in 1..=p {
        let count = knots.len() - d - 1;
        let mut v = vec![0.0; count];
        for j in 0..count {
            let l = knots[j + d] - knots[j];
            let r = knots[j + d + 1] - knots[j + 1];
            v[j] = if l == 0.0 {
                0.0
            } else {
                (x - knots[j]) / l * b[j]
            } + if r == 0.0 {
                0.0
            } else {
                (knots[j + d + 1] - x) / r * b[j + 1]
            };
        }
        b = v;
    }
    if x == *knots.last().unwrap() {
        b.fill(0.0);
        *b.last_mut().unwrap() = 1.0;
    }
    b
}
/// Construct floating spline maps with the map-execution allowances of Online Resource 1.
pub fn stencils(n: usize, p: usize) -> Vec<Stencil> {
    assert!(n >= 8 && (p == 2 || p == 3));
    let d = p + 1;
    let mut knots = vec![0.0; d];
    knots.extend((1..n).map(|v| v as f64));
    knots.extend(vec![n as f64; d]);
    let mut cmap = Vec::new();
    for i in 0..n + p {
        let inner = &knots[i + 1..i + p + 1];
        let center = inner.iter().sum::<f64>() / p as f64;
        let first = ((2.0 * center - p as f64 / 2.0 + 0.5).floor() as usize).min(2 * n - p);
        let nodes: Vec<_> = (first..first + d).map(|v| v as f64 / 2.0).collect();
        let scale = nodes.iter().map(|v| (v - center).abs()).fold(1.0, f64::max);
        let mut v = vec![0.0; d * d];
        for j in 0..d {
            let z = (nodes[j] - center) / scale;
            let mut pow = 1.0;
            for k in 0..d {
                v[k * d + j] = pow;
                pow *= z;
            }
        }
        let mut e = vec![0.0; d];
        e[0] = 1.0;
        for (j, &knot) in inner.iter().enumerate() {
            let z = (knot - center) / scale;
            for k in (1..=j + 1).rev() {
                e[k] += z * e[k - 1];
            }
        }
        for (k, x) in e.iter_mut().enumerate() {
            *x /= choose(p, k) as f64;
        }
        cmap.push((first, solve(v, e, d, 1)));
    }
    let t: Vec<_> = (0..d)
        .map(|j| (1.0 - (std::f64::consts::PI * j as f64 / p as f64).cos()) / 2.0)
        .collect();
    let mut v = vec![0.0; d * d];
    let mut identity = vec![0.0; d * d];
    for i in 0..d {
        identity[i * d + i] = 1.0;
        v[i * d] = 1.0;
        for j in 1..d {
            v[i * d + j] = v[i * d + j - 1] * t[i];
        }
    }
    let inv = solve(v, identity, d, d);
    (0..n)
        .map(|cell| {
            let mut bs = Vec::new();
            for &t in &t {
                bs.extend(basis(&knots[cell..cell + 2 * p + 2], p, cell as f64 + t));
            }
            let b = multiply(&inv, &bs, d, d, d);
            let ba = multiply(
                &inv.iter().map(|v| v.abs()).collect::<Vec<_>>(),
                &bs.iter().map(|v| v.abs()).collect::<Vec<_>>(),
                d,
                d,
                d,
            );
            let br: Vec<_> = ba
                .iter()
                .map(|&v| up(up(2.0 * gamma(2 * d) * dot_bound(v, d)) + 8.0 * d as f64 * TINY))
                .collect();
            let fitstart = cmap[cell..cell + d].iter().map(|v| v.0).min().unwrap();
            let fitend = cmap[cell..cell + d].iter().map(|v| v.0 + d).max().unwrap();
            let (hs, h0) = recovery::map(n, cell);
            let start = fitstart.min(hs);
            let end = fitend.max(hs + 6);
            let w = end - start;
            let mut c = vec![0.0; d * w];
            for j in 0..d {
                let (s, vs) = &cmap[cell + j];
                for k in 0..d {
                    c[j * w + s - start + k] = vs[k];
                }
            }
            let f = multiply(&b, &c, d, d, w);
            let ca: Vec<_> = c.iter().map(|v| v.abs()).collect();
            let mag = multiply(&b.iter().map(|v| v.abs()).collect::<Vec<_>>(), &ca, d, d, w);
            let diff = multiply(&br, &ca, d, d, w);
            let radius: Vec<_> = mag
                .iter()
                .zip(diff)
                .map(|(&m, b)| {
                    let m = dot_bound(m, d);
                    let b = dot_bound(b, d);
                    up(
                        up(b + up(up(gamma(2 * (n + p)) * up(m + b)) + up(gamma(2 * d) * m)))
                            + 8.0 * (n + 2 * p + 1) as f64 * TINY,
                    )
                })
                .collect();
            let mut h = vec![Q::int(0); 6 * w];
            for a in 0..6 {
                for j in 0..6 {
                    h[a * w + hs - start + j] = h0[a * 6 + j].clone();
                }
            }
            let row_norm = (0..d)
                .map(|a| {
                    up((0..w)
                        .map(|u| up(f[a * w + u].abs() + radius[a * w + u]))
                        .sum::<f64>()
                        * (1.0 + gamma(2 * w)))
                })
                .collect();
            Stencil {
                start,
                width: w,
                f,
                radius,
                h,
                row_norm,
            }
        })
        .collect()
}
struct Operator {
    k: Vec<f64>,
    kr: Vec<f64>,
    habs: Vec<f64>,
    fp: Vec<f64>,
    fpr: Vec<f64>,
    width: usize,
}
impl Operator {
    fn new(x: &Stencil, y: &Stencil, p: usize) -> Self {
        let d = p + 1;
        let l = x.width * y.width;
        let mut op = Self {
            k: vec![0.0; 36 * l],
            kr: vec![0.0; 36 * l],
            habs: vec![0.0; 36 * l],
            fp: vec![0.0; d * d * l],
            fpr: vec![0.0; d * d * l],
            width: l,
        };
        let fx: Vec<_> = x.f.iter().map(|&v| Q::float(v)).collect();
        let fy: Vec<_> = y.f.iter().map(|&v| Q::float(v)).collect();
        for a in 0..6 {
            for b in 0..6 {
                for u in 0..x.width {
                    for v in 0..y.width {
                        let j = u * y.width + v;
                        let i = (a * 6 + b) * l + j;
                        let h = x.h[a * x.width + u].mul(&y.h[b * y.width + v]);
                        let f = if a <= p && b <= p {
                            fx[a * x.width + u].mul(&fy[b * y.width + v])
                        } else {
                            Q::int(0)
                        };
                        let (k, kr) = f.sub(&h).center_radius();
                        op.k[i] = k;
                        op.kr[i] = kr;
                        let (hc, hr) = h.abs().center_radius();
                        op.habs[i] = if hc == 0.0 && hr == 0.0 {
                            0.0
                        } else {
                            up(hc + hr)
                        };
                        if a <= p && b <= p {
                            let ix = a * x.width + u;
                            let iy = b * y.width + v;
                            let mr =
                                up(up(up(x.f[ix].abs() * y.radius[iy])
                                    + up(x.radius[ix] * y.f[iy].abs()))
                                    + up(x.radius[ix] * y.radius[iy]));
                            let (fc, fr) = f.center_radius();
                            let fi = (a * d + b) * l + j;
                            op.fp[fi] = fc;
                            op.fpr[fi] = up(fr + mr);
                            op.kr[i] = up(kr + mr);
                        }
                    }
                }
            }
        }
        op
    }
}
/// Power coefficients and outward radii of P and (I-J)y, direct-map construction.
#[derive(Clone)]
pub struct Cell {
    /// Spline power coefficient centers, embedded in a 6 by 6 array.
    pub fit: [f64; 36],
    /// Spline coefficient radii, embedded in a 6 by 6 array.
    pub fit_radius: [f64; 36],
    /// Degree-five defect power coefficient centers.
    pub defect: [f64; 36],
    /// Degree-five defect power coefficient radii.
    pub defect_radius: [f64; 36],
}
/// Apply local tensor maps and the dense-execution allowances of Online Resource 1.
pub fn apply(n: usize, p: usize, half: &[f64], hr: &[f64], maps: &[Stencil]) -> Vec<Cell> {
    let mut groups = HashMap::new();
    let mut templates = Vec::new();
    let mut ids = Vec::new();
    for (cell, s) in maps.iter().enumerate() {
        let mut key = vec![
            s.width as u64,
            (2 * cell)
                .saturating_sub(1)
                .min(2 * n - 5)
                .saturating_sub(s.start) as u64,
            if cell == 0 {
                0
            } else if cell == n - 1 {
                2
            } else {
                1
            },
        ];
        key.extend(s.f.iter().chain(&s.radius).map(|v| v.to_bits()));
        ids.push(*groups.entry(key).or_insert_with(|| {
            let id = templates.len();
            templates.push(s);
            id
        }));
    }
    let ng = templates.len();
    let ops = parallel::map(ng * ng, |k| {
        Operator::new(templates[k / ng], templates[k % ng], p)
    });
    let d = p + 1;
    let side = 2 * n + 1;
    let g = gamma(2 * side);
    let exfactor = up(2.0 * g + up(g * g));
    let under = up(2.0 * side as f64 * TINY / (1.0 - 2.0 * side as f64 * f64::EPSILON));
    parallel::map(n * n, |cell| {
        let ix = cell / n;
        let iy = cell % n;
        let x = &maps[ix];
        let y = &maps[iy];
        let op = &ops[ids[ix] * ng + ids[iy]];
        let l = op.width;
        let mut values = Vec::with_capacity(l);
        let mut radii = Vec::with_capacity(l);
        for u in 0..x.width {
            for v in 0..y.width {
                let k = (x.start + u) * side + y.start + v;
                values.push(half[k]);
                radii.push(hr[k]);
            }
        }
        let mut out = Cell {
            fit: [0.0; 36],
            fit_radius: [0.0; 36],
            defect: [0.0; 36],
            defect_radius: [0.0; 36],
        };
        let err = gamma(2 * l);
        for a in 0..6 {
            for b in 0..6 {
                let row = a * 6 + b;
                let mut dc = 0.0;
                let mut dm = 0.0;
                let mut dr = 0.0;
                let mut dh = 0.0;
                for j in 0..l {
                    let k = row * l + j;
                    dc += values[j] * op.k[k];
                    dm += values[j].abs() * op.k[k].abs();
                    dr += values[j].abs() * op.kr[k];
                    dh += radii[j] * op.habs[k];
                }
                let dm = dot_bound(dm, l);
                out.defect[row] = dc;
                out.defect_radius[row] = up(up(dot_bound(dr, l) + dot_bound(dh, l))
                    + up(up(err * dm) + 4.0 * l as f64 * TINY));
                if a <= p && b <= p {
                    let mut fc = 0.0;
                    let mut fm = 0.0;
                    let mut fr = 0.0;
                    for j in 0..l {
                        let k = (a * d + b) * l + j;
                        fc += values[j] * op.fp[k];
                        fm += values[j].abs() * op.fp[k].abs();
                        fr += values[j].abs() * op.fpr[k];
                    }
                    let fm = dot_bound(fm, l);
                    let fr = dot_bound(fr, l);
                    let r = up(fr + up(up(err * fm) + 4.0 * l as f64 * TINY));
                    let ex = up(up(exfactor * up(fm + fr))
                        + up(up(up((1.0 + g) * under) * y.row_norm[b]) + under));
                    out.fit[row] = fc;
                    out.fit_radius[row] = up(r + ex);
                    out.defect_radius[row] = up(out.defect_radius[row] + ex);
                }
            }
        }
        out
    })
}
/// Tensor application of the sampled-dual rule for reference minimum validation.
pub fn fitted_powers(n: usize, p: usize, half: &[f64], maps: &[Stencil]) -> Vec<[f64; 36]> {
    let side = 2 * n + 1;
    let d = p + 1;
    let mut temp = vec![0.0; n * d * side];
    for i in 0..n {
        let s = &maps[i];
        for a in 0..d {
            for j in 0..side {
                let mut v = 0.0;
                for k in 0..s.width {
                    v += half[(s.start + k) * side + j] * s.f[a * s.width + k];
                }
                temp[(i * d + a) * side + j] = v;
            }
        }
    }
    parallel::map(n * n, |k| {
        let i = k / n;
        let j = k % n;
        let s = &maps[j];
        let mut out = [0.0; 36];
        for a in 0..d {
            for b in 0..d {
                for v in 0..s.width {
                    out[a * 6 + b] += temp[(i * d + a) * side + s.start + v] * s.f[b * s.width + v];
                }
            }
        }
        out
    })
}
