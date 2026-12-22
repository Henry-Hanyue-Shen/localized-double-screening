//! Exact hand-worked example, main text and Online Resource 1, “Hand-worked example with full arithmetic”.
use crate::rational::Rational as Q;
use std::collections::BTreeMap;
/// Every scalar in the worked interpolation, screening, and subdivision example.
pub fn numbers() -> BTreeMap<String, f64> {
    let mut out = BTreeMap::new();
    let mut put = |key: String, v: Q| {
        out.insert(format!("hand.{key}"), v.nearest());
    };
    let f = |x: &Q| {
        x.mul(&Q::int(20))
            .sub(&Q::int(7))
            .pow(2)
            .mul(&Q::int(1).add(&x.mul(&Q::int(10))))
    };
    let n = 5;
    let h = Q::ratio(1, 5);
    let m3 = Q::int(24000);
    let eps = m3.div(&Q::int(6)).mul(&h.pow(3)).mul(&Q::ratio(1, 8));
    let y: Vec<_> = (0..11).map(|j| f(&Q::ratio(j, 10))).collect();
    for j in 0..11 {
        put(format!("j{j}"), Q::int(j as i64));
        put(format!("x{j}"), Q::ratio(j as i64, 10));
        put(format!("y{j}"), y[j].clone());
    }
    for (k, v) in [
        ("n", Q::int(n)),
        ("h", h),
        ("M3", m3),
        ("epsilon", eps.clone()),
        ("nodal_bound", Q::ratio(1, 8)),
        ("x_fit", Q::ratio(2, 5)),
        ("x_source", Q::ratio(7, 20)),
        ("x_sample", Q::ratio(3, 10)),
    ] {
        put(k.into(), v);
    }
    let up = y.iter().step_by(2).min_by(|a, b| a.cmp(b)).unwrap().clone();
    let uf = y.iter().min_by(|a, b| a.cmp(b)).unwrap().clone();
    put("U_P".into(), up.clone());
    put("U_f".into(), uf.clone());
    let mut b2lo = Q::int(100000);
    let mut b2hi = Q::int(-100000);
    let mut dslo = b2lo.clone();
    let mut dshi = b2hi.clone();
    let mut levelhi = b2hi.clone();
    let mut ap = 0;
    let mut af = 0;
    let mut af0 = 0;
    fn split(b: &[Q]) -> [Vec<Q>; 2] {
        let mut work = b.to_vec();
        let mut left = Vec::new();
        let mut right = Vec::new();
        while !work.is_empty() {
            left.push(work[0].clone());
            right.push(work.last().unwrap().clone());
            work = work
                .windows(2)
                .map(|w| w[0].add(&w[1]).div(&Q::int(2)))
                .collect();
        }
        right.reverse();
        [left, right]
    }
    for i in 0..5 {
        let (yl, ym, yr) = (&y[2 * i], &y[2 * i + 1], &y[2 * i + 2]);
        let c = yl
            .mul(&Q::int(2))
            .sub(&ym.mul(&Q::int(4)))
            .add(&yr.mul(&Q::int(2)));
        let r = c.abs().mul(&Q::int(2)).add(&eps);
        let l = if yl.cmp(yr).is_le() {
            yl.clone()
        } else {
            yr.clone()
        };
        let lmr = l.sub(&r);
        let inp = l.cmp(&up).is_le();
        let inf = lmr.cmp(&uf).is_le();
        ap += usize::from(inp);
        af += usize::from(inf);
        let b0 = vec![Q::int(0), c.div(&Q::int(2)), Q::int(0)];
        let b1 = split(&b0);
        let b2: Vec<_> = b1.iter().flat_map(|v| split(v)).collect();
        let lo = b2.iter().flatten().min_by(|a, b| a.cmp(b)).unwrap().clone();
        let hi = b2.iter().flatten().max_by(|a, b| a.cmp(b)).unwrap().clone();
        let a = lo.sub(&eps);
        let b = hi.add(&eps);
        let a0 = b0.iter().min_by(|a, b| a.cmp(b)).unwrap().sub(&eps);
        let upper0 = b0.iter().max_by(|a, b| a.cmp(b)).unwrap().add(&eps);
        let lm0 = l.sub(&upper0);
        let inf0 = lm0.cmp(&uf).is_le();
        af0 += usize::from(inf0);
        for (key, v) in [
            ("twice_yl", yl.mul(&Q::int(2))),
            ("four_ym", ym.mul(&Q::int(4))),
            ("twice_yr", yr.mul(&Q::int(2))),
            ("twice_abs_c", c.abs().mul(&Q::int(2))),
            ("yl", yl.clone()),
            ("ym", ym.clone()),
            ("yr", yr.clone()),
            ("c", c.clone()),
            ("R", r),
            ("L", l),
            ("L_minus_R", lmr),
            ("in_P", Q::int(inp.into())),
            ("in_f", Q::int(inf.into())),
            ("quarter_c", c.div(&Q::int(4))),
            ("lo", lo),
            ("hi", hi),
            ("a0", a0),
            ("b0", upper0.clone()),
            ("a", a.clone()),
            ("b", b.clone()),
            ("gamma0", upper0),
            ("L_minus_gamma0", lm0),
            ("in_f0", Q::int(inf0.into())),
        ] {
            put(format!("cell{}.{}", i + 1, key), v);
        }
        let fit = [yl.clone(), yr.sub(yl), Q::int(0)];
        let rec = [
            yl.clone(),
            yl.mul(&Q::int(-3)).add(&ym.mul(&Q::int(4))).sub(yr),
            c.clone(),
        ];
        for k in 0..3 {
            put(format!("cell{}.fit{k}", i + 1), fit[k].clone());
            put(format!("cell{}.recovery{k}", i + 1), rec[k].clone());
            put(format!("cell{}.defect{k}", i + 1), fit[k].sub(&rec[k]));
            put(format!("cell{}.level0.{k}", i + 1), b0[k].clone());
        }
        for (level, nets) in [(1, b1.to_vec()), (2, b2)] {
            for (j, v) in nets.iter().flatten().enumerate() {
                put(format!("cell{}.level{level}.{j}", i + 1), v.clone());
            }
        }
        if a.cmp(&b2lo).is_lt() {
            b2lo = a.clone();
        }
        if b.cmp(&b2hi).is_gt() {
            b2hi = b.clone();
        }
        if inp && a.cmp(&dslo).is_lt() {
            dslo = a;
        }
        if inf && b.cmp(&dshi).is_gt() {
            dshi = b.clone();
        }
        if inf0 && b.cmp(&levelhi).is_gt() {
            levelhi = b;
        }
    }
    let w2 = b2hi.sub(&b2lo);
    let wd = dshi.sub(&dslo);
    let reduction = Q::int(1).sub(&wd.div(&w2));
    for (key, v) in [
        ("active_fit", Q::int(ap as i64)),
        ("active_source", Q::int(af as i64)),
        ("active_source0", Q::int(af0 as i64)),
        ("B2.lower", b2lo),
        ("B2.upper", b2hi.clone()),
        ("B2.width", w2),
        ("B2.B", b2hi),
        ("DS.lower", dslo.clone()),
        ("DS.upper", dshi.clone()),
        ("DS.width", wd),
        ("DS.B", dshi),
        ("DS0.lower", dslo.clone()),
        ("DS0.upper", levelhi.clone()),
        ("DS0.width", levelhi.sub(&dslo)),
        ("m_P", up.clone()),
        ("m_f", f(&Q::ratio(7, 20))),
        ("error", up),
        ("reduction", reduction.clone()),
        ("reduction_percent", reduction.mul(&Q::int(100))),
    ] {
        put(key.into(), v);
    }
    for (k, v) in [49, 210, -2400, 4000].into_iter().enumerate() {
        put(format!("source_power{k}"), Q::int(v));
    }
    out
}
/// Print the complete hand-example arithmetic for comparison with the supplement.
pub fn print() {
    for (k, v) in numbers() {
        println!("{k} = {v:.15}");
    }
}
