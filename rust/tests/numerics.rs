use localized_double_screening::{
    bernstein::{Maps, Net},
    fit, hand,
    interval::Interval,
    rational::Rational as Q,
    reference, source,
};
#[test]
fn spline_reproduces_each_supported_degree_at_boundaries() {
    for p in [2, 3] {
        let n = 8;
        let maps = fit::stencils(n, p);
        for (i, s) in maps.iter().enumerate() {
            for degree in 0..=p {
                for a in 0..=p {
                    let value = (0..s.width)
                        .map(|j| {
                            s.f[a * s.width + j]
                                * ((s.start + j) as f64 / 2.0 - i as f64).powi(degree as i32)
                        })
                        .sum::<f64>();
                    let exact = f64::from(a == degree);
                    assert!(
                        (value - exact).abs() < 2e-12,
                        "p={p} cell={i} monomial={degree} coefficient={a}: {value}"
                    );
                }
            }
        }
    }
}
#[test]
fn subdivision_encloses_the_quadratic_bowl() {
    let mut power = Net {
        c: [0.0; 36],
        r: [0.0; 36],
    };
    power.c[0] = 0.58;
    power.c[6] = -0.6;
    power.c[12] = 1.0;
    power.c[1] = -1.4;
    power.c[2] = 1.0;
    let maps = Maps::new(2);
    let net = maps.convert(power);
    let bound = maps.range_at_depth(&net, 2);
    for i in 0..101 {
        for j in 0..101 {
            let x = i as f64 / 100.0;
            let y = j as f64 / 100.0;
            let v = (x - 0.3).powi(2) + (y - 0.7).powi(2);
            assert!(bound.lo <= v && v <= bound.hi);
        }
    }
    assert!(bound.width() < maps.range(&net).width());
}
#[test]
fn reference_brackets_a_known_quadratic_minimum() {
    let mut power = [0.0; 36];
    power[0] = 0.58;
    power[6] = -0.6;
    power[12] = 1.0;
    power[1] = -1.4;
    power[2] = 1.0;
    let r = reference::compute(&[power], 2, 0.0, 1.0, 1.0);
    let exact = Q::float(power[0])
        .sub(&Q::float(power[6]).pow(2).div(&Q::int(4)))
        .sub(&Q::float(power[1]).pow(2).div(&Q::int(4)));
    let (lo, hi) = source::minimum();
    let e = Interval::new(exact.sub(&hi).lower(), exact.sub(&lo).upper());
    assert!(r.error.lo <= e.lo && r.error.hi >= e.hi);
    assert!(r.error.width() < 1.1e-12);
    assert_eq!(r.status, "converged");
}
#[test]
fn hand_example_signed_and_level_zero_intervals() {
    let n = hand::numbers();
    for (k, v) in [
        ("B2.lower", -16.0),
        ("B2.upper", 88.0),
        ("DS.lower", -4.0),
        ("DS.upper", 64.0),
        ("DS0.lower", -4.0),
        ("DS0.upper", 40.0),
        ("error", 5.0),
    ] {
        assert_eq!(n[&format!("hand.{k}")], v);
    }
    assert_eq!(n["hand.active_fit"], 2.0);
    assert_eq!(n["hand.active_source"], 4.0);
}
