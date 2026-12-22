use localized_double_screening::{interval, rational::Rational as Q, recovery};
#[test]
fn exact_binary_and_rational_rounding() {
    for x in [
        0.0,
        1.0,
        -1.25,
        1e-30,
        1e30,
        f64::MIN_POSITIVE,
        f64::from_bits(1),
    ] {
        assert_eq!(Q::float(x).nearest(), x);
    }
    let third = Q::ratio(1, 3);
    assert!(Q::float(third.lower()).cmp(&third).is_le());
    assert!(Q::float(third.upper()).cmp(&third).is_ge());
    assert_eq!(third.add(&third).add(&third), Q::int(1));
    assert_eq!(Q::ratio(-7, 3).floor(), -3);
    assert_eq!(interval::up(0.0).to_bits(), 1);
}
#[test]
fn recovery_reproduces_polynomials() {
    for cell in [0, 1, 15] {
        let (start, a) = recovery::map(16, cell);
        for degree in 0..6 {
            for k in 0..6 {
                let v = (0..6).fold(Q::int(0), |s, j| {
                    s.add(
                        &a[k * 6 + j]
                            .mul(&Q::ratio((start + j) as i64 - 2 * cell as i64, 2).pow(degree)),
                    )
                });
                assert_eq!(v, Q::int(i64::from(k == degree)));
            }
        }
    }
    let (a, l) = recovery::constants(16, 0);
    assert_eq!(a, Q::ratio(1, 1152));
    assert_eq!(l, Q::ratio(1037, 150));
    let (a, l) = recovery::constants(16, 1);
    assert_eq!(a, Q::ratio(17, 86400));
    assert_eq!(l, Q::ratio(1151, 300));
}
