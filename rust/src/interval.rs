//! Outward binary64 arithmetic, Online Resource 1, “Outward Bernstein arithmetic and the rounding contract”.
/// Machine epsilon used in the supplement's conservative rounding factors.
pub const EPS: f64 = f64::EPSILON;
/// Smallest normal number used for the supplement's underflow padding.
pub const TINY: f64 = f64::MIN_POSITIVE;
/// Round toward positive infinity by one representable value (arithmetic contract).
#[inline]
pub fn up(x: f64) -> f64 {
    x.next_up()
}
/// Round toward negative infinity by one representable value (arithmetic contract).
#[inline]
pub fn down(x: f64) -> f64 {
    x.next_down()
}
/// Conservative gamma factor of the direct coefficient construction.
pub fn gamma(k: usize) -> f64 {
    let z = k as f64 * EPS;
    assert!(z < 1.0);
    up(z / (1.0 - z))
}
/// Upward nonnegative dot-product allowance, Online Resource 1, “Outward Bernstein arithmetic and the rounding contract”.
#[inline]
pub fn dot_bound(value: f64, k: usize) -> f64 {
    up(value * (1.0 + gamma(2 * k)) + 2.0 * k as f64 * TINY / (1.0 - 2.0 * k as f64 * EPS))
}
/// Closed interval used by the signed-error bounds and source evaluation.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Interval {
    /// Lower endpoint in the units of the enclosed quantity.
    pub lo: f64,
    /// Upper endpoint in the units of the enclosed quantity.
    pub hi: f64,
}
impl Interval {
    /// Construct an ordered interval (signed interval definition).
    pub fn new(lo: f64, hi: f64) -> Self {
        assert!(lo <= hi);
        Self { lo, hi }
    }
    /// Width w(I), as defined in “Numerical example”.
    pub fn width(self) -> f64 {
        self.hi - self.lo
    }
    /// Absolute bound B(I), as defined in “Numerical example”.
    pub fn bound(self) -> f64 {
        self.lo.abs().max(self.hi.abs())
    }
    /// Intersection used for the hybrid DS and B&B bound.
    pub fn intersect(self, b: Self) -> Self {
        Self::new(self.lo.max(b.lo), self.hi.min(b.hi))
    }
    /// Outward scaling back to physical units (arithmetic contract).
    pub fn physical(self, s: f64) -> Self {
        Self::new(down(self.lo * s), up(self.hi * s))
    }
    /// Outward addition for source sampling (source arithmetic).
    pub fn add(self, b: Self) -> Self {
        Self::new(down(self.lo + b.lo), up(self.hi + b.hi))
    }
    /// Outward subtraction for source sampling and value brackets.
    pub fn sub(self, b: Self) -> Self {
        Self::new(down(self.lo - b.hi), up(self.hi - b.lo))
    }
    /// Outward multiplication for source sampling (source arithmetic).
    pub fn mul(self, b: Self) -> Self {
        let a = [
            self.lo * b.lo,
            self.lo * b.hi,
            self.hi * b.lo,
            self.hi * b.hi,
        ];
        Self::new(
            down(a.into_iter().fold(f64::INFINITY, f64::min)),
            up(a.into_iter().fold(f64::NEG_INFINITY, f64::max)),
        )
    }
}
