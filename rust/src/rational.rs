//! Exact integer and rational arithmetic for the recovery maps and source constants.
use crate::interval::{down, up};
use std::cmp::Ordering;

#[derive(Clone, Debug, PartialEq, Eq)]
struct Nat(Vec<u32>);
impl Nat {
    fn new(mut v: Vec<u32>) -> Self {
        while v.last() == Some(&0) {
            v.pop();
        }
        Self(v)
    }
    fn from(v: u64) -> Self {
        Self::new(vec![v as u32, (v >> 32) as u32])
    }
    fn zero(&self) -> bool {
        self.0.is_empty()
    }
    fn bits(&self) -> usize {
        self.0
            .last()
            .map_or(0, |v| 32 * self.0.len() - v.leading_zeros() as usize)
    }
    fn cmp(&self, b: &Self) -> Ordering {
        self.0
            .len()
            .cmp(&b.0.len())
            .then_with(|| self.0.iter().rev().cmp(b.0.iter().rev()))
    }
    fn add(&self, b: &Self) -> Self {
        let mut out = Vec::new();
        let mut carry = 0u64;
        for i in 0..self.0.len().max(b.0.len()) {
            let s = self.0.get(i).copied().unwrap_or(0) as u64
                + b.0.get(i).copied().unwrap_or(0) as u64
                + carry;
            out.push(s as u32);
            carry = s >> 32;
        }
        if carry > 0 {
            out.push(carry as u32);
        }
        Self(out)
    }
    fn sub(&self, b: &Self) -> Self {
        assert!(self.cmp(b) != Ordering::Less);
        let mut out = Vec::new();
        let mut borrow = 0i64;
        for i in 0..self.0.len() {
            let z = self.0[i] as i64 - b.0.get(i).copied().unwrap_or(0) as i64 - borrow;
            out.push(z as u32);
            borrow = i64::from(z < 0);
        }
        Self::new(out)
    }
    fn shl(&self, n: usize) -> Self {
        if self.zero() {
            return self.clone();
        }
        let mut out = vec![0; n / 32];
        let mut carry = 0u64;
        for &v in &self.0 {
            let z = ((v as u64) << (n % 32)) | carry;
            out.push(z as u32);
            carry = z >> 32;
        }
        if carry > 0 {
            out.push(carry as u32);
        }
        Self(out)
    }
    fn shr(&self, n: usize) -> Self {
        if n / 32 >= self.0.len() {
            return Self::from(0);
        }
        let mut out = Vec::new();
        for i in n / 32..self.0.len() {
            let z = (self.0[i] as u64) | ((self.0.get(i + 1).copied().unwrap_or(0) as u64) << 32);
            out.push((z >> (n % 32)) as u32);
        }
        Self::new(out)
    }
    fn trailing(&self) -> usize {
        self.0
            .iter()
            .position(|v| *v != 0)
            .map_or(0, |i| i * 32 + self.0[i].trailing_zeros() as usize)
    }
    fn mul(&self, b: &Self) -> Self {
        let mut out = vec![0; self.0.len() + b.0.len()];
        for (i, &x) in self.0.iter().enumerate() {
            let mut carry = 0u64;
            for (j, &y) in b.0.iter().enumerate() {
                let z = x as u64 * y as u64 + out[i + j] as u64 + carry;
                out[i + j] = z as u32;
                carry = z >> 32;
            }
            out[i + b.0.len()] = carry as u32;
        }
        Self::new(out)
    }
    fn div(&self, b: &Self) -> (Self, Self) {
        assert!(!b.zero());
        if self.cmp(b) == Ordering::Less {
            return (Self::from(0), self.clone());
        }
        if b.0.len() == 1 {
            let mut q = vec![0; self.0.len()];
            let mut r = 0u64;
            for i in (0..self.0.len()).rev() {
                let z = (r << 32) | self.0[i] as u64;
                q[i] = (z / b.0[0] as u64) as u32;
                r = z % b.0[0] as u64;
            }
            return (Self::new(q), Self::from(r));
        }
        if b.trailing() + 1 == b.bits() {
            let n = b.trailing();
            let q = self.shr(n);
            let r = self.sub(&q.shl(n));
            return (q, r);
        }
        let shift = self.bits() - b.bits();
        let mut divisor = b.shl(shift);
        let mut r = self.clone();
        let mut q = vec![0; shift / 32 + 1];
        for i in (0..=shift).rev() {
            if r.cmp(&divisor) != Ordering::Less {
                r = r.sub(&divisor);
                q[i / 32] |= 1 << (i % 32);
            }
            divisor = divisor.shr(1);
        }
        (Self::new(q), r)
    }
    fn gcd(mut a: Self, mut b: Self) -> Self {
        if a.zero() {
            return b;
        }
        if b.zero() {
            return a;
        }
        let s = a.trailing().min(b.trailing());
        a = a.shr(a.trailing());
        b = b.shr(b.trailing());
        loop {
            match a.cmp(&b) {
                Ordering::Equal => return a.shl(s),
                Ordering::Greater => {
                    a = a.sub(&b);
                    a = a.shr(a.trailing());
                }
                Ordering::Less => {
                    b = b.sub(&a);
                    b = b.shr(b.trailing());
                }
            }
        }
    }
    fn small(&self) -> u64 {
        assert!(self.0.len() <= 2);
        self.0.first().copied().unwrap_or(0) as u64
            | ((self.0.get(1).copied().unwrap_or(0) as u64) << 32)
    }
}

/// Reduced exact rational used in the supplement's fixed maps and scalar bounds.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Rational {
    neg: bool,
    num: Nat,
    den: Nat,
}
impl Rational {
    fn make(neg: bool, num: Nat, den: Nat) -> Self {
        assert!(!den.zero());
        if num.zero() {
            return Self::int(0);
        }
        let g = Nat::gcd(num.clone(), den.clone());
        Self {
            neg,
            num: num.div(&g).0,
            den: den.div(&g).0,
        }
    }
    /// Exact signed integer, for nodal and modal parameters.
    pub fn int(v: i64) -> Self {
        Self {
            neg: v < 0,
            num: Nat::from(v.unsigned_abs()),
            den: Nat::from(1),
        }
    }
    /// Exact ratio of integers, for nodal and modal parameters.
    pub fn ratio(n: i64, d: i64) -> Self {
        assert!(d != 0);
        Self::make(
            (n < 0) ^ (d < 0),
            Nat::from(n.unsigned_abs()),
            Nat::from(d.unsigned_abs()),
        )
    }
    /// Exact representation of a finite binary64 coefficient (arithmetic contract).
    pub fn float(x: f64) -> Self {
        assert!(x.is_finite());
        if x == 0.0 {
            return Self::int(0);
        }
        let bits = x.to_bits();
        let e = ((bits >> 52) & 2047) as i32;
        let mant = (bits & ((1u64 << 52) - 1)) | if e == 0 { 0 } else { 1u64 << 52 };
        let shift = if e == 0 { -1074 } else { e - 1023 - 52 };
        if shift >= 0 {
            Self::make(x < 0.0, Nat::from(mant).shl(shift as usize), Nat::from(1))
        } else {
            Self::make(
                x < 0.0,
                Nat::from(mant),
                Nat::from(1).shl((-shift) as usize),
            )
        }
    }
    /// Add exact rational coefficients, before applying the data.
    pub fn add(&self, b: &Self) -> Self {
        let g = Nat::gcd(self.den.clone(), b.den.clone());
        let ad = self.den.div(&g).0;
        let bd = b.den.div(&g).0;
        let a = self.num.mul(&bd);
        let c = b.num.mul(&ad);
        let den = ad.mul(&b.den);
        if self.neg == b.neg {
            Self::make(self.neg, a.add(&c), den)
        } else if a.cmp(&c) != Ordering::Less {
            Self::make(self.neg, a.sub(&c), den)
        } else {
            Self::make(b.neg, c.sub(&a), den)
        }
    }
    /// Negate an exact coefficient or scalar endpoint.
    pub fn neg(&self) -> Self {
        let mut v = self.clone();
        if !v.num.zero() {
            v.neg = !v.neg;
        }
        v
    }
    /// Subtract exact coefficients in the direct defect map.
    pub fn sub(&self, b: &Self) -> Self {
        self.add(&b.neg())
    }
    /// Multiply exact coefficients or scalar parameters.
    pub fn mul(&self, b: &Self) -> Self {
        let g = Nat::gcd(self.num.clone(), b.den.clone());
        let h = Nat::gcd(b.num.clone(), self.den.clone());
        Self::make(
            self.neg ^ b.neg,
            self.num.div(&g).0.mul(&b.num.div(&h).0),
            self.den.div(&h).0.mul(&b.den.div(&g).0),
        )
    }
    /// Divide exact coefficients or scalar parameters.
    pub fn div(&self, b: &Self) -> Self {
        assert!(!b.num.zero());
        self.mul(&Self {
            neg: b.neg,
            num: b.den.clone(),
            den: b.num.clone(),
        })
    }
    /// Nonnegative magnitude for recovery norm and rounding bounds.
    pub fn abs(&self) -> Self {
        let mut v = self.clone();
        v.neg = false;
        v
    }
    /// Exact integer power for derivative and interpolation remainders.
    pub fn pow(&self, n: usize) -> Self {
        let mut r = Self::int(1);
        for _ in 0..n {
            r = r.mul(self);
        }
        r
    }
    /// Exact ordering, used for interval arithmetic.
    pub fn cmp(&self, b: &Self) -> Ordering {
        if self.neg != b.neg {
            return if self.neg {
                Ordering::Less
            } else {
                Ordering::Greater
            };
        }
        let c = self.num.mul(&b.den).cmp(&b.num.mul(&self.den));
        if self.neg {
            c.reverse()
        } else {
            c
        }
    }
    /// Round an exact rational to nearest binary64 with ties to even.
    pub fn nearest(&self) -> f64 {
        if self.num.zero() {
            return 0.0;
        }
        let mut e = self.num.bits() as i32 - self.den.bits() as i32;
        let less = if e >= 0 {
            self.num.cmp(&self.den.shl(e as usize)) == Ordering::Less
        } else {
            self.num.shl((-e) as usize).cmp(&self.den) == Ordering::Less
        };
        if less {
            e -= 1;
        }
        assert!(e <= 1023);
        let shift = 52 - e.max(-1022);
        let (n, d) = if shift >= 0 {
            (self.num.shl(shift as usize), self.den.clone())
        } else {
            (self.num.clone(), self.den.shl((-shift) as usize))
        };
        let (q, r) = n.div(&d);
        let mut m = q.small();
        let cmp = r.shl(1).cmp(&d);
        if cmp == Ordering::Greater || (cmp == Ordering::Equal && m % 2 == 1) {
            m += 1;
        }
        let value = if e < -1022 {
            f64::from_bits(m)
        } else {
            if m == (1u64 << 53) {
                m >>= 1;
                e += 1;
            }
            f64::from_bits(((e + 1023) as u64) << 52 | (m - (1u64 << 52)))
        };
        if self.neg {
            -value
        } else {
            value
        }
    }
    /// Directed conversion to a lower binary64 scalar endpoint.
    pub fn lower(&self) -> f64 {
        let x = self.nearest();
        if Self::float(x).cmp(self) == Ordering::Greater {
            down(x)
        } else {
            x
        }
    }
    /// Directed conversion to an upper binary64 scalar endpoint.
    pub fn upper(&self) -> f64 {
        let x = self.nearest();
        if Self::float(x).cmp(self) == Ordering::Less {
            up(x)
        } else {
            x
        }
    }
    /// Nearest center and outward exact conversion error for a fixed map entry.
    pub fn center_radius(&self) -> (f64, f64) {
        let c = self.nearest();
        let err = Self::float(c).sub(self).abs();
        (
            c,
            if err.num.zero() {
                0.0
            } else {
                up(err.nearest())
            },
        )
    }
    /// Directed dyadic rounding for the 160-bit scalar evaluator.
    pub fn dyadic(&self, bits: usize, upper: bool) -> Self {
        let (mut q, r) = self.num.shl(bits).div(&self.den);
        if !r.zero() && (upper != self.neg) {
            q = q.add(&Nat::from(1));
        }
        Self::make(self.neg, q, Nat::from(1).shl(bits))
    }
    /// Floor of a small rational turn count, for exact periodic reduction.
    pub fn floor(&self) -> i64 {
        let (q, r) = self.num.div(&self.den);
        let n = q.small() as i64;
        if self.neg {
            -n - i64::from(!r.zero())
        } else {
            n
        }
    }
}
