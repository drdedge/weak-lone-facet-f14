//! Minimal exact unsigned 256-bit integer (little-endian 4 x u64 limbs)
//! used solely to prevent intermediate overflow in exact i128 fixed-point arithmetic
//! under `-C overflow-checks=yes`. No floating point is used anywhere.

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct U256(pub [u64; 4]);

impl U256 {
    pub const ZERO: U256 = U256([0, 0, 0, 0]);
    pub const ONE: U256 = U256([1, 0, 0, 0]);

    #[inline]
    pub fn from_u128(x: u128) -> Self {
        U256([x as u64, (x >> 64) as u64, 0, 0])
    }

    #[inline]
    pub fn to_u128_checked(self) -> u128 {
        assert!(self.0[2] == 0 && self.0[3] == 0, "U256 overflow converting to u128");
        (self.0[0] as u128) | ((self.0[1] as u128) << 64)
    }

    #[inline]
    pub fn is_zero(self) -> bool {
        self.0 == [0, 0, 0, 0]
    }

    #[inline]
    pub fn cmp_u(self, rhs: U256) -> std::cmp::Ordering {
        for i in (0..4).rev() {
            if self.0[i] != rhs.0[i] {
                return self.0[i].cmp(&rhs.0[i]);
            }
        }
        std::cmp::Ordering::Equal
    }

    #[inline]
    pub fn lt(self, rhs: U256) -> bool {
        self.cmp_u(rhs) == std::cmp::Ordering::Less
    }

    #[inline]
    pub fn le(self, rhs: U256) -> bool {
        self.cmp_u(rhs) != std::cmp::Ordering::Greater
    }

    #[inline]
    pub fn ge(self, rhs: U256) -> bool {
        self.cmp_u(rhs) != std::cmp::Ordering::Less
    }

    #[inline]
    pub fn gt(self, rhs: U256) -> bool {
        self.cmp_u(rhs) == std::cmp::Ordering::Greater
    }

    #[inline]
    pub fn add(self, rhs: U256) -> U256 {
        let mut out = [0u64; 4];
        let mut carry = 0u128;
        for i in 0..4 {
            let s = self.0[i] as u128 + rhs.0[i] as u128 + carry;
            out[i] = s as u64;
            carry = s >> 64;
        }
        assert!(carry == 0, "U256 addition overflow");
        U256(out)
    }

    #[inline]
    pub fn sub(self, rhs: U256) -> U256 {
        let mut out = [0u64; 4];
        let mut borrow = 0i128;
        for i in 0..4 {
            let s = self.0[i] as i128 - rhs.0[i] as i128 - borrow;
            if s < 0 {
                out[i] = (s + (1i128 << 64)) as u64;
                borrow = 1;
            } else {
                out[i] = s as u64;
                borrow = 0;
            }
        }
        assert!(borrow == 0, "U256 subtraction underflow");
        U256(out)
    }

    #[inline]
    pub fn shl(self, bits: u32) -> U256 {
        if bits == 0 {
            return self;
        }
        assert!(bits < 256);
        let word = (bits / 64) as usize;
        let rem = bits % 64;
        let mut out = [0u64; 4];
        for i in (0..4).rev() {
            if i >= word {
                let mut v = self.0[i - word] << rem;
                if rem > 0 && i > word {
                    v |= self.0[i - word - 1] >> (64 - rem);
                }
                out[i] = v;
            }
        }
        for i in (4 - word)..4 {
            assert!(self.0[i] == 0, "U256 shl word overflow");
        }
        if rem > 0 {
            assert!(self.0[3 - word] >> (64 - rem) == 0, "U256 shl bit overflow");
        }
        U256(out)
    }

    #[inline]
    pub fn shr1(self) -> U256 {
        U256([
            (self.0[0] >> 1) | (self.0[1] << 63),
            (self.0[1] >> 1) | (self.0[2] << 63),
            (self.0[2] >> 1) | (self.0[3] << 63),
            self.0[3] >> 1,
        ])
    }

    #[inline]
    pub fn shr_bits(self, bits: u32) -> U256 {
        if bits == 0 {
            return self;
        }
        if bits >= 256 {
            return U256::ZERO;
        }
        let word = (bits / 64) as usize;
        let rem = bits % 64;
        let mut out = [0u64; 4];
        for i in 0..(4 - word) {
            let mut v = self.0[i + word] >> rem;
            if rem > 0 && i + word + 1 < 4 {
                v |= self.0[i + word + 1] << (64 - rem);
            }
            out[i] = v;
        }
        U256(out)
    }

    /// Exact floor(self / 2^80) checked to fit in non-negative i128.
    #[inline]
    pub fn shr80_to_i128_checked(self) -> i128 {
        let lo = (self.0[1] >> 16) | (self.0[2] << 48);
        let hi = (self.0[2] >> 16) | (self.0[3] << 48);
        assert!(self.0[3] >> 15 == 0, "shr80 overflow converting to i128");
        let v = (lo as u128) | ((hi as u128) << 64);
        i128::try_from(v).expect("shr80 overflow converting to i128")
    }

    /// Exact floor(self / 2^120) checked to fit in non-negative i128.
    #[inline]
    pub fn shr120_to_i128_checked(self) -> i128 {
        let lo = (self.0[1] >> 56) | (self.0[2] << 8);
        let hi = (self.0[2] >> 56) | (self.0[3] << 8);
        assert!(self.0[3] >> 55 == 0, "shr120 overflow converting to i128");
        let v = (lo as u128) | ((hi as u128) << 64);
        i128::try_from(v).expect("shr120 overflow converting to i128")
    }

    #[inline]
    pub fn bit_len(self) -> u32 {
        for i in (0..4).rev() {
            if self.0[i] != 0 {
                return (i as u32) * 64 + (64 - self.0[i].leading_zeros());
            }
        }
        0
    }

    #[inline]
    pub fn bit(self, idx: u32) -> bool {
        let w = (idx / 64) as usize;
        let b = idx % 64;
        ((self.0[w] >> b) & 1) != 0
    }

    #[inline]
    pub fn mul_u64(self, rhs: u64) -> U256 {
        let mut out = [0u64; 4];
        let mut carry = 0u128;
        let r = rhs as u128;
        for i in 0..4 {
            let p = self.0[i] as u128 * r + carry;
            out[i] = p as u64;
            carry = p >> 64;
        }
        assert!(carry == 0, "U256 mul_u64 overflow");
        U256(out)
    }

    #[inline]
    pub fn mul_u128_u128(a: u128, b: u128) -> U256 {
        let a0 = a as u64 as u128;
        let a1 = (a >> 64) as u64 as u128;
        let b0 = b as u64 as u128;
        let b1 = (b >> 64) as u64 as u128;

        let p00 = a0 * b0;
        let p01 = a0 * b1;
        let p10 = a1 * b0;
        let p11 = a1 * b1;

        let c0 = p00 as u64;
        let mut carry = p00 >> 64;
        let s1 = carry + (p01 as u64 as u128) + (p10 as u64 as u128);
        let c1 = s1 as u64;
        carry = s1 >> 64;
        let s2 = carry + (p01 >> 64) + (p10 >> 64) + (p11 as u64 as u128);
        let c2 = s2 as u64;
        carry = s2 >> 64;
        let c3 = (carry + (p11 >> 64)) as u64;
        U256([c0, c1, c2, c3])
    }

    #[inline]
    pub fn mul(self, rhs: U256) -> U256 {
        let mut out = [0u128; 4];
        for i in 0..4 {
            if self.0[i] == 0 {
                continue;
            }
            let mut carry = 0u128;
            for j in 0..4 {
                if rhs.0[j] == 0 && carry == 0 {
                    continue;
                }
                let k = i + j;
                if k >= 4 {
                    assert!(self.0[i] == 0 || rhs.0[j] == 0, "U256 mul overflow");
                    assert!(carry == 0, "U256 mul carry overflow");
                    continue;
                }
                let p = self.0[i] as u128 * rhs.0[j] as u128 + out[k] + carry;
                out[k] = p & 0xFFFF_FFFF_FFFF_FFFFu128;
                carry = p >> 64;
            }
            assert!(carry == 0, "U256 mul overflow");
        }
        U256([out[0] as u64, out[1] as u64, out[2] as u64, out[3] as u64])
    }

    /// Exact unsigned integer division (quotient, remainder).
    #[inline]
    pub fn div_rem(self, rhs: U256) -> (U256, U256) {
        assert!(!rhs.is_zero(), "U256 division by zero");
        if self.0[2] == 0 && self.0[3] == 0 && rhs.0[2] == 0 && rhs.0[3] == 0 {
            let a = (self.0[0] as u128) | ((self.0[1] as u128) << 64);
            let b = (rhs.0[0] as u128) | ((rhs.0[1] as u128) << 64);
            return (U256::from_u128(a / b), U256::from_u128(a % b));
        }
        if self.lt(rhs) {
            return (U256::ZERO, self);
        }
        let n = self.bit_len();
        let mut q = U256::ZERO;
        let mut r = U256::ZERO;
        for i in (0..n).rev() {
            r = r.shl(1);
            if self.bit(i) {
                r.0[0] |= 1;
            }
            if r.ge(rhs) {
                r = r.sub(rhs);
                let w = (i / 64) as usize;
                let b = i % 64;
                q.0[w] |= 1u64 << b;
            }
        }
        (q, r)
    }

    #[inline]
    pub fn div_floor(self, rhs: U256) -> U256 {
        self.div_rem(rhs).0
    }

    #[inline]
    pub fn div_ceil(self, rhs: U256) -> U256 {
        let (q, r) = self.div_rem(rhs);
        if r.is_zero() { q } else { q.add(U256::ONE) }
    }

    /// Fast divide by u128 returning (quotient, remainder).
    pub fn div_rem_u128(self, rhs: u128) -> (U256, u128) {
        if rhs <= u64::MAX as u128 {
            let d = rhs as u128;
            let mut q = [0u64; 4];
            let mut rem = 0u128;
            for i in (0..4).rev() {
                let cur = (rem << 64) | (self.0[i] as u128);
                q[i] = (cur / d) as u64;
                rem = cur % d;
            }
            (U256(q), rem)
        } else {
            let (q, r) = self.div_rem(U256::from_u128(rhs));
            (q, r.to_u128_checked())
        }
    }

    /// Signed comparison of (a * b) vs (c * d) for arbitrary i128 without overflow.
    #[inline]
    pub fn mul_ge_i128(a: i128, b: i128, c: i128, d: i128) -> bool {
        let sa = (a < 0) ^ (b < 0);
        let sc = (c < 0) ^ (d < 0);
        let lhs = U256::mul_u128_u128(a.unsigned_abs(), b.unsigned_abs());
        let rhs = U256::mul_u128_u128(c.unsigned_abs(), d.unsigned_abs());
        if lhs.is_zero() && rhs.is_zero() {
            return true;
        }
        if lhs.is_zero() {
            return sc;
        }
        if rhs.is_zero() {
            return !sa;
        }
        match (sa, sc) {
            (false, true) => true,
            (true, false) => false,
            (false, false) => lhs.ge(rhs),
            (true, true) => lhs.le(rhs),
        }
    }
}

/// Exact integer square root floor for u128.
/// Uses IEEE-754 f64 sqrt strictly as an unverified initial hint, then enforces
/// exact integer bounds `r^2 <= n < (r + 1)^2` (zero floating point in any decision!).
#[inline]
pub fn isqrt_u128(n: u128) -> u128 {
    if n < 2 {
        return n;
    }
    let mut x = if n < (1u128 << 104) {
        let mut g = (n as f64).sqrt() as u128;
        if g == 0 { g = 1; }
        while let Some(gp) = (g + 1).checked_mul(g + 1) {
            if gp <= n { g += 1; } else { break; }
        }
        while let Some(g2) = g.checked_mul(g) {
            if g2 > n { g -= 1; } else { return g; }
        }
        g
    } else {
        let shift = (128 - n.leading_zeros() + 1) / 2;
        1u128 << shift
    };
    loop {
        let y = (x + n / x) >> 1;
        if y >= x {
            return x;
        }
        x = y;
    }
}

/// Exact signed floor division of `a` by `b > 0`.
#[inline]
pub fn div_floor_i128(a: i128, b: i128) -> i128 {
    assert!(b > 0);
    let q = a / b;
    let r = a % b;
    if r < 0 { q - 1 } else { q }
}

/// Exact signed ceil division of `a` by `b > 0`.
#[inline]
pub fn div_ceil_i128(a: i128, b: i128) -> i128 {
    assert!(b > 0);
    let q = a / b;
    let r = a % b;
    if r > 0 { q + 1 } else { q }
}

/// Exact mul_div_floor: floor((a * b) / d) with d > 0, no intermediate overflow.
#[inline]
pub fn mul_div_floor_i128(a: i128, b: i128, d: i128) -> i128 {
    assert!(d > 0);
    let au = a.unsigned_abs();
    let bu = b.unsigned_abs();
    if au <= (1u128 << 63) && bu <= (1u128 << 63) {
        let p = au * bu;
        let du = d as u128;
        let q = p / du;
        let r = p % du;
        let neg = (a < 0) ^ (b < 0);
        return if !neg || p == 0 {
            i128::try_from(q).expect("mul_div_floor_i128 positive overflow")
        } else if r == 0 {
            -i128::try_from(q).expect("mul_div_floor_i128 negative overflow")
        } else {
            -i128::try_from(q + 1).expect("mul_div_floor_i128 negative overflow")
        };
    }
    let neg = (a < 0) ^ (b < 0);
    let p = U256::mul_u128_u128(au, bu);
    let (q, r) = p.div_rem_u128(d as u128);
    let qu = q.to_u128_checked();
    if !neg || p.is_zero() {
        i128::try_from(qu).expect("mul_div_floor_i128 positive overflow")
    } else if r == 0 {
        -i128::try_from(qu).expect("mul_div_floor_i128 negative overflow")
    } else {
        -i128::try_from(qu + 1).expect("mul_div_floor_i128 negative overflow")
    }
}

/// Exact mul_div_ceil: ceil((a * b) / d) with d > 0, no intermediate overflow.
#[inline]
pub fn mul_div_ceil_i128(a: i128, b: i128, d: i128) -> i128 {
    -mul_div_floor_i128(-a, b, d)
}

/// Exact signed 256-bit integer for Chebyshev recurrence in table construction.
#[derive(Clone, Copy, Debug)]
pub struct I256 {
    pub neg: bool,
    pub mag: U256,
}

impl I256 {
    pub fn from_i128(x: i128) -> Self {
        I256 { neg: x < 0, mag: U256::from_u128(x.unsigned_abs()) }
    }

    pub fn sub(self, rhs: I256) -> I256 {
        self.add(I256 { neg: !rhs.neg, mag: rhs.mag })
    }

    pub fn add(self, rhs: I256) -> I256 {
        if self.mag.is_zero() { return rhs; }
        if rhs.mag.is_zero() { return self; }
        if self.neg == rhs.neg {
            I256 { neg: self.neg, mag: self.mag.add(rhs.mag) }
        } else if self.mag.ge(rhs.mag) {
            let m = self.mag.sub(rhs.mag);
            I256 { neg: if m.is_zero() { false } else { self.neg }, mag: m }
        } else {
            let m = rhs.mag.sub(self.mag);
            I256 { neg: if m.is_zero() { false } else { rhs.neg }, mag: m }
        }
    }

    pub fn mul(self, rhs: I256) -> I256 {
        let m = self.mag.mul(rhs.mag);
        I256 { neg: if m.is_zero() { false } else { self.neg ^ rhs.neg }, mag: m }
    }

    pub fn lt(self, rhs: I256) -> bool {
        if self.mag.is_zero() && rhs.mag.is_zero() { return false; }
        match (self.neg, rhs.neg) {
            (true, false) => true,
            (false, true) => false,
            (false, false) => self.mag.lt(rhs.mag),
            (true, true) => self.mag.gt(rhs.mag),
        }
    }

    pub fn ge(self, rhs: I256) -> bool {
        !self.lt(rhs)
    }
}

/// Exact rational `(num, den)` with `den > 0` for closed box endpoints.
/// Kept in `i128` for speed and exactness; dyadic bisection stays exact.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Rat {
    pub num: i128,
    pub den: i128,
}

impl Rat {
    #[inline]
    pub fn new(mut num: i128, mut den: i128) -> Self {
        assert!(den != 0);
        if den < 0 { num = -num; den = -den; }
        let g = gcd_u128(num.unsigned_abs(), den as u128) as i128;
        Rat { num: num / g, den: den / g }
    }

    #[inline]
    pub fn lo_scaled(self, s: i128) -> i128 {
        mul_div_floor_i128(self.num, s, self.den)
    }

    #[inline]
    pub fn hi_scaled(self, s: i128) -> i128 {
        mul_div_ceil_i128(self.num, s, self.den)
    }
}

/// Exact dyadic-interval coordinate `(lo, hi)` represented as integers at fixed
/// binary exponent `scale = 2^60`? Actually `2^48` allows exact bisection down to
/// `2^-48 ≈ 3.5e-15` (far finer than `min_width = 1e-7`) using pure `i128` integer
/// endpoints! For any non-dyadic initial endpoint (e.g. `0.701754`), we enclose
/// outward: `lo = floor(p * 2^48 / q)`, `hi = ceil(p * 2^48 / q)` so the integer box
/// strictly contains the mathematical closed box.
pub const BSCALE: i128 = 1i128 << 48;

#[inline]
pub fn gcd_u128(mut a: u128, mut b: u128) -> u128 {
    while b != 0 {
        let t = a % b;
        a = b;
        b = t;
    }
    a
}
