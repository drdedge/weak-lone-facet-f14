#![forbid(unsafe_code)]
//! Standalone audited Rust i128 / U256 / I256 port of `shear.js`.
//! Compile with: rustc --edition 2021 -O -C overflow-checks=yes shear.rs -o /tmp/sta_build/shear_rs
//! Zero floating-point operations anywhere in this program.
//! Zero external crates; stdlib only. All deciding comparisons are strict (> 0).

use std::cmp::Ordering;
use std::env;
use std::fmt;
use std::process;

const S: i128 = 1_000_000;
const SU: u128 = 1_000_000;
const DEFAULT_B: i128 = 800_000;
const STEP: i128 = 20;
const COUNT: i128 = S / STEP;
const YS: [i128; 22] = [
    -48 * 125_000, -24 * 125_000, -16 * 125_000, -12 * 125_000,
    -8 * 125_000, -6 * 125_000, -4 * 125_000, -3 * 125_000,
    -2 * 125_000, -1 * 125_000, 0,
    1 * 125_000, 2 * 125_000, 3 * 125_000, 4 * 125_000,
    6 * 125_000, 8 * 125_000, 12 * 125_000, 16 * 125_000,
    24 * 125_000, 32 * 125_000, 48 * 125_000,
];
const N_YS: usize = 22;

// ---------------------------------------------------------------------------
// Minimal audited U256 / I256 (4 x u64 little-endian limbs, zero unsafe)
// ---------------------------------------------------------------------------

#[derive(Clone, Copy, PartialEq, Eq)]
struct U256([u64; 4]);

impl U256 {
    const ZERO: U256 = U256([0; 4]);
    const ONE: U256 = U256([1, 0, 0, 0]);

    #[inline]
    fn from_u128(v: u128) -> Self {
        U256([v as u64, (v >> 64) as u64, 0, 0])
    }

    #[inline]
    fn is_zero(self) -> bool {
        self.0[0] == 0 && self.0[1] == 0 && self.0[2] == 0 && self.0[3] == 0
    }

    #[inline]
    fn bit_len(self) -> u32 {
        for i in (0..4).rev() {
            if self.0[i] != 0 {
                return (i as u32) * 64 + (64 - self.0[i].leading_zeros());
            }
        }
        0
    }

    #[inline]
    fn bit(self, idx: u32) -> u64 {
        let w = (idx / 64) as usize;
        let b = idx % 64;
        (self.0[w] >> b) & 1
    }

    #[inline]
    fn shl1(self) -> Self {
        assert!(self.0[3] >> 63 == 0, "U256::shl1 overflow");
        U256([
            self.0[0] << 1,
            (self.0[1] << 1) | (self.0[0] >> 63),
            (self.0[2] << 1) | (self.0[1] >> 63),
            (self.0[3] << 1) | (self.0[2] >> 63),
        ])
    }

    #[inline]
    fn add(self, rhs: Self) -> Self {
        let mut out = [0u64; 4];
        let mut carry = 0u128;
        for i in 0..4 {
            let s = (self.0[i] as u128) + (rhs.0[i] as u128) + carry;
            out[i] = s as u64;
            carry = s >> 64;
        }
        assert!(carry == 0, "U256::add overflow");
        U256(out)
    }

    #[inline]
    fn sub(self, rhs: Self) -> Self {
        let mut out = [0u64; 4];
        let mut borrow = 0u64;
        for i in 0..4 {
            let (d1, b1) = self.0[i].overflowing_sub(rhs.0[i]);
            let (d2, b2) = d1.overflowing_sub(borrow);
            out[i] = d2;
            borrow = (b1 as u64) + (b2 as u64);
        }
        assert!(borrow == 0, "U256::sub underflow");
        U256(out)
    }

    #[inline]
    fn mul(self, rhs: Self) -> Self {
        let mut out = [0u64; 4];
        for i in 0..4 {
            if self.0[i] == 0 {
                continue;
            }
            let mut carry = 0u128;
            for j in 0..4 {
                if i + j >= 4 {
                    assert!(rhs.0[j] == 0, "U256::mul overflow");
                    continue;
                }
                let prod = (self.0[i] as u128) * (rhs.0[j] as u128)
                    + (out[i + j] as u128)
                    + carry;
                out[i + j] = prod as u64;
                carry = prod >> 64;
            }
            assert!(carry == 0, "U256::mul carry overflow");
        }
        U256(out)
    }

    fn to_u128_checked(self) -> u128 {
        assert!(self.0[2] == 0 && self.0[3] == 0, "U256::to_u128 overflow");
        (self.0[0] as u128) | ((self.0[1] as u128) << 64)
    }

    fn div_rem(self, rhs: Self) -> (Self, Self) {
        assert!(!rhs.is_zero(), "U256 division by zero");
        if self.0[2] == 0 && self.0[3] == 0 && rhs.0[2] == 0 && rhs.0[3] == 0 {
            let a = self.to_u128_checked();
            let b = rhs.to_u128_checked();
            return (Self::from_u128(a / b), Self::from_u128(a % b));
        }
        if self < rhs {
            return (Self::ZERO, self);
        }
        let n = self.bit_len();
        let mut q = Self::ZERO;
        let mut r = Self::ZERO;
        for i in (0..n).rev() {
            // Invariant: r <= floor(self / 2^(i+1)) < 2^255, so shl1 never overflows.
            r = r.shl1();
            r.0[0] |= self.bit(i);
            if r >= rhs {
                r = r.sub(rhs);
                let w = (i / 64) as usize;
                let b = i % 64;
                q.0[w] |= 1u64 << b;
            }
        }
        (q, r)
    }

    fn isqrt(self) -> Self {
        if self.is_zero() {
            return Self::ZERO;
        }
        // Pure integer binary search (zero floats).
        let hi_bits = (self.bit_len() + 1) / 2;
        let mut lo = Self::ONE;
        let mut hi = if hi_bits >= 128 {
            // U256::isqrt upper bound for any U256 is 2^128 - 1.
            U256([u64::MAX, u64::MAX, 0, 0])
        } else {
            let w = (hi_bits / 64) as usize;
            let b = hi_bits % 64;
            let mut limbs = [0u64; 4];
            limbs[w] = 1u64 << b;
            U256(limbs)
        };
        let mut ans = Self::ONE;
        while lo <= hi {
            let sum = lo.add(hi);
            let mid = U256([
                (sum.0[0] >> 1) | (sum.0[1] << 63),
                (sum.0[1] >> 1) | (sum.0[2] << 63),
                (sum.0[2] >> 1) | (sum.0[3] << 63),
                sum.0[3] >> 1,
            ]);
            let sq = mid.mul(mid);
            if sq <= self {
                ans = mid;
                lo = mid.add(Self::ONE);
            } else {
                hi = mid.sub(Self::ONE);
            }
        }
        assert!(ans.mul(ans) <= self);
        if ans < U256([u64::MAX, u64::MAX, 0, 0]) {
            let next = ans.add(Self::ONE);
            assert!(next.mul(next) > self);
        }
        ans
    }
}

impl Ord for U256 {
    fn cmp(&self, other: &Self) -> Ordering {
        for i in (0..4).rev() {
            let c = self.0[i].cmp(&other.0[i]);
            if c != Ordering::Equal {
                return c;
            }
        }
        Ordering::Equal
    }
}

impl PartialOrd for U256 {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}

#[derive(Clone, Copy, PartialEq, Eq)]
struct I256 {
    neg: bool,
    mag: U256,
}

impl I256 {
    const ZERO: I256 = I256 { neg: false, mag: U256::ZERO };

    #[inline]
    fn from_i128(v: i128) -> Self {
        if v == 0 {
            Self::ZERO
        } else if v < 0 {
            I256 { neg: true, mag: U256::from_u128(v.unsigned_abs()) }
        } else {
            I256 { neg: false, mag: U256::from_u128(v as u128) }
        }
    }

    #[inline]
    fn is_zero(self) -> bool {
        self.mag.is_zero()
    }

    #[inline]
    fn neg(self) -> Self {
        if self.is_zero() {
            Self::ZERO
        } else {
            I256 { neg: !self.neg, mag: self.mag }
        }
    }

    #[inline]
    fn abs(self) -> Self {
        I256 { neg: false, mag: self.mag }
    }

    #[inline]
    fn add(self, rhs: Self) -> Self {
        if self.is_zero() {
            return rhs;
        }
        if rhs.is_zero() {
            return self;
        }
        if self.neg == rhs.neg {
            I256 { neg: self.neg, mag: self.mag.add(rhs.mag) }
        } else {
            match self.mag.cmp(&rhs.mag) {
                Ordering::Greater => I256 { neg: self.neg, mag: self.mag.sub(rhs.mag) },
                Ordering::Less => I256 { neg: rhs.neg, mag: rhs.mag.sub(self.mag) },
                Ordering::Equal => Self::ZERO,
            }
        }
    }

    #[inline]
    fn sub(self, rhs: Self) -> Self {
        self.add(rhs.neg())
    }

    #[inline]
    fn mul(self, rhs: Self) -> Self {
        if self.is_zero() || rhs.is_zero() {
            return Self::ZERO;
        }
        I256 { neg: self.neg ^ rhs.neg, mag: self.mag.mul(rhs.mag) }
    }

    #[inline]
    fn pow(self, mut e: u32) -> Self {
        let mut res = I256::from_i128(1);
        let mut base = self;
        while e > 0 {
            if e & 1 == 1 {
                res = res.mul(base);
            }
            e >>= 1;
            if e > 0 {
                base = base.mul(base);
            }
        }
        res
    }

    /// Exact Euclidean floor division, requiring rhs > 0.
    fn div_floor(self, rhs: Self) -> Self {
        assert!(!rhs.neg && !rhs.is_zero(), "I256::div_floor requires rhs > 0");
        if !self.neg {
            let (q, _) = self.mag.div_rem(rhs.mag);
            I256 { neg: false, mag: q }
        } else {
            let (q, r) = self.mag.div_rem(rhs.mag);
            let q2 = if r.is_zero() { q } else { q.add(U256::ONE) };
            I256 { neg: !q2.is_zero(), mag: q2 }
        }
    }

    fn to_i128_checked(self) -> i128 {
        let u = self.mag.to_u128_checked();
        if !self.neg {
            i128::try_from(u).expect("I256::to_i128 positive overflow")
        } else if u == (i128::MAX as u128) + 1 {
            i128::MIN
        } else {
            -(i128::try_from(u).expect("I256::to_i128 negative overflow"))
        }
    }
}

impl Ord for I256 {
    fn cmp(&self, other: &Self) -> Ordering {
        match (self.neg, other.neg) {
            (true, false) => Ordering::Less,
            (false, true) => Ordering::Greater,
            (false, false) => self.mag.cmp(&other.mag),
            (true, true) => other.mag.cmp(&self.mag),
        }
    }
}

impl PartialOrd for I256 {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}

impl fmt::Display for I256 {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        if self.is_zero() {
            return write!(f, "0");
        }
        if self.neg {
            write!(f, "-")?;
        }
        let mut x = self.mag;
        let ten = U256::from_u128(1_000_000_000_000_000_000u128);
        let mut chunks = Vec::new();
        while !x.is_zero() {
            let (q, r) = x.div_rem(ten);
            chunks.push(r.to_u128_checked() as u64);
            x = q;
        }
        for (idx, ch) in chunks.iter().rev().enumerate() {
            if idx == 0 {
                write!(f, "{}", ch)?;
            } else {
                write!(f, "{:018}", ch)?;
            }
        }
        Ok(())
    }
}

// ---------------------------------------------------------------------------
// Checked i128 arithmetic matching shear.js exact Euclidean semantics
// ---------------------------------------------------------------------------

#[inline]
fn div_f(a: i128, b: i128) -> i128 {
    assert!(b > 0, "div_f requires b > 0, got {}", b);
    a.div_euclid(b)
}

#[inline]
fn d_mul(a: i128, b: i128) -> i128 {
    div_f(a.checked_mul(b).expect("d_mul overflow"), S)
}

#[inline]
fn u_mul(a: i128, b: i128) -> i128 {
    let p = a.checked_mul(b).expect("u_mul overflow");
    -div_f(-p, S)
}

#[inline]
fn l_div(a: i128, b: i128) -> i128 {
    div_f(S.checked_mul(a).expect("l_div overflow"), b)
}

#[inline]
fn h_div(a: i128, b: i128) -> i128 {
    let p = S.checked_mul(a).expect("h_div overflow");
    -div_f(-p, b)
}

#[inline]
fn isqrt_u128(n: u128) -> u128 {
    if n == 0 {
        return 0;
    }
    let shift = (128 - n.leading_zeros() + 1) / 2;
    let mut x = if shift >= 64 { u64::MAX as u128 } else { 1u128 << shift };
    loop {
        let y = (x + n / x) >> 1;
        if y >= x {
            let mut z = x;
            while z.checked_mul(z).map_or(true, |sq| sq > n) {
                z -= 1;
            }
            while (z + 1).checked_mul(z + 1).map_or(false, |sq| sq <= n) {
                z += 1;
            }
            assert!(z * z <= n);
            assert!((z + 1).checked_mul(z + 1).map_or(true, |sq| sq > n));
            return z;
        }
        x = y;
    }
}

#[inline]
fn root(a: i128) -> i128 {
    assert!(a >= 0, "root negative input: {}", a);
    let x = (a as u128).checked_mul(SU).expect("root overflow");
    if x == 0 {
        return 0;
    }
    let z = isqrt_u128(x);
    assert!(z * z <= x && (z + 1).checked_mul(z + 1).map_or(true, |sq| sq > x));
    i128::try_from(z).expect("root result overflow")
}

#[inline]
fn sin_l(d: i128) -> i128 {
    root(S - u_mul(d, d))
}

#[inline]
fn sin_h(d: i128) -> i128 {
    1 + root(S - d_mul(d, d))
}

#[inline]
fn strictly_accepts(gap: Option<i128>) -> bool {
    match gap {
        None => true,
        Some(g) => g > 0, // Decision 6: strict inequality required (gap > 0)
    }
}

// ---------------------------------------------------------------------------
// Chebyshev inverse tables (exact I256, zero Int32Array / Number)
// ---------------------------------------------------------------------------

struct Tables {
    t: [Vec<i128>; 6],
}

impl Tables {
    fn build_one(k: u32, start: i128) -> Vec<i128> {
        let mut v = vec![0i128; 2_000_001];
        let mut at: usize = 0;
        let s256 = I256::from_i128(S);
        let s2 = s256.mul(s256);
        let den = s256.pow(k - 1);
        let s_den = s256.mul(den);
        let two = I256::from_i128(2);
        let one = I256::from_i128(1);
        let den_m1 = den.sub(one);

        for i in start..=COUNT {
            let x = I256::from_i128(STEP * i);
            let mut a = one;
            let mut b = x;
            for _ in 1..k {
                let nb = two.mul(x).mul(b).sub(s2.mul(a));
                a = b;
                b = nb;
            }
            assert!(s_den.neg() <= b && b <= s_den, "Chebyshev range");
            let stop_i = b.add(s_den).div_floor(den).to_i128_checked();
            assert!(stop_i >= 0);
            let stop = stop_i as usize;
            let cap = x.pow(k).add(den_m1).div_floor(den).to_i128_checked();
            while at <= stop && at < v.len() {
                v[at] = cap;
                at += 1;
            }
        }
        assert_eq!(at, v.len(), "table coverage incomplete for k={}", k);
        v
    }

    fn new() -> Self {
        assert!(2 * (35_356 * STEP) * (35_356 * STEP) > S * S);
        assert!((4 * 40_451 * STEP - S) * (4 * 40_451 * STEP - S) > 5 * S * S);
        Tables {
            t: [
                Vec::new(),
                Vec::new(),
                Vec::new(),
                Self::build_one(3, 25_000),
                Self::build_one(4, 35_356),
                Self::build_one(5, 40_451),
            ],
        }
    }

    #[inline]
    fn g(&self, k: usize, d: i128, len: i128) -> i128 {
        if k == 2 {
            return -div_f(-len - d, 2);
        }
        let z = S.min(h_div(d, len));
        assert!(z >= -S, "G z < -S: k={} d={} len={} z={}", k, d, len, z);
        let idx = (z + S) as usize;
        u_mul(len, self.t[k][idx])
    }
}

// ---------------------------------------------------------------------------
// Configuration & Hypothesis-Mutation Controls
// ---------------------------------------------------------------------------

#[derive(Clone, Copy)]
struct Cfg {
    split: u32,
    span: bool,
    join: bool,
    paired: bool,
    opposed: bool,
    prefix: bool,
    free: bool,
    angles: bool,
    // Hypothesis parameters (default = verified theorem values)
    b_bound: i128,      // -gamma_max (default 800_000 = 0.80)
    early_half: i128,   // half-diameter of early ball (default 587_500 = 1.175/2)
    drop_cap_a: bool,   // if true, cap(A) replaced by S (1.0)
    k_override: Option<i128>, // overrides k in allowance for A when u >= 0
    p_min_num: i128,    // numerator of p >= p_min_num * (1+u) / p_min_den (default 50/143)
    p_min_den: i128,
}

impl Cfg {
    fn base(split: u32) -> Self {
        Cfg {
            split,
            span: false,
            join: false,
            paired: false,
            opposed: false,
            prefix: false,
            free: false,
            angles: false,
            b_bound: DEFAULT_B,
            early_half: 587_500,
            drop_cap_a: false,
            k_override: None,
            p_min_num: 50,
            p_min_den: 143,
        }
    }

    fn p_floor(&self, u: i128) -> i128 {
        div_f(self.p_min_num * (S + u), self.p_min_den)
    }

    fn cap(&self, d: i128) -> i128 {
        if self.drop_cap_a {
            return S;
        }
        let c = 792_600i128;
        if self.split == 4 {
            if d > 200_000 {
                return -div_f(-S - d, 2);
            }
            return u_mul(c, u_mul(d, c) + u_mul(sin_h(d), sin_h(c)));
        }
        if self.split == 5 {
            if d > 550_000 {
                return -div_f(-2 * S - d, 3);
            }
            return -div_f(-u_mul(S + c, u_mul(d, c) + u_mul(sin_h(d), sin_h(c))), 2);
        }
        if d > 600_000 {
            return -div_f(-3 * S - d, 4);
        }
        -div_f(-u_mul(2 * S + c, u_mul(d, c) + u_mul(sin_h(d), sin_h(c))), 3)
    }
}

// ---------------------------------------------------------------------------
// Arm / Geo / Rows / Tangent / Credit
// ---------------------------------------------------------------------------

enum Arm {
    Shear { w: i128, w_hi: i128, axial: i128, x2: i128, cy: i128, sign: i128, k: usize },
    Side { d: i128, x: i128, y: i128, k: usize },
}

impl Arm {
    fn shear(d: i128, a_hi: i128, sign: i128, k: usize, lo: i128, hi: i128, b_bound: i128) -> Self {
        let w = sin_l(d.abs().max(a_hi.abs()));
        let w_hi = sin_h(0.max(d.max(-a_hi)));
        let axial = d + d_mul(d_mul(lo, b_bound), w);
        let x2 = S + u_mul(hi, u_mul(b_bound, b_bound));
        let cy = h_div(S, S - hi);
        Arm::Shear { w, w_hi, axial, x2, cy, sign, k }
    }

    fn side(d: i128, x: i128, y: i128, k: usize) -> Self {
        Arm::Side { d, x, y, k }
    }

    #[inline]
    fn length(&self, y: i128) -> i128 {
        match *self {
            Arm::Shear { x2, cy, .. } => root(x2 + u_mul(cy, u_mul(y, y))) + 1,
            Arm::Side { .. } => root(S + u_mul(y, y)) + 1,
        }
    }

    #[inline]
    fn support(&self, tbl: &Tables, l: i128, h: i128, pre: bool) -> i128 {
        match *self {
            Arm::Shear { w, w_hi, axial, sign, k, .. } => {
                let y = if sign == 1 { h } else { -l };
                let dot = u_mul(y, if y >= 0 { w_hi } else { w }) - axial;
                tbl.g(if pre { k - 1 } else { k }, dot, self.length(l.abs().max(h.abs())))
            }
            Arm::Side { d, x, y, k } => {
                let dot = u_mul(l, x).max(u_mul(l, y)).max(u_mul(h, x).max(u_mul(h, y))) - d;
                tbl.g(if pre { k - 1 } else { k }, dot, self.length(l.abs().max(h.abs())))
            }
        }
    }
}

struct Geo {
    e: [i128; N_YS],
    ap: [i128; N_YS],
    bp: [i128; N_YS],
    at: [i128; N_YS],
    bt: [i128; N_YS],
}

fn build_geo(tbl: &Tables, cfg: &Cfg, a: &Arm, b: &Arm, cb: i128) -> Geo {
    let mut g = Geo {
        e: [0; N_YS],
        ap: [0; N_YS],
        bp: [0; N_YS],
        at: [0; N_YS],
        bt: [0; N_YS],
    };
    for (i, &y) in YS.iter().enumerate() {
        let len = a.length(y.abs());
        g.e[i] = if cfg.span {
            if cfg.split == 5 {
                tbl.g(3, -S, len)
            } else if cb == 0 {
                tbl.g(4, -S, len)
            } else {
                tbl.g(3, -S, len).max(u_mul(666_667, len - S))
            }
        } else if cfg.prefix {
            u_mul(666_667, len - S)
        } else if cfg.free {
            tbl.g(if cfg.split == 5 { 3 } else { 4 }, -S, len)
        } else {
            u_mul(cfg.early_half, len - S)
        };
        g.ap[i] = a.support(tbl, y, y, true);
        g.bp[i] = b.support(tbl, y, y, true);
        g.at[i] = a.support(tbl, y, y, false);
        g.bt[i] = b.support(tbl, y, y, false);
    }
    g
}

struct Rows {
    base: [i128; N_YS],
    a: [i128; N_YS],
    b: [i128; N_YS],
    h: [i128; N_YS],
}

fn build_rows(g: &Geo, p: i128, q: i128) -> Rows {
    let mut r = Rows {
        base: [0; N_YS],
        a: [0; N_YS],
        b: [0; N_YS],
        h: [0; N_YS],
    };
    for i in 0..N_YS {
        let base = g.e[i].max(u_mul(p, g.ap[i]).max(u_mul(q, g.bp[i])));
        let x = u_mul(p, g.at[i]);
        let y = u_mul(q, g.bt[i]);
        r.base[i] = base;
        r.a[i] = x;
        r.b[i] = y;
        r.h[i] = base.max(x.max(y));
    }
    r
}

fn tangent(h: &[i128; N_YS]) -> (i128, [i128; N_YS]) {
    let mut big_n = 0i128;
    let mut w = [0i128; N_YS];
    for i in 0..N_YS - 1 {
        let a = l_div(S, h[i]);
        let b = l_div(S, h[i + 1]);
        let d = YS[i + 1] - YS[i];
        let r = d_mul(d, d_mul(a, b));
        let aa = d_mul(a, a);
        let ab = d_mul(a, b);
        let bb = d_mul(b, b);
        big_n += d_mul(r, aa + ab + bb);
        w[i] += d_mul(d_mul(r, a), 3 * aa + 2 * ab + bb);
        w[i + 1] += d_mul(d_mul(r, b), aa + 2 * ab + 3 * bb);
    }
    (big_n, w)
}

fn tilted(h: &[i128; N_YS], t: i128) -> (i128, [i128; N_YS]) {
    let mut big_n = 0i128;
    let mut w = [0i128; N_YS];
    for i in 0..N_YS - 1 {
        let f = S - u_mul(t, YS[i]);
        let g = S - u_mul(t, YS[i + 1]);
        if f < 0 || g < 0 {
            continue;
        }
        let a = l_div(S, h[i]);
        let b = l_div(S, h[i + 1]);
        let d = YS[i + 1] - YS[i];
        let m = d_mul(a, f);
        let z = d_mul(b, g);
        let r = d_mul(d, d_mul(a, b));
        let aa = d_mul(m, m);
        let ab = d_mul(m, z);
        let bb = d_mul(z, z);
        big_n += d_mul(r, aa + ab + bb);
        w[i] += d_mul(d_mul(r, a), 3 * aa + 2 * ab + bb);
        w[i + 1] += d_mul(d_mul(r, b), aa + 2 * ab + 3 * bb);
    }
    (big_n, w)
}

fn credit(
    tbl: &Tables,
    arm: &Arm,
    r: i128,
    own: &[i128; N_YS],
    other: &[i128; N_YS],
    base: &[i128; N_YS],
    w: &[i128; N_YS],
) -> i128 {
    let mut budget = 0i128;
    let mut items = Vec::with_capacity(N_YS);
    for i in 0..N_YS {
        let c = other[i].max(base[i]);
        if w[i] > 0 && own[i] > c {
            items.push((w[i], YS[i], c));
            budget += d_mul(w[i], own[i] - c);
        }
    }
    let mut extra = 0i128;
    for i in 0..items.len() {
        let mut mass = 0i128;
        let mut moment = 0i128;
        let mut cost = 0i128;
        for &(x, y, c) in &items[i..] {
            mass += x;
            moment += x.checked_mul(y).expect("credit moment overflow");
            cost += d_mul(x, c);
            let l = div_f(moment, mass);
            let h = -div_f(-moment, mass);
            let cand = u_mul(mass, u_mul(r, arm.support(tbl, l, h, false))) - cost;
            if cand > extra {
                extra = cand;
            }
        }
    }
    (budget - extra).max(0)
}

fn k_b(v: i128, v_hi: i128, rho: i128) -> i128 {
    let h = rho - d_mul(S - rho, v_hi) - 1;
    let x = div_f(S + d_mul(v, h) - u_mul(sin_h(v), sin_h(h)), 2);
    if x > 0 { root(l_div(x, S - x)) } else { 0 }
}

fn allowance(
    cfg: &Cfg,
    d: i128,
    a_hi: i128,
    r: i128,
    r_hi: i128,
    k: i128,
    lo: i128,
    hi: i128,
    d0: i128,
) -> [i128; 2] {
    let b_bound = cfg.b_bound;
    let w = sin_l(d0.abs().max(a_hi.abs()));
    let w_hi = sin_h(d);
    let t_used = if a_hi > 800_000 { lo.min(300_000) } else { lo };
    let raw = |s: i128, x: i128| -> i128 {
        assert!(x > 0 && x <= S && s > 0, "raw domain error: s={} x={}", s, x);
        let mut end = 0i128;
        for e in [d0, a_hi] {
            // Explicit raw-width positivity assertion (cf. corners.py:191):
            // 1/s - e*x >= beta * t_used * x * sqrt(1 - e^2) on [0, 1].
            let lhs = l_div(S, s) - u_mul(e, x);
            let rhs = u_mul(u_mul(b_bound, t_used), u_mul(x, sin_h(e)));
            assert!(
                lhs >= rhs,
                "raw-width positivity failed: s={} x={} e={} t_used={} lhs={} rhs={}",
                s, x, e, t_used, lhs, rhs
            );
            let val = h_div(4 * h_div(S, s) - 3 * d_mul(e, x), sin_l(e));
            if val > end {
                end = val;
            }
        }
        u_mul(end - 3 * d_mul(d_mul(b_bound, t_used), x), u_mul(x, u_mul(x, x)))
    };
    let uncut = [raw(r, S), raw(r_hi, S)];
    if k == 0 || w < u_mul(b_bound, r_hi) {
        return uncut;
    }
    let z = root(h_div(hi, S - hi)) + 1;
    let cut = h_div(u_mul(k, a_hi) + u_mul(z, w_hi), d_mul(r, k + d_mul(z, b_bound)));
    if cut >= S {
        return uncut;
    }
    let improved = |s: i128| -> i128 {
        let top = |x: i128| -> i128 {
            let a = d_mul(k, x - h_div(a_hi, s));
            let b = h_div(w_hi, s) - d_mul(b_bound, x);
            assert!(a >= 0 && b >= 0, "allowance top a={} b={}", a, b);
            let mut best = 0i128;
            for t in [lo, hi] {
                let rad = (d_mul(a, a) - u_mul(t, u_mul(b, b))).max(0);
                let cand = h_div(u_mul(S - t, w_hi), s) - root(d_mul(S - t, rad));
                if cand > best {
                    best = cand;
                }
            }
            best
        };
        let cc = u_mul(cut, cut);
        raw(s, cut)
            + u_mul(
                S - cut,
                u_mul(S + 2 * cut + 3 * cc, top(cut)) + u_mul(3 * S + 2 * cut + cc, top(S)),
            )
    };
    let result = [improved(r), improved(r_hi)];
    if result[0] + result[1] < uncut[0] + uncut[1] {
        result
    } else {
        uncut
    }
}

fn corners(
    tbl: &Tables,
    cfg: &Cfg,
    u: i128,
    a_hi: i128,
    v: i128,
    v_hi: i128,
    lo: i128,
    hi: i128,
    p: i128,
    p_hi: i128,
    q: i128,
    q_hi: i128,
    ma: [i128; 2],
    mb: [i128; 2],
    factor: i128,
    cb: i128,
) -> Option<i128> {
    let a = Arm::shear(u, a_hi, 1, 3, lo, hi, cfg.b_bound);
    let b = Arm::shear(v, v_hi, -1, 5, lo, hi, cfg.b_bound);
    let g = build_geo(tbl, cfg, &a, &b, cb);
    let top = build_rows(&g, p_hi, q_hi);
    let (big_n, w) = tangent(&top.h);
    let mut minimum: Option<i128> = None;
    for i in [1usize, 0usize] {
        for j in [1usize, 0usize] {
            let x = if i == 1 { p_hi } else { p };
            let y = if j == 1 { q_hi } else { q };
            let r_owned;
            let r = if i == 1 && j == 1 {
                &top
            } else {
                r_owned = build_rows(&g, x, y);
                &r_owned
            };
            let mut gap = big_n - factor * (ma[i] + mb[j]);
            for k in 0..N_YS {
                gap += d_mul(w[k], top.h[k] - r.h[k]);
            }
            if gap <= 0 {
                gap += credit(tbl, &b, y, &r.b, &r.a, &r.base, &w);
            }
            if gap <= 0 {
                gap += credit(tbl, &a, x, &r.a, &r.b, &r.base, &w);
            }
            if gap <= 0 {
                return Some(gap);
            }
            minimum = Some(match minimum {
                None => gap,
                Some(m) => m.min(gap),
            });
        }
    }
    minimum
}

fn check_box(tbl: &Tables, cfg: &Cfg, l: [i128; 5], h: [i128; 5], factor: i128) -> Option<i128> {
    let [u, v, mut p, rho, lo] = l;
    let [a_hi, v_hi, mut p_hi, rmax, hi] = h;
    if u < 0 {
        assert!(u >= -50_000 && a_hi <= 0 && hi <= 250_000);
    }
    p = p.max(cfg.p_floor(u));
    p_hi = p_hi.min(cfg.cap(a_hi));
    if p > p_hi {
        return None;
    }
    let q = div_f(d_mul(rho, S + v), 2);
    let q_hi = -div_f(-u_mul(rmax, S + v_hi), 2);
    let k_a = if u < 0 {
        1_210_000
    } else {
        cfg.k_override.unwrap_or(1_299_800)
    };
    let ma = allowance(cfg, 0.max(u), 0.max(a_hi), p, p_hi, k_a, lo, hi, u);
    let kb_val = if cfg.split == 6 { k_b(v, v_hi, rho) } else { 0 };
    let mb = allowance(cfg, v, v_hi, q, q_hi, kb_val, lo, hi, v);
    corners(tbl, cfg, u, a_hi, v, v_hi, lo, hi, p, p_hi, q, q_hi, ma, mb, factor, 0)
}

fn prefix_floor(cfg: &Cfg, v: i128) -> i128 {
    if cfg.split == 4 {
        let x = div_f(S + root(div_f(S + v, 2)), 2);
        return d_mul(800_000, d_mul(x, x));
    }
    let mut l = S / 2;
    let mut h = S;
    while h - l > 1 {
        let x = div_f(l + h, 2);
        if 4 * x * x * x - 3 * x * S * S <= v * S * S {
            l = x;
        } else {
            h = x;
        }
    }
    d_mul(780_000, d_mul(l, d_mul(l, l)))
}

fn upper(tbl: &Tables, d: i128, j: usize, c: i128) -> i128 {
    let r = tbl.g(j, d, S);
    if c == 0 || d >= c {
        return r;
    }
    let m = (j as i128) - 2;
    if (m * S + 2 * c) * d * sin_h(c) > (m * S * c + 2 * c * c - S * S) * sin_l(d) {
        return r;
    }
    r.min(u_mul(-div_f(-m * S - c, m + 1), u_mul(c, d) + u_mul(sin_h(c), sin_h(d))))
}

fn one_side(tbl: &Tables, cfg: &Cfg, a: [i128; 3], h: [i128; 3], ca: i128, cb: i128) -> Option<i128> {
    let [u, v, g_lo] = a;
    let [a_hi, v_hi, g_max] = h;
    let p_hi = if cfg.join {
        upper(tbl, a_hi, if cfg.split == 4 { 2 } else { 3 }, ca)
    } else if cfg.prefix {
        tbl.g(if cfg.split == 4 { 2 } else { 3 }, a_hi, S)
    } else if cfg.free {
        -div_f(-3 * S - a_hi, 4)
    } else {
        cfg.cap(a_hi)
    };
    if !cfg.join && !cfg.prefix && !cfg.free && p_hi < cfg.p_floor(u) {
        return None;
    }
    let hi = sin_h(0.max(u.max(-a_hi)));
    let lo = sin_l(u.abs().max(a_hi.abs()));
    let l = d_mul(g_lo, if g_lo < 0 { hi } else { lo });
    let r = u_mul(g_max, if g_max > 0 { hi } else { lo });
    let ac = Arm::side(u, l, r, 3);
    let bc = Arm::side(v, sin_l(v_hi), sin_h(v), 5);
    let q = if cfg.join || cfg.prefix {
        prefix_floor(cfg, v)
    } else if cfg.free {
        l_div(S, 3 * tbl.g(5, -v, S))
    } else {
        div_f(2 * (S + v), 5)
    };
    let q_hi = if cfg.join {
        upper(tbl, v_hi, if cfg.split == 4 { 4 } else { 3 }, cb)
    } else if cfg.prefix {
        tbl.g(if cfg.split == 4 { 4 } else { 3 }, v_hi, S)
    } else if cfg.free {
        tbl.g(4, v_hi, S)
    } else {
        -div_f(-S - v_hi, 2)
    };
    if q > q_hi {
        return None;
    }
    let z = build_geo(tbl, cfg, &ac, &bc, cb);
    let top = build_rows(&z, p_hi, q_hi);
    let bottom = build_rows(&z, p_hi, q);
    let w_lo = sin_l(v_hi);
    for t in [250_000i128, 200_000, 300_000, 150_000, 350_000, 400_000, 180_000] {
        let den = d_mul(t, S - h_div(u_mul(t, v_hi), w_lo));
        if den <= 0 {
            continue;
        }
        let (big_n, w) = tilted(&top.h, t);
        let mut least: Option<i128> = None;
        for s in [q_hi, q] {
            let row = if s == q_hi { &top } else { &bottom };
            let m = S + u_mul(t, h_div(h_div(S, s) - v, w_lo));
            let m2 = u_mul(m, m);
            let mut gap = big_n - 8 * h_div(u_mul(m2, m2), den);
            for j in 0..N_YS {
                gap += d_mul(w[j], top.h[j] - row.h[j]);
            }
            if gap <= 0 {
                gap += credit(tbl, &bc, s, &row.b, &row.a, &row.base, &w);
            }
            if gap <= 0 {
                gap += credit(tbl, &ac, p_hi, &row.a, &row.b, &row.base, &w);
            }
            least = Some(match least {
                None => gap,
                Some(lv) => lv.min(gap),
            });
            if gap <= 0 {
                break;
            }
        }
        if least.unwrap_or(-1) > 0 {
            return least;
        }
    }
    Some(-1)
}

fn prove(
    tbl: &Tables,
    cfg: &Cfg,
    left: i128,
    right: i128,
    side_mode: bool,
    g0: i128,
    g1: i128,
    vmin: i128,
    ca: i128,
    cb: i128,
) -> String {
    let mut nodes: u64 = 0;
    let mut leaves: u64 = 0;
    let mut empty: u64 = 0;
    let mut least: Option<i128> = None;

    if side_mode {
        let weights = [18i128, 25, 2];
        let mut stack = vec![([left, vmin, g0], [right, 800_000, g1])];
        while let Some((a, b)) = stack.pop() {
            nodes += 1;
            let gap = one_side(tbl, cfg, a, b, ca, cb);
            if strictly_accepts(gap) {
                leaves += 1;
                match gap {
                    None => empty += 1,
                    Some(g) => least = Some(least.map_or(g, |m| m.min(g))),
                }
                continue;
            }
            let mut best = 0i128;
            let mut j = 0usize;
            for i in 0..3 {
                let z = (b[i] - a[i]) * weights[i];
                if z > best {
                    best = z;
                    j = i;
                }
            }
            let m = div_f(a[j] + b[j], 2);
            assert!(m > a[j], "unresolved side {:?} to {:?}", a, b);
            let mut c = b;
            let mut d = a;
            c[j] = m;
            d[j] = m;
            stack.push((d, b));
            stack.push((a, c));
        }
    } else {
        let weights = [10i128, 10, 4, 6, 5];
        let init_a = [left, 100_000, cfg.p_floor(left), 800_000, g0];
        let init_b = [right, 800_000, cfg.cap(right), S, g1];
        let mut stack = vec![(init_a, init_b)];
        while let Some((a, b)) = stack.pop() {
            nodes += 1;
            let gap = check_box(tbl, cfg, a, b, 8);
            if strictly_accepts(gap) {
                leaves += 1;
                match gap {
                    None => empty += 1,
                    Some(g) => least = Some(least.map_or(g, |m| m.min(g))),
                }
                continue;
            }
            let mut best = 0i128;
            let mut j = 0usize;
            for i in 0..5 {
                let z = (b[i] - a[i]) * weights[i];
                if z > best {
                    best = z;
                    j = i;
                }
            }
            let m = div_f(a[j] + b[j], 2);
            assert!(m > a[j], "unresolved {:?} to {:?}", a, b);
            let mut c = b;
            let mut d = a;
            c[j] = m;
            d[j] = m;
            stack.push((d, b));
            stack.push((a, c));
        }
    }

    assert_eq!(nodes + 1, 2 * leaves, "tree identity failed");
    let min_gap = least.expect("no nonempty leaf");
    assert!(min_gap > 0, "Decision 6: min_gap must be strictly > 0");
    format!("{} {} {} {} {} {}", left, right, nodes, leaves, empty, min_gap)
}

fn test_opposed(
    tbl: &Tables,
    cfg: &Cfg,
    u: i128,
    a_hi: i128,
    v: i128,
    v_hi: i128,
    lo: i128,
    hi: i128,
    strong: bool,
) -> Option<i128> {
    let short = cfg.split == 4;
    let p = cfg.p_floor(u);
    let mut p_hi = if short { tbl.g(2, a_hi, S) } else { cfg.cap(a_hi) };
    if strong && a_hi <= if short { 280_000 } else { 550_000 } {
        p_hi = p_hi.min(u_mul(
            if short { 800_000 } else { 900_000 },
            u_mul(800_000, a_hi) + u_mul(600_000, sin_h(a_hi)),
        ));
    }
    let q = prefix_floor(cfg, v);
    let m = if short { 2i128 } else { 1i128 };
    let q_hi = tbl.g(if short { 4 } else { 3 }, v_hi, S).min(u_mul(
        -div_f(-m * S - 800_000, m + 1),
        u_mul(800_000, v_hi) + u_mul(600_000, sin_h(v_hi)),
    ));
    if p > p_hi || q > q_hi {
        return None;
    }
    let k_a = if strong {
        1_333_333
    } else if short {
        0
    } else {
        1_299_800
    };
    let ma = allowance(cfg, u, a_hi, p, p_hi, k_a, lo, hi, u);
    let mb = allowance(cfg, v, v_hi, q, q_hi, 1_333_333, lo, hi, v);
    corners(tbl, cfg, u, a_hi, v, v_hi, lo, hi, p, p_hi, q, q_hi, ma, mb, 8, 0)
}

fn rect_span(
    tbl: &Tables,
    cfg: &Cfg,
    u: i128,
    a_hi: i128,
    v: i128,
    v_hi: i128,
    lo: i128,
    hi: i128,
    ca: i128,
    cb: i128,
) -> Option<i128> {
    let short = cfg.split == 4;
    let p = if short {
        d_mul(390_000, S + u)
    } else {
        d_mul(770_000, l_div(prefix_floor(cfg, u), 780_000))
    };
    let p_hi = upper(tbl, a_hi, if short { 2 } else { 3 }, ca);
    let q = prefix_floor(cfg, v);
    let q_hi = upper(tbl, v_hi, if short { 4 } else { 3 }, cb);
    if p > p_hi || q > q_hi {
        return None;
    }
    let ka = if ca == 0 { 0 } else { l_div(ca, sin_h(ca)) };
    let kb = if cb == 0 { 0 } else { l_div(cb, sin_h(cb)) };
    let ma = allowance(cfg, u, a_hi, p, p_hi, ka, lo, hi, u);
    let mb = allowance(cfg, v, v_hi, q, q_hi, kb, lo, hi, v);
    corners(tbl, cfg, u, a_hi, v, v_hi, lo, hi, p, p_hi, q, q_hi, ma, mb, 8, cb)
}

fn narrow(
    tbl: &Tables,
    cfg: &Cfg,
    um: i128,
    vm: i128,
    tm: i128,
    strong: bool,
    ca: i128,
    cb: i128,
    ua: i128,
    va: i128,
) {
    let mut nodes: u64 = 0;
    let mut empty: u64 = 0;
    let mut leaves: u64 = 0;
    let mut least: Option<i128> = None;
    let weights = [5i128, 10, 7];
    let mut stack = vec![([ua, va, 0], [um, vm, tm])];
    while let Some((l, h)) = stack.pop() {
        nodes += 1;
        let gap = if cfg.span {
            rect_span(tbl, cfg, l[0], h[0], l[1], h[1], l[2], h[2], ca, cb)
        } else {
            test_opposed(tbl, cfg, l[0], h[0], l[1], h[1], l[2], h[2], strong)
        };
        if strictly_accepts(gap) {
            leaves += 1;
            match gap {
                None => empty += 1,
                Some(g) => least = Some(least.map_or(g, |m| m.min(g))),
            }
            continue;
        }
        let mut j = 0usize;
        let mut best = 0i128;
        for i in 0..3 {
            let w = (h[i] - l[i]) * weights[i];
            if w > best {
                j = i;
                best = w;
            }
        }
        let m = div_f(l[j] + h[j], 2);
        assert!(m > l[j], "unresolved narrow {:?} to {:?}", l, h);
        let mut a = h;
        let mut b = l;
        a[j] = m;
        b[j] = m;
        stack.push((b, h));
        stack.push((l, a));
    }
    assert_eq!(nodes + 1, 2 * leaves, "narrow tree identity failed");
    let min_gap = least.expect("no nonempty leaf in narrow");
    assert!(min_gap > 0, "Decision 6: min_gap must be strictly > 0");
    if cfg.span {
        println!(
            "{} {} {} {} {} {} {} {} {} {}",
            ca, cb, ua, um, va, vm, nodes, leaves, empty, min_gap
        );
    } else {
        println!("{} {} {} {} {} {} {}", um, vm, tm, nodes, leaves, empty, min_gap);
    }
}

// ---------------------------------------------------------------------------
// Pair mode (coupled last two poles, exact I256 where sums exceed i128)
// ---------------------------------------------------------------------------

fn stretch(y: i128) -> i128 {
    root(S + u_mul(1_000_001, u_mul(y, y))) + 1
}

fn dual_grid(k: usize) -> Vec<(i128, i128)> {
    let mut grid = Vec::new();
    let stop: i128 = if k == 3 { 5 } else { 71 };
    let s256 = I256::from_i128(S);
    let s2 = s256.mul(s256);
    let s4 = s2.mul(s2);
    let eight = I256::from_i128(8);
    let four = I256::from_i128(4);
    let mut j = 100i128;
    while j >= stop {
        let z = j * 10_000;
        if k == 3 {
            grid.push((h_div(S, 2 * z), z / 2));
        } else {
            let z256 = I256::from_i128(z);
            let z3 = z256.pow(3);
            let z4 = z256.pow(4);
            let z6 = z4.mul(z256).mul(z256);
            let den = eight.mul(z3).sub(four.mul(z256).mul(s2));
            let slope = s4.neg().div_floor(den).neg().to_i128_checked();
            let num = four.mul(z6).sub(z4.mul(s2));
            let intercept = num.neg().div_floor(den.mul(s2)).neg().to_i128_checked();
            grid.push((slope, intercept));
        }
        j -= 1;
    }
    grid
}

fn pair_credit(
    tbl: &Tables,
    dual: &[(i128, i128)],
    k: usize,
    d: i128,
    d_max: i128,
    sign: i128,
    r: i128,
    own: &[i128; N_YS],
    other: &[i128; N_YS],
    early: &[i128; N_YS],
    w: &[i128; N_YS],
) -> i128 {
    let w_hi = sin_h(d);
    let w0 = sin_l(d_max);
    let mut ids = Vec::new();
    let mut budget = 0i128;
    for i in 0..N_YS {
        let y = sign * YS[i];
        let dot = u_mul(y, if y < 0 { w0 } else { w_hi }) - d;
        let pre = if k == 3 {
            dot.max(0)
        } else {
            tbl.g(3, dot, stretch(y))
        };
        let c = early[i].max(other[i].max(u_mul(r, pre)));
        if w[i] > 0 && own[i] > c {
            ids.push((w[i], y, c));
            budget += d_mul(w[i], own[i] - c);
        }
    }
    let data = |x: i128, y: i128| -> (i128, i128, i128) {
        let z = -div_f(-y, S);
        let dot = u_mul(z, if z < 0 { w0 } else { w_hi }) - d_mul(x, d);
        let a = -div_f(-y.abs(), S);
        let sq = u_mul(x, x) + u_mul(1_000_001, u_mul(a, a));
        (dot, sq, root(sq) + 1)
    };
    let mut list: Vec<(i128, i128, i128, isize, isize, i128, i128, i128)> =
        vec![(0, 0, 0, -1, -1, 0, 0, 0)];
    for i in 0..ids.len() {
        let mut x = 0i128;
        let mut y = 0i128;
        let mut c = 0i128;
        for j in i..ids.len() {
            let (v, t, b) = ids[j];
            x += v;
            y += v.checked_mul(t).expect("pair_credit y overflow");
            c += d_mul(v, b);
            let (dot, _sq, len) = data(x, y);
            list.push((
                x, y, c, i as isize, j as isize,
                u_mul(r, tbl.g(k, dot, len)),
                u_mul(r, tbl.g(k - 1, dot, len)),
                len,
            ));
        }
    }
    let mut extra = 0i128;
    for &(x, y, c, i, j, single, _, lambda) in &list {
        for &(a, b, e, l, h, _, pre, _) in &list {
            if i >= 0 && l >= 0 && l <= j && i <= h {
                continue;
            }
            let mut gain = single + pre - c - e;
            if gain <= extra {
                continue;
            }
            if x != 0 && a != 0 {
                let (dot, sq, _) = data(x + 2 * a, y + 2 * b);
                for &(slope, intercept) in dual {
                    let shift = u_mul(lambda, slope);
                    let z2 = sq + u_mul(shift, shift) + 2 * u_mul(dot, shift);
                    let len = root(z2) + 1;
                    let bound = tbl.g(k - 1, dot + shift, len) + u_mul(lambda, intercept + 2) + 1;
                    gain = gain.min(-div_f(-u_mul(r, bound), 2) - c - e);
                    if gain <= extra {
                        break;
                    }
                }
            }
            if gain > extra {
                extra = gain;
            }
        }
    }
    (budget - extra).max(0)
}

fn strip_i256(d: i128, a_hi: i128, r: i128, t: i128, first: bool) -> I256 {
    let w_hi = sin_h(d);
    let w = sin_l(a_hi);
    let k = 1_333_333i128;
    let raw = |x: i128| -> i128 { h_div(h_div(S, r) - d_mul(x, if x < 0 { a_hi } else { d }), w) };
    let cone = |x: i128| -> i128 { h_div(w_hi, r) + u_mul(k, h_div(a_hi, r) - x) };
    assert!(l_div(d, w) < k && h_div(a_hi, w) < k);
    assert!(raw(-S) < 3 * S && 3 * t.abs() < S);
    let a = S.min(l_div(2 * r, u_mul(800_000, a_hi) + u_mul(600_000, w_hi)) - 800_000);
    let h = l_div(l_div(r, 900_000) - u_mul(800_000, a_hi), w_hi);
    if first {
        assert!(h > 0 && a > 0);
        let g = u_mul(800_000, a_hi) + u_mul(600_000, w_hi);
        assert!(d_mul(2 * r, l_div(4 * w, 3 * S) - a_hi) > u_mul(g, g));
        assert!(w > u_mul(800_000, u_mul(r, h_div(2 * S, 3_240_000)) + a_hi));
    }
    let limit = |x: i128| -> i128 {
        if !first || x < 850_000 {
            return 5 * S;
        }
        let mut lo = 0i128;
        let mut hi = d_mul(800_000, x);
        let works = |y: i128| -> bool {
            let z = d_mul(800_000, x) + d_mul(h, y);
            let sq = u_mul(x, x) + u_mul(y, y) - d_mul(z, z);
            d_mul(a, z) - u_mul(sin_h(a), root(sq.max(0)) + 1) > 2 * S - x
        };
        if !works(hi) {
            return 5 * S;
        }
        while hi - lo > 1 {
            let m = div_f(lo + hi, 2);
            if works(m) {
                hi = m;
            } else {
                lo = m;
            }
        }
        hi
    };
    let mut sum = I256::ZERO;
    let step = 2_500i128;
    let step256 = I256::from_i128(step);
    let mut lv = limit(-S);
    let mut x = -S;
    while x < S {
        let x2 = x + step;
        let rv = limit(x2);
        let mut best: Option<I256> = None;
        for &(y, y2) in &[(raw(x), raw(x2)), (cone(x), cone(x2)), (lv, rv)] {
            if y == 5 * S || y2 == 5 * S {
                continue;
            }
            assert!(y >= 0 && y2 >= 0);
            let f = x * S + t * y;
            let g = x2 * S + t * y2;
            if t < 0 && (f < 0 || g < 0) {
                best = Some(I256::ZERO);
                break;
            }
            let b = I256::from_i128(f.max(0));
            let c = I256::from_i128(g.max(0));
            let val = b.add(c).mul(b.mul(b).add(c.mul(c)));
            best = Some(match best {
                None => val,
                Some(bv) => {
                    if t > 0 { val.min(bv) } else { val.max(bv) }
                }
            });
        }
        sum = sum.add(step256.mul(best.expect("strip chord missing")));
        lv = rv;
        x = x2;
    }
    sum
}

fn central(
    tbl: &Tables,
    cfg: &Cfg,
    dual3: &[(i128, i128)],
    dual5: &[(i128, i128)],
    l: [i128; 4],
    h: [i128; 4],
) -> (i128, i128, i128, I256, I256, I256) {
    let [u, v, p, q] = l;
    let [a_hi, v_hi, p_hi, q_hi] = h;
    let tilt = if cfg.split == 4 { -250_000i128 } else { -90_000i128 };
    let aa = Arm::shear(u, a_hi, 1, 3, 0, 1, cfg.b_bound);
    let bb = Arm::shear(v, v_hi, -1, 5, 0, 1, cfg.b_bound);
    let g = build_geo(tbl, cfg, &aa, &bb, 800_000);
    let top = build_rows(&g, p_hi, q_hi);
    let (big_n, w) = tilted(&top.h, tilt);
    let a = pair_credit(tbl, dual3, 3, u, a_hi, 1, p_hi, &top.a, &top.b, &g.e, &w);
    let b = pair_credit(tbl, dual5, 5, v, v_hi, -1, q_hi, &top.b, &top.a, &g.e, &w);
    let save = a + b;
    assert!(5 * save < 4 * big_n, "tangent rescaling domain failed");
    let n256 = I256::from_i128(big_n);
    let four_n = I256::from_i128(4 * big_n);
    let denom = four_n.sub(I256::from_i128(save));
    let lower = n256.mul(four_n.pow(4)).div_floor(denom.pow(4));
    let first = cfg.split == 5;
    let m = strip_i256(v, v_hi, q, -tilt, first).sub(strip_i256(u, a_hi, p, tilt, first));
    let s_p30 = I256::from_i128(S + 30);
    let s9 = I256::from_i128(S).pow(9);
    let upper = m.mul(s_p30.pow(4)).neg().div_floor(I256::from_i128(-tilt).mul(s9)).neg();
    let gap = lower.sub(I256::from_i128(8).mul(upper));
    (big_n, a, b, lower, upper, gap)
}

// ---------------------------------------------------------------------------
// CLI & Controls
// ---------------------------------------------------------------------------

fn run_control(tbl: &Tables, name: &str) {
    let mut cfg = Cfg::base(6);
    let l_ok = [0i128, 100_000, 349_650, 800_000, 0];
    let h_ok = [100_000i128, 187_500, 494_088, 900_000, 100_000];
    match name {
        "--control" => {
            assert!(check_box(tbl, &cfg, l_ok, h_ok, 8).unwrap() > 0);
            let gap = check_box(tbl, &cfg, l_ok, h_ok, 30).unwrap();
            if gap <= 0 {
                eprintln!("UNRESOLVED 30M {:?} to {:?} gap={}", l_ok, h_ok, gap);
                process::exit(1);
            }
            panic!("unexpected control pass: --control gap={}", gap);
        }
        "--control-radius" => {
            let l = [0, 100_000, 494_088, 800_000, 0];
            let h = [100_000, 187_500, 638_526, 900_000, 100_000];
            assert!(check_box(tbl, &cfg, l, h, 8).unwrap() > 0);
            let mut l_mut = l;
            l_mut[3] = 500_000;
            let gap = check_box(tbl, &cfg, l_mut, h, 8).unwrap();
            if gap <= 0 {
                eprintln!("UNRESOLVED rho_min=0.50 {:?} to {:?} gap={}", l_mut, h, gap);
                process::exit(1);
            }
            panic!("unexpected control pass: --control-radius gap={}", gap);
        }
        "--control-W" => {
            let l = [125_000, 275_000, 623_916, 950_000, 50_000];
            let h = [150_000, 318_750, 703_684, 1_000_000, 100_000];
            assert!(check_box(tbl, &cfg, l, h, 8).unwrap() > 0);
            cfg.b_bound = 500_000;
            let gap = check_box(tbl, &cfg, l, h, 8).unwrap();
            if gap <= 0 {
                eprintln!("UNRESOLVED W=0.50 {:?} to {:?} gap={}", l, h, gap);
                process::exit(1);
            }
            panic!("unexpected control pass: --control-W gap={}", gap);
        }
        "--control-no-cap" => {
            let l = [0, 100_000, 494_088, 800_000, 0];
            let h = [100_000, 187_500, 900_000, 900_000, 100_000];
            // With cap(A) active, p_hi is clamped to cap(0.10) ~ 0.638526 and passes.
            assert!(check_box(tbl, &cfg, l, h, 8).unwrap() > 0);
            cfg.drop_cap_a = true;
            let gap = check_box(tbl, &cfg, l, h, 8).unwrap();
            if gap <= 0 {
                eprintln!("UNRESOLVED drop_cap_A {:?} to {:?} gap={}", l, h, gap);
                process::exit(1);
            }
            panic!("unexpected control pass: --control-no-cap gap={}", gap);
        }
        "--control-rho070" => {
            let ok_l = [0, 100_000, 349_650, 900_000, 0];
            let ok_h = [50_000, 187_500, 494_088, 1_000_000, 100_000];
            let base_gap = check_box(tbl, &cfg, ok_l, ok_h, 8).unwrap();
            assert!(base_gap > 0, "baseline rho_min=0.90 failed: {}", base_gap);
            let mut mut_l = ok_l;
            mut_l[3] = 700_000;
            let gap = check_box(tbl, &cfg, mut_l, ok_h, 8).unwrap();
            if gap <= 0 {
                eprintln!("UNRESOLVED rho_min=0.70 {:?} to {:?} gap={}", mut_l, ok_h, gap);
                process::exit(1);
            }
            panic!("unexpected control pass: --control-rho070 gap={}", gap);
        }
        "--control-k1" => {
            let l = [0, 100_000, 494_088, 800_000, 0];
            let h = [100_000, 187_500, 638_526, 900_000, 100_000];
            assert!(check_box(tbl, &cfg, l, h, 8).unwrap() > 0);
            cfg.k_override = Some(1_000_000);
            let gap = check_box(tbl, &cfg, l, h, 8).unwrap();
            if gap <= 0 {
                eprintln!("UNRESOLVED k=1.0 {:?} to {:?} gap={}", l, h, gap);
                process::exit(1);
            }
            panic!("unexpected control pass: --control-k1 gap={}", gap);
        }
        "--control-pmin" => {
            let l = [0, 100_000, 0, 800_000, 0];
            let h = [100_000, 187_500, 494_088, 900_000, 100_000];
            assert!(check_box(tbl, &cfg, l, h, 8).unwrap() > 0);
            cfg.p_min_num = 20;
            cfg.p_min_den = 100;
            let gap = check_box(tbl, &cfg, l, h, 8).unwrap();
            if gap <= 0 {
                eprintln!("UNRESOLVED p_min=0.20(1+u) {:?} to {:?} gap={}", l, h, gap);
                process::exit(1);
            }
            panic!("unexpected control pass: --control-pmin gap={}", gap);
        }
        "--control-ball" => {
            let l = [0, 100_000, 349_650, 900_000, 0];
            let h = [50_000, 187_500, 494_088, 1_000_000, 100_000];
            assert!(check_box(tbl, &cfg, l, h, 8).unwrap() > 0);
            cfg.early_half = 700_000; // early ball diameter 1.175 -> 1.40
            let gap = check_box(tbl, &cfg, l, h, 8).unwrap();
            if gap <= 0 {
                eprintln!("UNRESOLVED early_ball=1.40 {:?} to {:?} gap={}", l, h, gap);
                process::exit(1);
            }
            panic!("unexpected control pass: --control-ball gap={}", gap);
        }
        "--control-gap0" => {
            assert!(strictly_accepts(Some(1)));
            assert!(!strictly_accepts(Some(0)), "Decision 6 violation: gap=0 accepted");
            assert!(!strictly_accepts(Some(-1)));
            eprintln!("REJECTED gap=0 tie (Decision 6 strict > enforced)");
            process::exit(1);
        }
        other => panic!("unknown control: {}", other),
    }
}

fn main() {
    let args: Vec<String> = env::args().collect();
    let tbl = Tables::new();

    // Global derivative sanity checks (mirroring shear.js:242-251)
    {
        let c = 792_600i128;
        for (m, d) in [(0i128, 200_000i128), (1, 550_000), (2, 600_000)] {
            assert!((m * S + 2 * c) * d * sin_h(c) < (m * S * c + 2 * c * c - S * S) * sin_l(d));
        }
        assert!(3 * 89_800i128 * 89_800 * (S * S - 50_000 * 50_000) > 4 * 50_000 * 50_000 * S * S);
        assert!(792_600i128 * 792_600 * S * S > 1_299_800 * 1_299_800 * (S * S - 792_600 * 792_600));
    }

    if args.len() == 2 && args[1].starts_with("--control") {
        run_control(&tbl, &args[1]);
        return;
    }

    let split: u32 = if args.len() >= 2 {
        match args[1].as_str() {
            "4" => 4,
            "5" => 5,
            "6" => 6,
            _ => {
                eprintln!("usage: shear_rs [4|5|6] [angles|free|prefix|opposed|span|join|pair] | --control*");
                process::exit(2);
            }
        }
    } else {
        6
    };
    if args.len() > 3 {
        eprintln!("usage: shear_rs [4|5|6] [angles|free|prefix|opposed|span|join|pair] | --control*");
        process::exit(2);
    }

    let mut cfg = Cfg::base(split);
    if args.len() == 3 {
        let mode = args[2].as_str();
        match mode {
            "angles" => cfg.angles = true,
            "free" => cfg.free = true,
            "prefix" if split != 6 => cfg.prefix = true,
            "opposed" if split != 6 => {
                cfg.opposed = true;
                cfg.prefix = true;
            }
            "span" if split != 6 => cfg.span = true,
            "join" if split != 6 => {
                cfg.join = true;
                cfg.span = true;
            }
            "pair" if split != 6 => {
                cfg.paired = true;
                cfg.span = true;
            }
            _ => {
                eprintln!("invalid mode '{}' for split {}", mode, split);
                process::exit(2);
            }
        }
    }

    if cfg.paired {
        let dual3 = dual_grid(3);
        let dual5 = dual_grid(5);
        let base_box = if split == 4 {
            [450_000i128, 450_000, 720_000, 830_000]
        } else {
            [450_000, 450_000, 800_000, 800_000]
        };
        let delta = if split == 4 { 5_000i128 } else { 180i128 };
        for z in [0i128, delta] {
            let l = [base_box[0] - z, base_box[1] - z, base_box[2] - z, base_box[3] - z];
            let h = [base_box[0] + z, base_box[1] + z, base_box[2] + z, base_box[3] + z];
            let (big_n, a, b, lower, upper, gap) = central(&tbl, &cfg, &dual3, &dual5, l, h);
            println!("{} {} {} {} {} {} {}", z, big_n, a, b, lower, upper, gap);
            assert!(gap > I256::ZERO, "Decision 6: pair gap must be strictly > 0");
        }
    } else if cfg.join {
        for (ca, cb, start, end, g) in [
            (910_000i128, 910_000i128, 0i128, 850_000i128, -400_000i128),
            (0, 850_000, 730_000, 880_000, -400_000),
            (0, 850_000, 880_000, 930_000, -750_000),
        ] {
            println!("side {} {} {}", cb, g, prove(&tbl, &cfg, start, S, true, g, S, 0, ca, cb));
            if end != 880_000 {
                println!("side {} {} {}", cb, -S, prove(&tbl, &cfg, end, S, true, -S, S, 0, ca, cb));
            }
            narrow(&tbl, &cfg, end, 800_000, div_f(S + g, 2), false, ca, cb, start, 0);
        }
    } else if cfg.span {
        let four = split == 4;
        let cases = [
            (910i128, 910i128, 0i128, 0i128, 800i128),
            (0, 850, 730, 0, 800),
            (0, 800, 600, 0, 240),
            (0, 800, 0, 0, 50),
            (0, 850, 0, 0, 130),
            (0, 910, 0, 0, if four { 400 } else { 260 }),
            (0, 0, 750, 750, 800),
        ];
        for (a, b, u, v, v_hi) in cases {
            narrow(&tbl, &cfg, 850_000, v_hi * 1_000, 100_000, false, a * 1_000, b * 1_000, u * 1_000, v * 1_000);
        }
    } else if cfg.opposed {
        for (m, z) in [(0i128, 280_000i128), (1, 550_000), (2, 140_000)] {
            assert!((m * S + 1_600_000) * 600_000 * z <= (800_000 * m + 280_000) * S * sin_l(z));
        }
        assert!(3 * 1_333_333 < 4 * S);
        narrow(&tbl, &cfg, 850_000, if split == 4 { 100_000 } else { 110_000 }, 100_000, false, 0, 0, 0, 0);
        narrow(&tbl, &cfg, 850_000, if split == 4 { 140_000 } else { 120_000 }, 100_000, true, 0, 0, 0, 0);
    } else if cfg.prefix {
        let boxes: &[(i128, i128)] = if split == 4 {
            &[
                (150_000, 0), (200_000, -100_000), (300_000, -300_000),
                (400_000, -400_000), (500_000, -600_000), (600_000, -700_000),
            ]
        } else {
            &[(300_000, 0), (400_000, -100_000), (500_000, -200_000)]
        };
        for &(v, g) in boxes {
            println!("prefix {} {} {}", v, g, prove(&tbl, &cfg, 0, S, true, g, S, v, 0, 0));
        }
    } else if cfg.free {
        let boxes: &[(i128, i128, i128)] = if split == 5 {
            &[
                (990_000, 400_000, -S), (950_000, 600_000, -S),
                (800_000, 400_000, 0), (750_000, 500_000, 0),
            ]
        } else {
            &[
                (950_000, 700_000, -S), (900_000, 750_000, -S),
                (800_000, 700_000, 0), (750_000, 750_000, 0),
            ]
        };
        for &(u, v, g) in boxes {
            assert!(3 * tbl.g(3, -u, S) < S);
            println!("free {} {} {}", v, g, prove(&tbl, &cfg, u, S, true, g, S, v, 0, 0));
        }
    } else if cfg.angles {
        for (left, right, g) in [
            (-450_000i128, -50_000i128, -800_000i128),
            (-50_000, 0, -500_000),
            (0, 850_000, 0),
            (850_000, S, -800_000),
        ] {
            println!("side {} {}", g, prove(&tbl, &cfg, left, right, true, g, S, 100_000, 0, 0));
        }
        println!("shear 100000 250000 {}", prove(&tbl, &cfg, -50_000, 0, false, 100_000, 250_000, 100_000, 0, 0));
        for i in 0..9i128 {
            println!(
                "shear 100000 500000 {}",
                prove(&tbl, &cfg, i * 100_000, 850_000.min((i + 1) * 100_000), false, 100_000, 500_000, 100_000, 0, 0)
            );
        }
    } else {
        for i in 0..7i128 {
            println!(
                "{}",
                prove(&tbl, &cfg, i * 100_000, 650_000.min((i + 1) * 100_000), false, 0, 100_000, 100_000, 0, 0)
            );
        }
    }
}
