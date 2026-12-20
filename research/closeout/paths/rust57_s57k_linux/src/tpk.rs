//! Clean-room exact i128/U256 two-pivot kernel for S57k (5+7 domain theorems).
//!
//! Adapted from `research/closeout/paths/rust66_r10deps/src/tpk.rs` (kept untouched).
//! Extensions for S57k:
//!   - Overflow-proof Chebyshev table builder using outward-rounded fixed-point scale 2^64
//!     (supports G_j = C_j for j in {2, 3, 4, 5, 6, 8} without I256 overflow).
//!   - Exact `g4_enc(u)` enclosure for `G_4(u) = (1 + sqrt((1+u)/2))^2 / 4`.
//!   - Arbitrary suffix order `j` in `Pivot` (`make_pivot_j`, `make_pivot_actual_j`).
//!   - Native `u128` bit-shift fast path in `muld`/`mulu` at `S = 2^40`.
//!
//! Strict outward rounding everywhere (floor for lower bounds, ceil for upper bounds),
//! exact integer square roots, zero floating point in any deciding comparison.

use crate::u256::{
    div_ceil_i128, div_floor_i128, isqrt_u128, mul_div_ceil_i128, mul_div_floor_i128, BSCALE, I256,
    U256,
};
use std::sync::OnceLock;

pub const S_BITS: u32 = 40;
pub const S: i128 = 1i128 << S_BITS;
pub const S2: i128 = S * S;
pub const KT: i128 = 1i128 << 14; // G table spacing 1/KT

#[inline]
pub fn rat_lo(num: i128, den: i128) -> i128 {
    assert!(den > 0);
    mul_div_floor_i128(num, S, den)
}

#[inline]
pub fn rat_hi(num: i128, den: i128) -> i128 {
    assert!(den > 0);
    mul_div_ceil_i128(num, S, den)
}

/// Convert a box coordinate at BSCALE (2^48) outward to S (2^40).
#[inline]
pub fn b_lo(x: i128) -> i128 {
    div_floor_i128(x, 1i128 << 8)
}

#[inline]
pub fn b_hi(x: i128) -> i128 {
    div_ceil_i128(x, 1i128 << 8)
}

#[inline]
pub fn box_rat_lo(num: i128, den: i128) -> i128 {
    assert!(den > 0);
    mul_div_floor_i128(num, BSCALE, den)
}

#[inline]
pub fn box_rat_hi(num: i128, den: i128) -> i128 {
    assert!(den > 0);
    mul_div_ceil_i128(num, BSCALE, den)
}

#[inline]
pub fn muld(a: i128, b: i128) -> i128 {
    let au = a.unsigned_abs();
    let bu = b.unsigned_abs();
    if au <= (1u128 << 63) && bu <= (1u128 << 63) {
        let p = au * bu;
        let q = (p >> S_BITS) as i128;
        let neg = (a < 0) ^ (b < 0);
        if !neg || p == 0 {
            return q;
        }
        let rem = p & ((S as u128) - 1);
        return if rem == 0 { -q } else { -q - 1 };
    }
    mul_div_floor_i128(a, b, S)
}

#[inline]
pub fn mulu(a: i128, b: i128) -> i128 {
    -muld(-a, b)
}

#[inline]
pub fn divd(a: i128, b: i128) -> i128 {
    assert!(b > 0);
    mul_div_floor_i128(a, S, b)
}

#[inline]
pub fn divu(a: i128, b: i128) -> i128 {
    assert!(b > 0);
    mul_div_ceil_i128(a, S, b)
}

#[inline]
pub fn isqrt_u256(n: U256) -> U256 {
    if n.0[2] == 0 && n.0[3] == 0 {
        let v = (n.0[0] as u128) | ((n.0[1] as u128) << 64);
        return U256::from_u128(isqrt_u128(v));
    }
    if n.is_zero() {
        return U256::ZERO;
    }
    let bl = n.bit_len();
    let shift = (bl + 1) / 2;
    let mut x = U256::ONE.shl(shift);
    loop {
        let q = n.div_floor(x);
        let y = x.add(q).shr1();
        if y.ge(x) {
            return x;
        }
        x = y;
    }
}

#[inline]
pub fn sqd(x: i128) -> i128 {
    assert!(x >= 0);
    if let Some(n) = (x as u128).checked_mul(S as u128) {
        isqrt_u128(n) as i128
    } else {
        isqrt_u256(U256::mul_u128_u128(x as u128, S as u128)).to_u128_checked() as i128
    }
}

#[inline]
pub fn squ(x: i128) -> i128 {
    assert!(x >= 0);
    if let Some(n) = (x as u128).checked_mul(S as u128) {
        let r = isqrt_u128(n);
        return (if r * r == n { r } else { r + 1 }) as i128;
    }
    squ_wide(x)
}

/// Ceil(sqrt(x * S)) without overflowing for large x.
#[inline]
pub fn squ_wide(x: i128) -> i128 {
    assert!(x >= 0);
    let n = U256::mul_u128_u128(x as u128, S as u128);
    let r = isqrt_u256(n);
    if r.mul(r).eq(&n) {
        r.to_u128_checked() as i128
    } else {
        (r.to_u128_checked() + 1) as i128
    }
}

#[inline]
pub fn norm2_hi(x: i128, y: i128) -> i128 {
    let xu = x.unsigned_abs();
    let yu = y.unsigned_abs();
    if xu <= (1u128 << 62) && yu <= (1u128 << 62) {
        let n2 = xu * xu + yu * yu;
        let r = isqrt_u128(n2);
        return (if r * r == n2 { r } else { r + 1 }) as i128;
    }
    let n2 = U256::mul_u128_u128(xu, xu).add(U256::mul_u128_u128(yu, yu));
    let ru = isqrt_u256(n2).to_u128_checked();
    (if U256::mul_u128_u128(ru, ru) == n2 { ru } else { ru + 1 }) as i128
}

// ---------------------------------------------------------------- G_j = C_j tables (j = 2,3,4,5,6,8)

const Q_BITS: u32 = 64; // high-precision internal scale for Chebyshev table construction
const Q: u128 = 1u128 << Q_BITS;

/// Outward-rounded product of two signed intervals at scale Q = 2^64.
/// Pure u64 limb shift (zero division!) — 1000x faster than `div_rem_u128`.
#[inline]
fn qmul_enc(a: (i128, i128), b: (i128, i128)) -> (i128, i128) {
    let p_lo = |x: i128, y: i128| -> i128 {
        let neg = (x < 0) ^ (y < 0);
        let p = U256::mul_u128_u128(x.unsigned_abs(), y.unsigned_abs());
        // Exact floor(p / 2^64) = p.0[1] | (p.0[2] << 64), remainder = p.0[0]
        assert!(p.0[3] == 0 && (p.0[2] >> 63) == 0, "qmul_enc overflow");
        let qu = (p.0[1] as u128) | ((p.0[2] as u128) << 64);
        if !neg || p.is_zero() {
            i128::try_from(qu).expect("qmul_enc + overflow")
        } else if p.0[0] == 0 {
            -i128::try_from(qu).expect("qmul_enc - overflow")
        } else {
            -i128::try_from(qu + 1).expect("qmul_enc - overflow")
        }
    };
    let p_hi = |x: i128, y: i128| -> i128 { -p_lo(-x, y) };
    let l = p_lo(a.0, b.0).min(p_lo(a.0, b.1)).min(p_lo(a.1, b.0)).min(p_lo(a.1, b.1));
    let h = p_hi(a.0, b.0).max(p_hi(a.0, b.1)).max(p_hi(a.1, b.0)).max(p_hi(a.1, b.1));
    (l, h)
}

/// Outward-rounded interval enclosure of `T_j(h / S)` at scale Q = 2^64, for ANY `j >= 0`.
pub fn cheb_q_enc(j: u32, h: i128) -> (i128, i128) {
    assert!(0 <= h && h <= S);
    if j == 0 {
        let q = Q as i128;
        return (q, q);
    }
    // Scale h from S = 2^40 to Q = 2^64 (exact shift left by 24!)
    let hq = h << (Q_BITS - S_BITS);
    if j == 1 {
        return (hq, hq);
    }
    let mut prev = (Q as i128, Q as i128);
    let mut cur = (hq, hq);
    let two_h = (2 * hq, 2 * hq);
    for _ in 0..(j - 1) {
        let prod = qmul_enc(two_h, cur);
        let next = (prod.0 - prev.1, prod.1 - prev.0);
        prev = cur;
        cur = next;
    }
    cur
}

fn pow_s_ratio_ceil(h: i128, j: u32) -> i128 {
    // Ceil(S * (h / S)^j) using exact outward rounding at scale S.
    let mut hi = S;
    for _ in 0..j {
        hi = mulu(hi, h);
    }
    hi.min(S)
}

fn branch_start(j: u32) -> i128 {
    let s2u = U256::from_u128(S2 as u128);
    match j {
        3 => S / 2,
        4 => {
            let mut h = isqrt_u128((S2 as u128) / 2) as i128;
            while 2 * h * h < S2 {
                h += 1;
            }
            h
        }
        5 => {
            let five_s2 = s2u.mul_u64(5);
            let rt = isqrt_u256(five_s2).to_u128_checked() as i128;
            let mut h = (S + rt) / 4;
            loop {
                let lhs = 4 * h - S;
                if lhs > 0 {
                    let lhs2 = U256::mul_u128_u128(lhs as u128, lhs as u128);
                    if lhs2.ge(five_s2) {
                        break;
                    }
                }
                h += 1;
            }
            h
        }
        6 => {
            // cos(pi/6) = sqrt(3)/2: ceil(sqrt(3*S^2/4))
            let three_s2 = s2u.mul_u64(3);
            let n = three_s2.div_ceil(U256::from_u128(4));
            let mut h = isqrt_u256(n).to_u128_checked() as i128;
            while U256::mul_u128_u128(h as u128, h as u128).mul_u64(4).lt(three_s2) {
                h += 1;
            }
            h
        }
        8 => {
            // cos(pi/8) = sqrt((2 + sqrt(2))/4)
            let rt2_hi = isqrt_u256(s2u.mul_u64(2)).to_u128_checked() as i128 + 1;
            let inner = (2 * S + rt2_hi) / 4;
            let mut h = squ(inner);
            // Verify strictly: (4*(h/S)^2 - 2)^2 >= 2 and 2*(h/S)^2 >= 1
            loop {
                let h2_lo = muld(h, h);
                let d_lo = 4 * h2_lo - 2 * S;
                if d_lo > 0 && muld(d_lo, d_lo) >= 2 * S {
                    break;
                }
                h += 1;
            }
            h
        }
        _ => panic!("unsupported G_j index {}", j),
    }
}

fn make_table(j: u32) -> Vec<i128> {
    let hb = branch_start(j);
    let mut out = Vec::with_capacity((2 * KT + 1) as usize);
    let mut h = hb;
    let q_step = (Q as i128) / KT; // exact since KT = 2^14 divides Q = 2^64!
    assert!((Q as i128) % KT == 0);
    for k in -KT..=KT {
        let tgt = k * q_step; // exact target k/KT at scale Q = 2^64
        // Use lower bound of T_j(h/S): only stop when T_j(h/S)_lo >= k/KT!
        // Note: if k == KT, h = S and output is S.
        if k == KT {
            out.push(S);
            continue;
        }
        if cheb_q_enc(j, h).0 < tgt {
            let mut a = h;
            let mut b = S;
            while a + 1 < b {
                let m = a + (b - a) / 2;
                if cheb_q_enc(j, m).0 < tgt {
                    a = m;
                } else {
                    b = m;
                }
            }
            h = b;
        }
        // Assert outward soundness: T_j(h/S)_lo >= k/KT (or h == S)
        assert!(h == S || cheb_q_enc(j, h).0 >= tgt, "cheb table j={} k={} failed", j, k);
        out.push(pow_s_ratio_ceil(h, j));
    }
    out
}

static TAB3: OnceLock<Vec<i128>> = OnceLock::new();
static TAB4: OnceLock<Vec<i128>> = OnceLock::new();
static TAB5: OnceLock<Vec<i128>> = OnceLock::new();
static TAB6: OnceLock<Vec<i128>> = OnceLock::new();
static TAB8: OnceLock<Vec<i128>> = OnceLock::new();

#[inline]
pub fn g_up(j: u32, x: i128) -> i128 {
    if x >= S {
        return S;
    }
    if j == 1 {
        return x.max(0);
    }
    if j == 2 {
        return if x <= -S { 0 } else { div_ceil_i128(S + x, 2) };
    }
    let tab = match j {
        3 => TAB3.get_or_init(|| make_table(3)),
        4 => TAB4.get_or_init(|| make_table(4)),
        5 => TAB5.get_or_init(|| make_table(5)),
        6 => TAB6.get_or_init(|| make_table(6)),
        8 => TAB8.get_or_init(|| make_table(8)),
        _ => panic!("unsupported G_j index {}", j),
    };
    let mut k = mul_div_ceil_i128(x, KT, S);
    if k >= KT {
        return S;
    }
    if k < -KT {
        k = -KT;
    }
    tab[(k + KT) as usize]
}

#[inline]
pub fn c_up(j: u32, x: i128) -> i128 {
    g_up(j, x)
}

/// Exact enclosure (lo, hi) scaled by S of G_3(c) = z^3, T_3(z) = c, z in [1/2, 1].
pub fn g3_enc(c: i128) -> (i128, i128) {
    if c >= S {
        return (S, S);
    }
    if c <= -S {
        return (S / 8, div_ceil_i128(S, 8));
    }
    let mut a = S / 2;
    let mut b = S;
    let s2u = U256::from_u128(S2 as u128);
    let tgt = I256 {
        neg: c < 0,
        mag: s2u.mul(U256::from_u128(c.unsigned_abs())),
    };
    let t3 = |m: i128| -> I256 {
        let mu = U256::from_u128(m as u128);
        let m3_4 = mu.mul(mu).mul(mu).mul_u64(4);
        let s2m_3 = s2u.mul(mu).mul_u64(3);
        I256 { neg: false, mag: m3_4 }.sub(I256 { neg: false, mag: s2m_3 })
    };
    while a + 1 < b {
        let m = (a + b) / 2;
        if t3(m).lt(tgt) || (t3(m).neg == tgt.neg && t3(m).mag == tgt.mag) {
            a = m;
        } else {
            b = m;
        }
    }
    let au = U256::from_u128(a as u128);
    let bu = U256::from_u128(b as u128);
    let lo = au.mul(au).mul(au).div_floor(s2u).to_u128_checked() as i128;
    let hi = bu.mul(bu).mul(bu).div_ceil(s2u).to_u128_checked() as i128;
    (lo, hi)
}

/// Exact enclosure (lo, hi) scaled by S of G_4(u) = (1 + sqrt((1+u)/2))^2 / 4, u in [-1, 1].
#[inline]
pub fn g4_enc(u: i128) -> (i128, i128) {
    let sp_lo = div_floor_i128((S + u).max(0), 2);
    let sp_hi = div_ceil_i128((S + u).max(0), 2).min(S);
    let r_lo = sqd(sp_lo);
    let r_hi = squ(sp_hi).min(S);
    let t_lo = S + r_lo;
    let t_hi = S + r_hi;
    let lo = muld(t_lo, t_lo) / 4;
    let hi = div_ceil_i128(mulu(t_hi, t_hi), 4).min(S);
    (lo, hi)
}

/// Exact lower bound of G_j(u) for j in {2, 3, 4} (used in `e28high` radius lower bounds).
pub fn g_lo_box(j: u32, u: i128) -> i128 {
    match j {
        2 => div_floor_i128((S + u).max(0), 2),
        3 => g3_enc(u).0,
        4 => g4_enc(u).0,
        _ => panic!("unsupported g_lo_box index {}", j),
    }
}

/// Exact upper bound of G_j(u) for j in {2, 3, 4}.
pub fn g_hi_box(j: u32, u: i128) -> i128 {
    match j {
        2 => div_ceil_i128((S + u).max(0), 2).min(S),
        3 => g3_enc(u).1,
        4 => g4_enc(u).1,
        _ => g_up(j, u),
    }
}

/// Exact T_8 branch helper: `g8_up(x)` is already exact via `g_up(8, x)`.
/// Also exposes exact `cheb_t_enc(j, a)` at scale S for penultimate-turn interval tests (`k=1,2`).
#[inline]
pub fn cheb_t_s_enc(j: u32, a: i128) -> (i128, i128) {
    let (lo_q, hi_q) = cheb_q_enc(j, a.max(0).min(S));
    let shift = (Q_BITS - S_BITS) as u32;
    let lo = div_floor_i128(lo_q, 1i128 << shift);
    let hi = div_ceil_i128(hi_q, 1i128 << shift);
    (lo.max(-S), hi.min(S))
}

// ---------------------------------------------------------------- arc maxima

#[derive(Clone, Copy, Debug)]
pub struct Arc {
    pub c0: i128,
    pub c1: i128,
    pub s0: (i128, i128),
    pub s1: (i128, i128),
    pub slo: i128,
    pub shi: i128,
}

impl Arc {
    pub fn new(c0: i128, c1: i128) -> Self {
        assert!(-S <= c0 && c0 <= c1 && c1 <= S);
        let c0_sq_hi = mulu(c0, c0);
        let c0_sq_lo = muld(c0, c0);
        let c1_sq_hi = mulu(c1, c1);
        let c1_sq_lo = muld(c1, c1);
        let s0 = (sqd((S - c0_sq_hi).max(0)), squ((S - c0_sq_lo).max(0)));
        let s1 = (sqd((S - c1_sq_hi).max(0)), squ((S - c1_sq_lo).max(0)));
        let m_hi = c0_sq_hi.max(c1_sq_hi);
        let n_lo = if c0 <= 0 && 0 <= c1 { 0 } else { c0_sq_lo.min(c1_sq_lo) };
        let slo = sqd((S - m_hi).max(0));
        let shi = squ((S - n_lo).max(0));
        Arc { c0, c1, s0, s1, slo, shi }
    }

    /// Upper bound of max over c in [c0, c1] of c*px + sqrt(1-c^2)*py (all scaled by S).
    pub fn up(&self, px: i128, py: i128) -> i128 {
        let px2 = U256::mul_u128_u128(px.unsigned_abs(), px.unsigned_abs());
        let py2 = U256::mul_u128_u128(py.unsigned_abs(), py.unsigned_abs());
        let n2 = px2.add(py2);
        let r_val = isqrt_u256(n2).to_u128_checked() as i128;
        let r = if U256::mul_u128_u128(r_val as u128, r_val as u128) == n2 {
            r_val
        } else {
            r_val + 1
        };
        let v0 = mulu(self.c0, px) + mulu(if py >= 0 { self.s0.1 } else { self.s0.0 }, py);
        let v1 = mulu(self.c1, px) + mulu(if py >= 0 { self.s1.1 } else { self.s1.0 }, py);
        if py <= 0 {
            return v0.max(v1).min(r);
        }
        let s2u = U256::from_u128(S2 as u128);
        let lhs = px2.mul(s2u);
        let c1 = self.c1;
        let c0 = self.c0;
        let ge1 = if c1 <= 0 && 0 <= px {
            true
        } else if px >= 0 {
            lhs.ge(U256::mul_u128_u128(c1.unsigned_abs(), c1.unsigned_abs()).mul(n2))
        } else if c1 >= 0 {
            false
        } else {
            lhs.le(U256::mul_u128_u128(c1.unsigned_abs(), c1.unsigned_abs()).mul(n2))
        };
        if ge1 {
            return v1.min(r);
        }
        let le0 = if c0 >= 0 && px <= 0 {
            true
        } else if px <= 0 {
            lhs.ge(U256::mul_u128_u128(c0.unsigned_abs(), c0.unsigned_abs()).mul(n2))
        } else if c0 <= 0 {
            false
        } else {
            lhs.le(U256::mul_u128_u128(c0.unsigned_abs(), c0.unsigned_abs()).mul(n2))
        };
        if le0 {
            return v0.min(r);
        }
        r
    }

    #[inline]
    pub fn low(&self, px: i128, py: i128) -> i128 {
        -self.up(-px, -py)
    }
}

// ---------------------------------------------------------------- pivots

#[derive(Clone, Copy, Debug)]
pub struct Pivot {
    pub arc: Arc,
    pub rlo: i128,
    pub rhi: i128,
    pub j: u32, // suffix order (n + 1 - depth)
}

impl Pivot {
    #[inline]
    pub fn sup(&self, mut x_up: i128, e_up: i128) -> i128 {
        if x_up > e_up {
            x_up = e_up;
        }
        let g = g_up(self.j, divu(x_up, e_up));
        mulu(mulu(self.rhi, e_up), g)
    }

    #[inline]
    pub fn dot_up(&self, x_up: i128) -> i128 {
        mulu(if x_up >= 0 { self.rhi } else { self.rlo }, x_up)
    }
}

/// Construct a pivot from axial cosine `[c0, c1]`, normalized ratio `[rho0, rho1]`,
/// pivot `depth` (2, 3, or 4), and arm length `arm_len` (5 for short, 7 for long).
pub fn make_pivot_j(c0: i128, c1: i128, rho0: i128, rho1: i128, depth: u32, arm_len: u32) -> Pivot {
    let arc = Arc::new(c0, c1);
    let rlo = muld(rho0, g_lo_box(depth, c0)).max(0);
    let rhi = mulu(rho1, g_hi_box(depth, c1)).min(S);
    Pivot { arc, rlo, rhi, j: arm_len + 1 - depth }
}

/// Construct a pivot with explicit actual radius bounds `[r0, r1]` and explicit suffix order `j`.
pub fn make_pivot_actual_j(c0: i128, c1: i128, r0: i128, r1: i128, j: u32) -> Pivot {
    Pivot { arc: Arc::new(c0, c1), rlo: r0.max(0), rhi: r1.min(S), j }
}

// ---------------------------------------------------------------- fans & meshes

#[inline]
pub fn gam_dot_up(g0: i128, g1: i128, py: i128) -> i128 {
    mulu(if py >= 0 { g1 } else { g0 }, py)
}

#[inline]
pub fn early_up(kap: i128, px: i128, e_up: i128) -> i128 {
    mul_div_ceil_i128(kap, px + e_up, 2 * S)
}

pub struct Fan {
    pub rays: Vec<(i128, i128, i128, i128, i128)>, // (px, py, E, X, Y)
    pub dets: Vec<i128>,
}

impl Fan {
    pub fn new(n: i128, ext: i128) -> Self {
        let mut rays = Vec::new();
        let mut u = n;
        while u >= -n - ext {
            let x = n * n - u * u;
            let y = 2 * n * u;
            let e = n * n + u * u;
            rays.push((-x * S, y * S, e * S, x, y));
            u -= 1;
        }
        let mut dets = Vec::with_capacity(rays.len() - 1);
        for w in rays.windows(2) {
            let a = w[0];
            let b = w[1];
            let d = (-a.3) * b.4 - a.4 * (-b.3);
            assert!(d != 0);
            dets.push(d.abs());
        }
        Fan { rays, dets }
    }
}

pub struct Cube {
    pub pts: Vec<(i128, i128, i128)>,
    pub tris: Vec<(usize, usize, usize)>,
    pub dets: Vec<i128>,
    pub norms: Vec<i128>,
}

impl Cube {
    pub fn new(z: i128) -> Self {
        use std::collections::BTreeMap;
        let mut faces: Vec<((i128, i128, i128), (i128, i128, i128), (i128, i128, i128))> =
            Vec::new();
        for axis in 0..3 {
            for &sgn in &[-z, z] {
                let o: Vec<usize> = (0..3).filter(|&k| k != axis).collect();
                let pt = |a: i128, b: i128| -> (i128, i128, i128) {
                    let mut v = [0i128; 3];
                    v[axis] = sgn;
                    v[o[0]] = a;
                    v[o[1]] = b;
                    (v[0], v[1], v[2])
                };
                for a in -z..z {
                    for b in -z..z {
                        let p = pt(a, b);
                        let q = pt(a + 1, b);
                        let r = pt(a, b + 1);
                        let s = pt(a + 1, b + 1);
                        faces.push((p, s, q));
                        faces.push((p, s, r));
                    }
                }
            }
        }
        let mut idx_map: BTreeMap<(i128, i128, i128), usize> = BTreeMap::new();
        for &(a, b, c) in &faces {
            idx_map.entry(a).or_insert(0);
            idx_map.entry(b).or_insert(0);
            idx_map.entry(c).or_insert(0);
        }
        let mut pts = Vec::with_capacity(idx_map.len());
        for (i, (k, v)) in idx_map.iter_mut().enumerate() {
            *v = i;
            pts.push(*k);
        }
        let mut tris = Vec::with_capacity(faces.len());
        let mut dets = Vec::with_capacity(faces.len());
        for &(a, b, c) in &faces {
            let d = a.0 * (b.1 * c.2 - b.2 * c.1) - a.1 * (b.0 * c.2 - b.2 * c.0)
                + a.2 * (b.0 * c.1 - b.1 * c.0);
            assert!(d != 0);
            tris.push((idx_map[&a], idx_map[&b], idx_map[&c]));
            dets.push(d.abs());
        }
        let norms = pts
            .iter()
            .map(|&(x, y, w)| {
                let n2 = ((x * x + y * y + w * w) as u128) * (S2 as u128);
                let r = isqrt_u128(n2);
                (if r * r == n2 { r } else { r + 1 }) as i128
            })
            .collect();
        Cube { pts, tris, dets, norms }
    }
}

pub fn cut_lower(oth: &Pivot, g1: i128, tn: i128, td: i128) -> i128 {
    if g1 >= 0 {
        return 0;
    }
    let b = muld(muld(oth.rlo, oth.arc.slo), -g1);
    if b <= 0 {
        return 0;
    }
    let c0 = oth.arc.c0;
    let p = muld(if c0 >= 0 { oth.rlo } else { oth.rhi }, c0).min(S);
    let xn = tn * p + td * b;
    let c = xn - tn * S;
    if c <= 0 {
        return 0;
    }
    let cu = U256::from_u128(c as u128);
    let c2 = cu.mul(cu);
    let c4 = c2.mul(c2);
    let d1 = U256::from_u128((td * td * tn) as u128);
    let bu = U256::from_u128(b as u128);
    let b2 = bu.mul(bu);
    let b3 = b2.mul(bu);
    let xnu = U256::from_u128(xn as u128);
    if c4.bit_len() + S_BITS <= 255 && xnu.bit_len() + b3.bit_len() <= 255 {
        let den1 = xnu.mul(b3);
        if den1.bit_len() + d1.bit_len() <= 255 {
            let num = c4.shl(S_BITS);
            let den = d1.mul(den1);
            return num.div_floor(den).to_u128_checked() as i128;
        }
    }
    let t1 = c4.div_floor(d1);
    let t2 = t1.div_floor(xnu);
    let b_s = b3.div_ceil(U256::from_u128(S as u128));
    t2.div_floor(b_s).to_u128_checked() as i128
}

/// 3-D volume moment test: strict `(lower 24 int T_-) * (lower Delta) > 81`.
pub fn volume_test(
    a: &Pivot,
    b: &Pivot,
    g0: i128,
    g1: i128,
    kap: i128,
    cube: &Cube,
    lam_cap: i128,
) -> bool {
    let garc = Arc::new(g0, g1);
    let dl = muld(muld(muld(a.rlo, b.rlo), muld(a.arc.slo, b.arc.slo)), garc.slo);
    if dl <= 0 {
        return false;
    }
    let cap_lam = lam_cap * S;
    let npts = cube.pts.len();
    let mut lam_buf = [0i128; 512];
    let mut mm_buf = [0i128; 512];
    assert!(npts <= lam_buf.len());
    let lam = &mut lam_buf[..npts];
    let mm = &mut mm_buf[..npts];
    for (i, &(vx, vy, vz)) in cube.pts.iter().enumerate() {
        let px = vx * S;
        let py = vy * S;
        let pz = vz * S;
        let ehi = cube.norms[i];
        let ua = a.arc.up(px, py);
        let ub = b.arc.up(px, garc.up(py, pz));
        let h = early_up(kap, px, ehi)
            .max(a.sup(ua, ehi))
            .max(b.sup(ub, ehi))
            .max(1);
        let l = (S2 / h).min(cap_lam);
        let tup = px + a.dot_up(ua) + b.dot_up(ub);
        lam[i] = l;
        mm[i] = mul_div_floor_i128(l, -tup, S);
    }
    let mut total: i128 = 0;
    let s3_u = U256::from_u128(S2 as u128).mul(U256::from_u128(S as u128));
    for (&(i, j, k), &d) in cube.tris.iter().zip(cube.dets.iter()) {
        let s = mm[i] + mm[j] + mm[k];
        if s > 0 {
            let p1 = U256::mul_u128_u128(d as u128, lam[i] as u128);
            let p2 = U256::mul_u128_u128(lam[j] as u128, lam[k] as u128);
            let t = p1.mul(p2).mul(U256::from_u128(s as u128)).div_floor(s3_u);
            total += t.to_u128_checked() as i128;
        }
    }
    let lhs = U256::mul_u128_u128(total as u128, dl as u128);
    let rhs = U256::from_u128(81).mul(U256::from_u128(S2 as u128));
    lhs.gt(rhs)
}

// ---------------------------------------------------------------- exact sin/cos & pi enclosures

pub fn pi_enc() -> (i128, i128) {
    let lo = rat_lo(3141592653589i128, 1_000_000_000_000i128);
    let hi = rat_hi(3141592653590i128, 1_000_000_000_000i128);
    (lo, hi)
}

/// Exact outward `(sin_lo, sin_hi, cos_lo, cos_hi)` at scale S for `|theta| <= pi`.
pub fn sin_cos_enc(theta: i128) -> (i128, i128, i128, i128) {
    let t = theta;
    let abs_t = t.abs();
    let (mut s_lo, mut s_hi) = (0i128, 0i128);
    let (mut c_lo, mut c_hi) = (S, S);
    let mut pow_lo = S;
    let mut pow_hi = S;
    let mut fact = 1i128;
    for k in 1..=18i128 {
        pow_lo = muld(pow_lo, abs_t);
        pow_hi = mulu(pow_hi, abs_t);
        fact *= k;
        let term_lo = pow_lo / fact;
        let term_hi = div_ceil_i128(pow_hi, fact);
        if k % 2 == 1 {
            let i = (k - 1) / 2;
            if i == 0 {
                s_lo = term_lo;
                s_hi = term_hi;
            } else if i % 2 == 1 {
                s_lo -= term_hi;
                s_hi -= term_lo;
            } else {
                s_lo += term_lo;
                s_hi += term_hi;
            }
        } else {
            let i = k / 2;
            if i % 2 == 1 {
                c_lo -= term_hi;
                c_hi -= term_lo;
            } else {
                c_lo += term_lo;
                c_hi += term_hi;
            }
        }
    }
    let tail_pad = div_ceil_i128(mulu(pow_hi, abs_t), fact * 18) + 4;
    s_lo -= tail_pad;
    s_hi += tail_pad;
    c_lo -= tail_pad;
    c_hi += tail_pad;
    if t < 0 {
        ((-s_hi).max(-S), (-s_lo).min(S), c_lo.max(-S), c_hi.min(S))
    } else {
        (s_lo.max(-S), s_hi.min(S), c_lo.max(-S), c_hi.min(S))
    }
}

/// Exact outward `arccos(x)` enclosure `[ang_lo, ang_hi]` scaled by S for `x in [-S, S]`.
pub fn acos_enc(x: i128) -> (i128, i128) {
    let xc = x.max(-S).min(S);
    if xc == S {
        return (0, 0);
    }
    let (pi_lo, pi_hi) = pi_enc();
    if xc == -S {
        return (pi_lo, pi_hi);
    }
    let mut lo = 0i128;
    let mut hi_l = pi_hi;
    while lo + 1 < hi_l {
        let mid = lo + (hi_l - lo) / 2;
        if sin_cos_enc(mid).2 >= xc {
            lo = mid;
        } else {
            hi_l = mid;
        }
    }
    let mut lo_r = 0i128;
    let mut hi = pi_hi;
    while lo_r + 1 < hi {
        let mid = lo_r + (hi - lo_r) / 2;
        if sin_cos_enc(mid).3 <= xc {
            hi = mid;
        } else {
            lo_r = mid;
        }
    }
    assert!((lo == 0 || sin_cos_enc(lo).2 >= xc) && (hi == pi_hi || sin_cos_enc(hi).3 <= xc));
    (lo, hi)
}

/// Upper bound of `C_n(ang)` where `ang >= ang_lo >= 0` (angle in radians scaled by S).
#[inline]
pub fn c_n_angle_up(n: u32, ang_lo: i128) -> i128 {
    let (_, pi_hi) = pi_enc();
    let a = ang_lo.max(0).min(pi_hi);
    if n == 1 {
        let (_, _, _, c_hi) = sin_cos_enc(a);
        return c_hi.max(0);
    }
    let (_, _, _, c_hi) = sin_cos_enc(a / (n as i128));
    let c = c_hi.max(0);
    let mut p = S;
    for _ in 0..n {
        p = mulu(p, c);
    }
    p.min(S)
}

/// Lower bound of `C_n(ang)` where `ang <= ang_hi` (angle in radians scaled by S).
#[inline]
pub fn c_n_angle_lo(n: u32, ang_hi: i128) -> i128 {
    let a = ang_hi.max(0);
    if n == 1 {
        let (_, _, c_lo, _) = sin_cos_enc(a);
        return c_lo.max(0);
    }
    let (_, _, c_lo, _) = sin_cos_enc(div_ceil_i128(a, n as i128));
    let c = c_lo.max(0);
    let mut p = S;
    for _ in 0..n {
        p = muld(p, c);
    }
    p
}

// ---------------------------------------------------------------- box cover driver

pub type Box5 = [(i128, i128); 5];

#[derive(Clone, Debug, Default)]
pub struct CoverStats {
    pub ok: bool,
    pub nodes: u64,
    pub leaves: [u64; 8],
    pub min_gap: Option<i128>,
    pub unresolved: Option<Box5>,
}

impl CoverStats {
    pub fn total_leaves(&self) -> u64 {
        self.leaves.iter().sum()
    }
}

pub fn cover_box<F>(
    root: Box5,
    root_width0: [i128; 5],
    weights: [i128; 5],
    max_nodes: u64,
    min_width: i128,
    mut test: F,
) -> CoverStats
where
    F: FnMut(&Box5) -> Option<(usize, Option<i128>)>,
{
    let mut stack = Vec::with_capacity(64);
    stack.push(root);
    let mut st = CoverStats { ok: true, ..Default::default() };
    let width0 = root_width0;
    while let Some(b) = stack.pop() {
        st.nodes += 1;
        if st.nodes > max_nodes {
            st.ok = false;
            st.unresolved = Some(b);
            return st;
        }
        if let Some((lab, gap)) = test(&b) {
            st.leaves[lab] += 1;
            if let Some(g) = gap {
                st.min_gap = Some(match st.min_gap {
                    None => g,
                    Some(prev) => prev.min(g),
                });
            }
            continue;
        }
        let mut best_k: Option<usize> = None;
        let mut best_num: i128 = 0;
        let mut best_den: i128 = 1;
        for i in 0..5 {
            let w0 = width0[i];
            let w = b[i].1 - b[i].0;
            if w0 == 0 || w <= min_width {
                continue;
            }
            let num = w * weights[i];
            if best_k.is_none() || !U256::mul_ge_i128(best_num, w0, num, best_den) {
                best_k = Some(i);
                best_num = num;
                best_den = w0;
            }
        }
        let Some(k) = best_k else {
            st.ok = false;
            st.unresolved = Some(b);
            return st;
        };
        let (l, h) = b[k];
        let m = l + (h - l) / 2;
        let mut c1 = b;
        c1[k] = (l, m);
        let mut c2 = b;
        c2[k] = (m, h);
        stack.push(c2);
        stack.push(c1);
    }
    st
}

/// Parallel 5-D cover runner using `std::thread::scope`.
/// Asserts exact binary tree invariant `total_nodes + 1 == 2 * total_leaves` when `ok`.
pub fn run_5d<F>(
    name: &str,
    root: Box5,
    weights: [i128; 5],
    min_shards: usize,
    max_nodes_per_shard: u64,
    min_width: i128,
    n_threads: usize,
    expect_pass: bool,
    test_fn: F,
) -> bool
where
    F: Fn(&Box5) -> Option<(usize, Option<i128>)> + Sync,
{
    use std::sync::atomic::{AtomicBool, AtomicUsize, Ordering};
    use std::sync::Mutex;
    use std::time::Instant;

    let t0 = Instant::now();
    let root_w0 = [
        root[0].1 - root[0].0,
        root[1].1 - root[1].0,
        root[2].1 - root[2].0,
        root[3].1 - root[3].0,
        root[4].1 - root[4].0,
    ];
    let mut shards = vec![root];
    while shards.len() < min_shards {
        let b = shards.remove(0);
        let mut best_k = 0usize;
        let mut best_num = 0i128;
        let mut best_den = 1i128;
        let mut found = false;
        for i in 0..5 {
            let w0 = root_w0[i];
            let w = b[i].1 - b[i].0;
            if w0 == 0 || w <= 1 {
                continue;
            }
            let num = w * weights[i];
            if !found || !U256::mul_ge_i128(best_num, w0, num, best_den) {
                found = true;
                best_k = i;
                best_num = num;
                best_den = w0;
            }
        }
        if !found {
            shards.push(b);
            break;
        }
        let (l, h) = b[best_k];
        let m = l + (h - l) / 2;
        let mut c1 = b;
        c1[best_k] = (l, m);
        let mut c2 = b;
        c2[best_k] = (m, h);
        shards.push(c1);
        shards.push(c2);
    }
    let n_shards = shards.len();
    let split_nodes = (n_shards - 1) as u64;
    let next_idx = AtomicUsize::new(0);
    let failed = AtomicBool::new(false);
    let results: Vec<Mutex<Option<CoverStats>>> = (0..n_shards).map(|_| Mutex::new(None)).collect();

    std::thread::scope(|scope| {
        for _ in 0..n_threads.max(1).min(n_shards) {
            scope.spawn(|| loop {
                if failed.load(Ordering::Relaxed) {
                    break;
                }
                let idx = next_idx.fetch_add(1, Ordering::Relaxed);
                if idx >= n_shards {
                    break;
                }
                let st = cover_box(
                    shards[idx],
                    root_w0,
                    weights,
                    max_nodes_per_shard,
                    min_width,
                    |b| test_fn(b),
                );
                if !st.ok {
                    failed.store(true, Ordering::Relaxed);
                }
                *results[idx].lock().unwrap() = Some(st);
            });
        }
    });

    let mut total_nodes = split_nodes;
    let mut leaves = [0u64; 8];
    let mut min_gap: Option<i128> = None;
    let mut ok = true;
    let mut csum = 0xcbf29ce484222325u64;
    let mut bad = None;
    for r in &results {
        if let Some(st) = r.lock().unwrap().clone() {
            total_nodes += st.nodes;
            for i in 0..8 {
                leaves[i] += st.leaves[i];
                csum = csum.wrapping_mul(0x100000001b3).wrapping_add(st.leaves[i]);
            }
            if let Some(g) = st.min_gap {
                min_gap = Some(match min_gap {
                    None => g,
                    Some(p) => p.min(g),
                });
            }
            if !st.ok {
                ok = false;
                if bad.is_none() {
                    bad = st.unresolved;
                }
            }
        } else {
            ok = false;
        }
    }
    let lsum: u64 = leaves.iter().sum();
    if ok {
        assert_eq!(total_nodes + 1, 2 * lsum, "{}: tree invariant failed", name);
    }
    let gap_s = min_gap
        .map(|g| format!("{:.6e}", g as f64 / S as f64))
        .unwrap_or_else(|| "None".into());
    println!(
        "{} | {} | nodes {} | leaves {} ({:?}) | min_gap {} | csum {:016x} | {:.3}s",
        name,
        if ok { "PASS" } else { "FAIL" },
        total_nodes,
        lsum,
        &leaves[..6],
        gap_s,
        csum,
        t0.elapsed().as_secs_f64()
    );
    if !ok {
        if let Some(b) = bad {
            let disp: Vec<(f64, f64)> = b
                .iter()
                .map(|&(l, h)| (l as f64 / BSCALE as f64, h as f64 / BSCALE as f64))
                .collect();
            println!("  unresolved: {:?}", disp);
        }
    }
    ok == expect_pass
}
