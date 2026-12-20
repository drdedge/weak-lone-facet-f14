//! Clean-room exact i128 two-pivot kernel (ported from `research/closeout/paths/lf66d/tpk.py`).
//!
//! Arithmetic: exact integer scale `S = 2^40`, strict outward rounding (floor for lower bounds,
//! ceil for upper bounds), exact integer square roots, zero floating point in any deciding
//! comparison. `rustc --edition 2021 -O -C overflow-checks=yes`.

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
    mul_div_floor_i128(a, b, S)
}

#[inline]
pub fn mulu(a: i128, b: i128) -> i128 {
    mul_div_ceil_i128(a, b, S)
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
pub fn sqd(x: i128) -> i128 {
    assert!(x >= 0);
    let n = (x as u128).checked_mul(S as u128).expect("sqd mul overflow");
    isqrt_u128(n) as i128
}

#[inline]
pub fn squ(x: i128) -> i128 {
    assert!(x >= 0);
    let n = (x as u128).checked_mul(S as u128).expect("squ mul overflow");
    let r = isqrt_u128(n);
    (if r * r == n { r } else { r + 1 }) as i128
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

// ---------------------------------------------------------------- G_j tables

fn cheb_scaled(j: u32, h: i128) -> I256 {
    if j == 0 {
        return I256::from_i128(1);
    }
    let mut a = I256::from_i128(1);
    let mut b = I256::from_i128(h);
    let two_h = I256::from_i128(2 * h);
    let s2 = I256::from_i128(S2);
    for _ in 0..(j - 1) {
        let next = two_h.mul(b).sub(s2.mul(a));
        a = b;
        b = next;
    }
    b
}

fn pow_s(j: u32) -> U256 {
    let mut p = U256::ONE;
    let su = U256::from_u128(S as u128);
    for _ in 0..j {
        p = p.mul(su);
    }
    p
}

fn pow_u128(x: u128, j: u32) -> U256 {
    let mut p = U256::ONE;
    let xu = U256::from_u128(x);
    for _ in 0..j {
        p = p.mul(xu);
    }
    p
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
        _ => panic!("unsupported G_j index {}", j),
    }
}

fn make_table(j: u32) -> Vec<i128> {
    let hb = branch_start(j);
    let sj = pow_s(j);
    let sjm1 = pow_s(j - 1);
    let kt_i = I256::from_i128(KT);
    let mut out = Vec::with_capacity((2 * KT + 1) as usize);
    let mut h = hb;
    for k in -KT..=KT {
        let tgt = I256 {
            neg: k < 0,
            mag: sj.mul_u64(k.unsigned_abs() as u64),
        };
        if kt_i.mul(cheb_scaled(j, h)).lt(tgt) {
            let mut a = h;
            let mut b = S;
            while a + 1 < b {
                let m = (a + b) / 2;
                if kt_i.mul(cheb_scaled(j, m)).lt(tgt) {
                    a = m;
                } else {
                    b = m;
                }
            }
            h = b;
        }
        assert!(kt_i.mul(cheb_scaled(j, h)).ge(tgt) && h >= hb);
        let hj = pow_u128(h as u128, j);
        let val = hj.div_ceil(sjm1).to_u128_checked() as i128;
        out.push(val);
    }
    out
}

static TAB3: OnceLock<Vec<i128>> = OnceLock::new();
static TAB4: OnceLock<Vec<i128>> = OnceLock::new();
static TAB5: OnceLock<Vec<i128>> = OnceLock::new();

/// Pre-initialize G_3, G_4, G_5 lookup tables before spawning worker threads.
pub fn init_tables() {
    let _ = TAB3.get_or_init(|| make_table(3));
    let _ = TAB4.get_or_init(|| make_table(4));
    let _ = TAB5.get_or_init(|| make_table(5));
}

/// Exact floor((a * b) / 2^120) for non-negative U256 operands, with sound floor fallback
/// if the product exceeds 256 bits. Caps at `i128::MAX / 4`.
#[inline]
pub fn mul_shr120_floor_i128(a: U256, b: U256) -> i128 {
    if a.is_zero() || b.is_zero() {
        return 0;
    }
    let ab = a.bit_len() + b.bit_len();
    if ab <= 255 {
        let prod = a.mul(b);
        if prod.0[3] >> 55 == 0 {
            return prod.shr120_to_i128_checked();
        }
        return i128::MAX / 4;
    }
    // Sound lower bound: shift operands down before multiplying so total <= 255 bits.
    let excess = ab - 255;
    let sa = excess.min(a.bit_len().saturating_sub(1)).min(120);
    let sb = (excess - sa).min(b.bit_len().saturating_sub(1)).min(120 - sa);
    let a2 = a.shr_bits(sa);
    let b2 = b.shr_bits(sb);
    let rem = 120 - sa - sb;
    let prod = a2.mul(b2).shr_bits(rem);
    if prod.0[2] != 0 || prod.0[3] != 0 {
        return i128::MAX / 4;
    }
    let v = (prod.0[0] as u128) | ((prod.0[1] as u128) << 64);
    v.min((i128::MAX / 4) as u128) as i128
}

/// Exact floor(a * b / S^3) for non-negative `a, b, c` in `i128` via `mul_shr120_floor_i128`.
#[inline]
pub fn tri_gain_lower(s_mx0: i128, dh: i128, a: i128, b: i128, c: i128) -> i128 {
    if s_mx0 <= 0 || dh <= 0 {
        return 0;
    }
    let p1 = U256::mul_u128_u128(s_mx0 as u128, dh as u128);
    let au = a as u128;
    let bu = b as u128;
    let cu = c as u128;
    let sm = U256::mul_u128_u128(au, au)
        .add(U256::mul_u128_u128(bu, bu))
        .add(U256::mul_u128_u128(cu, cu))
        .add(U256::mul_u128_u128(au, bu))
        .add(U256::mul_u128_u128(au, cu))
        .add(U256::mul_u128_u128(bu, cu));
    mul_shr120_floor_i128(p1, sm)
}

#[inline]
pub fn sq_isqrt_ceil_u128(n: u128) -> i128 {
    let r = isqrt_u128(n);
    (if r * r == n { r } else { r + 1 }) as i128
}

#[inline]
pub fn g_up(j: u32, x: i128) -> i128 {
    let tab = match j {
        3 => TAB3.get_or_init(|| make_table(3)),
        4 => TAB4.get_or_init(|| make_table(4)),
        5 => TAB5.get_or_init(|| make_table(5)),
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

/// Exact enclosure (lo, hi) scaled of G_3(c) = z^3, T_3(z) = c, z in [1/2, 1].
pub fn g3_enc(c: i128) -> (i128, i128) {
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
    assert!(t3(a).lt(tgt) || (t3(a).neg == tgt.neg && t3(a).mag == tgt.mag));
    assert!(b == S || t3(b).ge(tgt));
    let au = U256::from_u128(a as u128);
    let bu = U256::from_u128(b as u128);
    let lo = au.mul(au).mul(au).div_floor(s2u).to_u128_checked() as i128;
    let hi = bu.mul(bu).mul(bu).div_ceil(s2u).to_u128_checked() as i128;
    (lo, hi)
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
    pub j: u32,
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

pub fn make_pivot(c0: i128, c1: i128, rho0: i128, rho1: i128, depth: u32) -> Pivot {
    let arc = Arc::new(c0, c1);
    let (rlo, rhi) = match depth {
        2 => (
            muld(rho0, div_floor_i128(S + c0, 2)),
            mulu(rho1, div_ceil_i128(S + c1, 2)),
        ),
        3 => {
            let g0 = g3_enc(c0).0;
            let g1 = g3_enc(c1).1;
            (muld(rho0, g0), mulu(rho1, g1))
        }
        _ => panic!("unsupported pivot depth {}", depth),
    };
    Pivot { arc, rlo: rlo.max(0), rhi, j: 7 - depth }
}

pub fn make_pivot_actual(c0: i128, c1: i128, r0: i128, r1: i128, depth: u32) -> Pivot {
    Pivot { arc: Arc::new(c0, c1), rlo: r0, rhi: r1, j: 7 - depth }
}

// ---------------------------------------------------------------- tests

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
    // f/t = c^4 * S / (td^2 * tn * xn * B^3)
    // Use U256 for exact numerator and denominator.
    let cu = U256::from_u128(c as u128);
    let c2 = cu.mul(cu);
    let c4 = c2.mul(c2);
    // Keep numerator within U256: c <= ~2*td*S, so c^4 * S can exceed 256 bits for large td!
    // Reduce factor of S safely via repeated floor division:
    // floor((c^4 * S) / (td^2 * tn * xn * B^3))
    // Wait: B^3 ~ S^3, xn ~ td * S, so denominator ~ td^3 * tn * S^4.
    // Factor: divide c^4 by (td^2 * tn) first? No, do exact rational step with U256 if small,
    // else lower bound via floor(floor(c^4 / d1) * S / d2) — always a sound lower bound!
    let d1 = U256::from_u128((td * td * tn) as u128);
    let bu = U256::from_u128(b as u128);
    let b2 = bu.mul(bu);
    let b3 = b2.mul(bu);
    let xnu = U256::from_u128(xn as u128);
    // Check if c4 * S fits in 256 bits: c4 has bit_len <= ~180 for td=100, so c4*S <= ~220 bits (fits!).
    let num_hi_ok = c4.bit_len() + S_BITS <= 255;
    if num_hi_ok && xnu.bit_len() + b3.bit_len() <= 255 {
        let den1 = xnu.mul(b3);
        if den1.bit_len() + d1.bit_len() <= 255 {
            let num = c4.shl(S_BITS);
            let den = d1.mul(den1);
            return num.div_floor(den).to_u128_checked() as i128;
        }
    }
    // Sound lower-bound fallback (never overestimates the subtracted cut):
    let t1 = c4.div_floor(d1);
    let t2 = t1.div_floor(xnu);
    let (q1, _) = (t2, ());
    let b_s = b3.div_ceil(U256::from_u128(S as u128));
    q1.div_floor(b_s).to_u128_checked() as i128
}

// ---------------------------------------------------------------- correction statistics

#[derive(Clone, Copy, Debug, Default)]
pub struct CorrStat {
    pub own: u64,
    pub oth: u64,
    pub incl_a: u64,
    pub incl_b: u64,
    pub fifth: u64,
    pub tri2: u64,
}

impl CorrStat {
    pub fn add_assign(&mut self, rhs: &CorrStat) {
        self.own += rhs.own;
        self.oth += rhs.oth;
        self.incl_a += rhs.incl_a;
        self.incl_b += rhs.incl_b;
        self.fifth += rhs.fifth;
        self.tri2 += rhs.tri2;
    }
}

// ---------------------------------------------------------------- c22low first-pole correction

/// Tilt-independent prepared triangle `(x0, Y, h2x0_lo, h2x0_hi, h21_lo, h21_hi)`.
pub type FpPrep = (i128, i128, i128, i128, i128, i128);

#[derive(Clone, Copy, Debug)]
pub struct FP {
    pub c0: i128,
    pub c1: i128,
    pub rlo: i128,
    pub rhi: i128,
    pub wlo: i128,
    pub whi: i128,
    pub rmu_lo: i128,
    pub rmu_hi: i128,
    pub tru_lo: i128,
}

pub fn make_fp(piv: &Pivot, rho0: i128, rho1: i128) -> FP {
    assert!(0 <= rho0 && rho0 <= rho1 && rho1 <= S);
    let c0 = piv.arc.c0;
    let c1 = piv.arc.c1;
    let h0 = div_floor_i128(rho0, 2);
    let h1 = div_ceil_i128(rho1, 2);
    let (rmu_lo, rmu_hi, tru_lo) = if c0 >= 0 {
        (
            h0 - mulu(c1, S - h0),
            h1 - muld(c0, S - h1),
            rho0 - mulu(c1, S - rho0),
        )
    } else {
        (-1, -1, -1)
    };
    FP {
        c0,
        c1,
        rlo: piv.rlo,
        rhi: piv.rhi,
        wlo: piv.arc.slo,
        whi: piv.arc.shi,
        rmu_lo,
        rmu_hi,
        tru_lo,
    }
}

pub fn fp_prep(fp: &FP, mut glo: i128, mut ghi: i128, opp_t: Option<(i128, i128)>) -> Option<FpPrep> {
    if fp.c0 < 0 || fp.rmu_lo <= 0 || fp.tru_lo <= 0 || glo <= 0 {
        return None;
    }
    glo = glo.min(S);
    ghi = ghi.min(S);
    let tl = fp.tru_lo.min(S);
    let dl = squ((S - muld(tl, tl)).max(0));
    let gw = muld(glo, fp.wlo);
    if gw <= dl {
        return None;
    }
    let mut y = divu(2 * fp.rmu_hi, gw - dl);
    let den = 2 * fp.rlo - divu(mulu(S - muld(glo, glo), mulu(fp.whi, fp.whi)), 2 * fp.rmu_lo);
    if den > 0 {
        y = y.min(divu(mulu(ghi, fp.whi) + dl, den));
    }
    let eta = if glo >= S {
        0
    } else {
        let num = mulu(dl, squ((S - muld(glo, glo)).max(0)));
        let m = muld(glo, sqd((4 * muld(fp.rlo, fp.rmu_lo)).max(0)));
        if m <= 0 {
            return None;
        }
        let e = divu(num, m);
        if e >= S {
            return None;
        }
        e
    };
    let mut x0 = divu(fp.c1 + eta, muld(fp.rlo, S + muld(fp.c1, eta)));
    if let Some((tn, td)) = opp_t {
        let d = muld(fp.rlo, td * gw + tn * fp.c0);
        if d <= 0 {
            return None;
        }
        x0 = x0.max(divu(tn * S, d));
    }
    if x0 >= S {
        return None;
    }
    let gwh = mulu(ghi, fp.whi);
    let h2lo = |x: i128| -> i128 {
        let n = divd(S, fp.rhi) - mulu(fp.c1, x);
        if n > 0 { divd(n, gwh) } else { 0 }
    };
    let h2hi = |x: i128| -> i128 {
        divu((divu(S, fp.rlo) - muld(fp.c0, x)).max(0), gw)
    };
    let h21_lo = h2lo(S);
    if y >= h21_lo {
        return None;
    }
    Some((x0, y, h2lo(x0), h2hi(x0), h21_lo, h2hi(S)))
}

// ---------------------------------------------------------------- e25third predecessor correction

#[derive(Clone, Copy, Debug)]
pub struct PD {
    pub c0: i128,
    pub c1: i128,
    pub rlo: i128,
    pub rhi: i128,
    pub wlo: i128,
    pub whi: i128,
    pub bn: i128,
    pub bd: i128,
}

impl PD {
    pub fn new(piv: &Pivot, bn: i128, bd: i128) -> Self {
        PD {
            c0: piv.arc.c0,
            c1: piv.arc.c1,
            rlo: piv.rlo,
            rhi: piv.rhi,
            wlo: piv.arc.slo,
            whi: piv.arc.shi,
            bn,
            bd,
        }
    }
}

pub fn pd_prep(p: &PD, mut glo: i128, mut ghi: i128, opp_t: Option<(i128, i128)>) -> Option<FpPrep> {
    if glo <= 0 || p.rlo <= 0 || p.wlo <= 0 {
        return None;
    }
    glo = glo.min(S);
    ghi = ghi.min(S);
    let bn = p.bn;
    let bd = p.bd;
    let hlo = muld(glo, p.wlo);
    let hhi = mulu(ghi, p.whi);
    if hlo <= 0 {
        return None;
    }
    let dhi = mulu(p.whi, squ((S - muld(glo, glo)).max(0)));
    let db = mul_div_ceil_i128(dhi, bd, bn);
    let n2 = hhi + mul_div_ceil_i128(bn, p.c1, bd) + dhi;
    let q1 = if n2 >= 0 { divu(n2, p.rlo) } else { divu(n2, p.rhi) };
    let y = (q1 - mul_div_floor_i128(bn, S, bd)).max(0);
    let n1 = divd(S, p.rhi) - p.c1;
    if n1 <= 0 {
        return None;
    }
    let v31_lo = divd(n1, hhi);
    let d0 = v31_lo - y;
    if d0 <= 0 {
        return None;
    }
    let nu = p.c1 + db;
    let mut x0 = if nu > 0 { divu(nu, p.rlo) } else { 0 };
    let mu = -p.c0;
    let mut l_val = if mu >= 0 { divu(mu, hlo) } else { divu(mu, hhi) };
    l_val += mul_div_ceil_i128(bn, S, bd);
    if l_val > 0 {
        x0 = x0.max(S - mul_div_floor_i128(d0, S, l_val));
    }
    if let Some((tn, td)) = opp_t {
        let den = td * hlo + tn * p.c0;
        if den <= 0 {
            return None;
        }
        x0 = x0.max(divu(tn * S, muld(p.rlo, den)));
    }
    if x0 >= S {
        return None;
    }
    let v3lo = |x: i128| -> i128 {
        let n = divd(S, p.rhi) - mulu(p.c1, x);
        if n > 0 { divd(n, hhi) } else { 0 }
    };
    let v3hi = |x: i128| -> i128 {
        let n = divu(S, p.rlo) - muld(p.c0, x);
        divu(n.max(0), hlo)
    };
    Some((x0, y, v3lo(x0), v3hi(x0), v31_lo, v3hi(S)))
}

#[derive(Clone, Copy, Debug)]
pub enum FpKind {
    Fp(FP),
    Pd(PD),
}

impl FpKind {
    #[inline]
    pub fn prep(&self, glo: i128, ghi: i128, opp_t: Option<(i128, i128)>) -> Option<FpPrep> {
        match self {
            FpKind::Fp(f) => fp_prep(f, glo, ghi, opp_t),
            FpKind::Pd(p) => pd_prep(p, glo, ghi, opp_t),
        }
    }
}

#[inline]
pub fn fp_gain(prep: Option<FpPrep>, tn: i128, td: i128, opposite: bool) -> i128 {
    let Some((x0, y, a_lo, a_hi, b_lo, b_hi)) = prep else {
        return 0;
    };
    let (a, b, c) = if !opposite {
        (
            x0 + mul_div_floor_i128(tn, a_lo, td),
            S + mul_div_floor_i128(tn, b_lo, td),
            S + mul_div_floor_i128(tn, y, td),
        )
    } else {
        (
            (x0 + mul_div_floor_i128(-tn, a_hi, td)).max(0),
            (S + mul_div_floor_i128(-tn, b_hi, td)).max(0),
            (S + mul_div_floor_i128(-tn, y, td)).max(0),
        )
    };
    tri_gain_lower(S - x0, b_lo - y, a, b, c)
}

/// Strict meridian test in own's pivot plane (or rotated plane `rot = Some((Cn, Cd))`).
/// Returns `Some(gap)` where `gap = N - 8*M > 0` strictly (scaled by S) if excluded.
#[allow(clippy::too_many_arguments)]
pub fn plane_test(
    own: &Pivot,
    oth: &Pivot,
    g0: i128,
    g1: i128,
    kap: i128,
    fan: &Fan,
    tilts: &[(i128, i128)],
    lam_cap: i128,
    cut: bool,
    mut fp_own: Option<&FpKind>,
    mut fp_oth: Option<&FpKind>,
    rot: Option<(i128, i128)>,
    mut stat: Option<&mut CorrStat>,
) -> Option<i128> {
    let arc = &own.arc;
    let mut w_lo = arc.slo;
    if let Some((cn, cd)) = rot {
        w_lo = mul_div_floor_i128(w_lo, cn, cd);
        fp_own = None;
        fp_oth = None;
    }
    if w_lo <= 0 || own.rlo <= 0 {
        return None;
    }
    let mut lams_buf = [0i128; 256];
    let nr = fan.rays.len();
    assert!(nr <= lams_buf.len());
    let lams = &mut lams_buf[..nr];
    let cap_lam = lam_cap * S;
    for (i, &(px, py, e, _, _)) in fan.rays.iter().enumerate() {
        let pyo = match rot {
            None => py,
            Some((cn, cd)) => mul_div_ceil_i128(py, cn, cd),
        };
        let h = early_up(kap, px, e)
            .max(own.sup(arc.up(px, pyo), e))
            .max(oth.sup(oth.arc.up(px, gam_dot_up(g0, g1, py)), e))
            .max(1);
        lams[i] = (S2 / h).min(cap_lam);
    }
    let hnum = divu(S, own.rlo) - arc.c0;
    if hnum <= 0 {
        return None;
    }
    let h = divu(hnum, w_lo);
    let mut own_prep_cached: Option<Option<FpPrep>> = None;
    for &(tn, td) in tilts {
        let den = w_lo * td - tn * arc.c1;
        if den <= 0 {
            continue;
        }
        // T = ceil(tn * S^3 / (own.rlo * den))
        let t_num = U256::from_u128(tn as u128).shl(3 * S_BITS);
        let t_den = U256::mul_u128_u128(own.rlo as u128, den as u128);
        let big_t = t_num.div_ceil(t_den).to_u128_checked() as i128;
        let one_th = S + mul_div_ceil_i128(tn, h, td);
        let h_t = h + div_ceil_i128(td * S, tn);
        let mut big_m = mulu(mulu(S + big_t, h_t), mulu(one_th, one_th));
        if cut {
            big_m -= cut_lower(oth, g1, tn, td);
        }
        if let Some(fo) = fp_own {
            let p = *own_prep_cached.get_or_insert_with(|| fo.prep(S, S, None));
            let gn = fp_gain(p, tn, td, false);
            if gn >= big_m && big_m > 0 {
                big_m = 0;
            } else {
                big_m -= gn;
            }
            if gn > 0 {
                if let Some(st) = stat.as_deref_mut() {
                    st.own += 1;
                }
            }
        }
        if let Some(ft) = fp_oth {
            if g1 < 0 {
                let go = fp_gain(ft.prep(-g1, -g0, Some((tn, td))), tn, td, true);
                if go >= big_m && big_m > 0 {
                    big_m = 0;
                } else {
                    big_m -= go;
                }
                if go > 0 {
                    if let Some(st) = stat.as_deref_mut() {
                        st.oth += 1;
                    }
                }
            }
        }
        let mut big_n: i128 = 0;
        let mut prev: Option<(i128, i128)> = None;
        for (i, (&(_, _, _, x, y), &lam)) in fan.rays.iter().zip(lams.iter()).enumerate() {
            let v = x * td - tn * y;
            if v < 0 {
                prev = None;
                continue;
            }
            let m = mul_div_floor_i128(lam, v, td);
            if let Some((lp, mp)) = prev {
                let d_l = mul_div_floor_i128(fan.dets[i - 1] * lp, lam, S);
                let quad = mp * mp + mp * m + m * m;
                let term = U256::mul_u128_u128(d_l as u128, quad as u128).shr80_to_i128_checked();
                big_n += term;
            }
            prev = Some((lam, m));
        }
        if big_n > 8 * big_m {
            return Some(big_n - 8 * big_m);
        }
    }
    None
}

/// Cube surface triangulation matching `tpk.py:cube_points(Z)`.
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
                sq_isqrt_ceil_u128(n2)
            })
            .collect();
        Cube { pts, tris, dets, norms }
    }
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
    let mut lam_buf = [0i128; 256];
    let mut mm_buf = [0i128; 256];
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
    for (&(i, j, k), &d) in cube.tris.iter().zip(cube.dets.iter()) {
        let s = mm[i] + mm[j] + mm[k];
        if s > 0 {
            let p1 = U256::mul_u128_u128(d as u128, lam[i] as u128);
            let p2 = U256::mul_u128_u128(lam[j] as u128, lam[k] as u128);
            let t = p1.mul(p2).mul(U256::from_u128(s as u128)).shr120_to_i128_checked();
            total += t;
        }
    }
    // Strict: total * dl > 81 * S^2
    let lhs = U256::mul_u128_u128(total as u128, dl as u128);
    let rhs = U256::from_u128(81).mul(U256::from_u128(S2 as u128));
    lhs.gt(rhs)
}

// ---------------------------------------------------------------- inclined section (c26four)

/// Predecessor triangle data `(bn, bd, an, ad)`.
pub type PredData = (i128, i128, i128, i128);

/// Enclosures `(s_lo, s_hi, c_lo, c_hi)` of `s' = sqrt((1+gam)/2)`, `c' = sqrt((1-gam)/2)`.
#[inline]
pub fn sc(g0: i128, g1: i128) -> (i128, i128, i128, i128) {
    let slo = sqd(div_floor_i128(S + g0, 2).max(0));
    let shi = squ(div_ceil_i128(S + g1, 2).max(0)).min(S);
    let clo = sqd(div_floor_i128(S - g1, 2).max(0));
    let chi = squ(div_ceil_i128(S - g0, 2).max(0)).min(S);
    (slo, shi, clo, chi)
}

/// Strictly sound lower bound of `H(1) = (1/r - u)/(c w) - alpha s/c`.
#[inline]
pub fn line1_lo(p: &Pivot, clo: i128, chi: i128, shi: i128, an: i128, ad: i128) -> i128 {
    let num = divd(S, p.rhi) - p.arc.c1;
    let t = if num >= 0 {
        divd(num, mulu(chi, p.arc.shi))
    } else {
        // Sound outward floor when num < 0 dividing by lower bound of positive denominator.
        divd(num, muld(clo, p.arc.slo))
    };
    t - mul_div_ceil_i128(an, divu(shi, clo), ad)
}

#[inline]
pub fn kterm(p: &Pivot) -> i128 {
    let num = divu(S, p.rlo) - p.arc.c0;
    if num >= 0 {
        divu(num, p.arc.slo)
    } else {
        divu(num, p.arc.shi)
    }
}

pub fn incl_prep(
    p: &Pivot,
    pred: PredData,
    slo: i128,
    shi: i128,
    clo: i128,
    chi: i128,
    an: i128,
    ad: i128,
    other1_lo: i128,
) -> Option<(i128, i128, i128)> {
    let (bn, bd, an_p, ad_p) = pred;
    let c0 = p.arc.c0;
    let c1 = p.arc.c1;
    let wlo = p.arc.slo;
    let whi = p.arc.shi;
    let rlo = p.rlo;
    let rhi = p.rhi;
    if c0 < 0 || wlo <= 0 || clo <= 0 || rlo <= 0 || other1_lo < 0 {
        return None;
    }
    if rlo <= c1 + mul_div_ceil_i128(an_p, mulu(shi, whi), ad_p) {
        return None;
    }
    if mul_div_floor_i128(bn, wlo, bd) <= c1 {
        return None;
    }
    let al_lo = mul_div_floor_i128(an, S, ad);
    let al_hi = mul_div_ceil_i128(an, S, ad);
    let rmu = rlo - c1;
    let brmu = mul_div_floor_i128(bn, rmu, bd);
    let a1 = muld(al_lo, rlo) - mulu(shi, whi);
    let a2 = mulu(al_hi, rhi) - muld(slo, wlo);
    let am = a1.abs().max(a2.abs());
    let rad = muld(brmu, brmu) - mulu(am, am);
    if rad < 0 {
        return None;
    }
    let nu = mulu(chi, whi) - sqd(rad);
    let y = (if nu >= 0 { divu(nu, rlo) } else { divu(nu, rhi) }).max(0);
    let uw = divu(c1, wlo);
    let bs = mul_div_floor_i128(bn, S, bd);
    let q = muld(bs, bs) - mulu(uw, uw);
    if q <= 0 {
        return None;
    }
    let flo = muld(clo, sqd(q));
    let e0_lo = al_lo + muld(slo, divd(c0, whi));
    let e0_hi = al_hi + mulu(shi, uw);
    let d0_lo = muld(slo, wlo) - mulu(al_hi, c1);
    let d0_hi = mulu(shi, whi) - muld(al_lo, c0);
    if flo <= e0_hi {
        return None;
    }
    let mut dl = 0i128;
    if d0_hi > 0 {
        dl = dl.max(divu(d0_hi, flo + e0_lo));
    }
    if d0_lo < 0 {
        dl = dl.max(divu(-d0_lo, flo - e0_hi));
    }
    let x0 = divu(c1 + dl, rlo);
    if x0 >= S {
        return None;
    }
    let h1 = line1_lo(p, clo, chi, shi, an, ad);
    if h1 <= y {
        return None;
    }
    Some((x0, y, h1))
}

#[inline]
pub fn incl_gain(
    p: &Pivot,
    pred: PredData,
    slo: i128,
    shi: i128,
    clo: i128,
    chi: i128,
    an: i128,
    ad: i128,
    other1_lo: i128,
) -> i128 {
    let Some((x0, y, h1)) = incl_prep(p, pred, slo, shi, clo, chi, an, ad, other1_lo) else {
        return 0;
    };
    let s_mx0 = S - x0;
    let dh = h1 - y;
    // x0^2 + 2*x0*S + 3*S^2 (exact in i128 since x0 < S = 2^40)
    let quad = U256::from_u128((x0 * x0 + 2 * x0 * S + 3 * S2) as u128);
    let p1 = U256::mul_u128_u128(s_mx0 as u128, dh as u128);
    mul_shr120_floor_i128(p1, quad)
}

#[allow(clippy::too_many_arguments)]
pub fn incl_test(
    a: &Pivot,
    b: &Pivot,
    g0: i128,
    g1: i128,
    kap: i128,
    alphas: &[(i128, i128)],
    fan: &Fan,
    lam_cap: i128,
    c_a: Option<PredData>,
    c_b: Option<PredData>,
    mut stat: Option<&mut CorrStat>,
) -> Option<i128> {
    if a.arc.slo <= 0 || b.arc.slo <= 0 || a.rlo <= 0 || b.rlo <= 0 {
        return None;
    }
    let (slo, shi, clo, chi) = sc(g0, g1);
    if clo <= 0 {
        return None;
    }
    let big_j = divu(S, muld(a.rlo, a.arc.slo)) + divu(S, muld(b.rlo, b.arc.slo));
    let ka = kterm(a);
    let kb = kterm(b);
    let cap_lam = lam_cap * S;
    let mut prev_l: i128;
    let mut prev_m: i128;
    for &(an, ad) in alphas {
        let big_k = ka + kb - mul_div_floor_i128(2 * an, slo, ad);
        let mut big_m = divu(big_j + 3 * big_k.max(0), clo);
        let ha = line1_lo(a, clo, chi, shi, an, ad);
        let hb = line1_lo(b, clo, chi, shi, an, ad);
        if let Some(ca) = c_a {
            let ga = incl_gain(a, ca, slo, shi, clo, chi, an, ad, hb);
            if ga >= big_m && big_m > 0 {
                big_m = 0;
            } else {
                big_m -= ga;
            }
            if ga > 0 {
                if let Some(st) = stat.as_deref_mut() {
                    st.incl_a += 1;
                }
            }
        }
        if let Some(cb) = c_b {
            let gb = incl_gain(b, cb, slo, shi, clo, chi, an, ad, ha);
            if gb >= big_m && big_m > 0 {
                big_m = 0;
            } else {
                big_m -= gb;
            }
            if gb > 0 {
                if let Some(st) = stat.as_deref_mut() {
                    st.incl_b += 1;
                }
            }
        }
        let qa = a.arc.c0 + mul_div_floor_i128(an, muld(a.arc.slo, slo), ad);
        let qb = b.arc.c0 + mul_div_floor_i128(an, muld(b.arc.slo, slo), ad);
        let wca_hi = mulu(a.arc.shi, chi);
        let wca_lo = muld(a.arc.slo, clo);
        let zcb_hi = mulu(b.arc.shi, chi);
        let zcb_lo = muld(b.arc.slo, clo);
        let a2 = an * an;
        let d2 = ad * ad;
        let mut big_n: i128 = 0;
        let mut have_prev = false;
        prev_l = 0;
        prev_m = 0;
        for (i, &(_, _, _, x, yr)) in fan.rays.iter().enumerate() {
            let coeff = ((d2 + a2) * x * x + d2 * yr * yr) as u128;
            let n2 = coeff.checked_mul(S2 as u128).expect("incl_test n2 overflow");
            let e = sq_isqrt_ceil_u128(n2);
            let eu = div_ceil_i128(e, ad);
            let xa = -x * qa + if yr >= 0 { yr * wca_hi } else { yr * wca_lo };
            let xb = -x * qb + if yr >= 0 { -yr * zcb_lo } else { -yr * zcb_hi };
            let h = early_up(kap, -x * S, eu)
                .max(a.sup(xa, eu))
                .max(b.sup(xb, eu))
                .max(1);
            let lam = (S2 / h).min(cap_lam);
            let m = lam * x;
            if have_prev {
                let d_l = mul_div_floor_i128(fan.dets[i - 1] * prev_l, lam, S);
                let quad = prev_m * prev_m + prev_m * m + m * m;
                let term = U256::mul_u128_u128(d_l as u128, quad as u128).shr80_to_i128_checked();
                big_n += term;
            }
            prev_l = lam;
            prev_m = m;
            have_prev = true;
        }
        if big_n > 8 * big_m {
            return Some(big_n - 8 * big_m);
        }
    }
    None
}

// ---------------------------------------------------------------- radius / second-pivot helpers

#[inline]
pub fn frac_to_scaled_lo(wn: i128, wd: i128, k: i128, big_k: i128) -> i128 {
    mul_div_floor_i128(wn * big_k + (wd - wn) * k, S, wd * big_k)
}

#[inline]
pub fn frac_to_scaled_hi(wn: i128, wd: i128, k: i128, big_k: i128) -> i128 {
    mul_div_ceil_i128(wn * big_k + (wd - wn) * k, S, wd * big_k)
}

pub fn rad_bound_up(c1: i128, shi: i128, d: i128, wn: i128, wd: i128, big_k: i128) -> i128 {
    let mut best = 0i128;
    for k in 0..big_k {
        let va = frac_to_scaled_lo(wn, wd, k, big_k);
        let vb = frac_to_scaled_hi(wn, wd, k + 1, big_k);
        let fac = div_ceil_i128(d * S + vb, d + 1);
        let uv = mulu(c1, if c1 >= 0 { vb } else { va });
        let sq = squ((S - muld(va, va)).max(0));
        let br = uv + mulu(shi, sq);
        if br > 0 {
            best = best.max(mulu(fac, br));
        }
    }
    best
}

pub fn second_b(piv: &Pivot, rho0: i128, _rho1: i128) -> Option<PredData> {
    let c0 = piv.arc.c0;
    let c1 = piv.arc.c1;
    if c0 < 0 {
        return None;
    }
    let zlo = rho0 - mulu(c1, S - rho0);
    if zlo <= 0 || zlo > S {
        return None;
    }
    let p0 = div_floor_i128(S + muld(c0, zlo) - mulu(piv.arc.shi, squ((S - muld(zlo, zlo)).max(0))), 2);
    if p0 <= 0 || p0 >= S {
        return None;
    }
    Some((sqd(divd(p0, S - p0)), S, 1, 2))
}

// ---------------------------------------------------------------- box cover driver

pub type Box5 = [(i128, i128); 5];

pub const MAX_LABELS: usize = 12;

#[derive(Clone, Debug, Default)]
pub struct CoverStats {
    pub ok: bool,
    pub nodes: u64,
    pub leaves: [u64; MAX_LABELS],
    pub corr: CorrStat,
    pub min_gap: Option<i128>,
    pub unresolved: Option<Box5>,
}

impl CoverStats {
    pub fn total_leaves(&self) -> u64 {
        self.leaves.iter().sum()
    }
}

/// Depth-first bisection of a closed 5-D box with exact integer endpoints at `BSCALE = 2^48`.
/// Matches `lf66d/tpk.py:cover(..., absolute=...)`.
pub fn cover_box<F>(
    root: Box5,
    root_width0: [i128; 5],
    weights: [i128; 5],
    max_nodes: u64,
    min_width: i128,
    absolute: bool,
    mut test: F,
) -> CoverStats
where
    F: FnMut(&Box5, &mut CorrStat) -> Option<(usize, Option<i128>)>,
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
        if let Some((lab, gap)) = test(&b, &mut st.corr) {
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
            let better = if best_k.is_none() {
                true
            } else if absolute {
                num > best_num
            } else {
                // Strict '>' check: first side wins ties deterministically.
                !U256::mul_ge_i128(best_num, w0, num, best_den)
            };
            if better {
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
