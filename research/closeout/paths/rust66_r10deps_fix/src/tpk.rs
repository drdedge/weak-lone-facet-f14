//! Clean-room exact i128 two-pivot kernel (ported from `research/closeout/paths/lf66c/tpk.py`
//! plus the `c22low` two-sided first-pole correction from `lf66c/README.md` §R10.4).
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

/// Strict meridian test in own's pivot plane.
/// Returns `Some(gap)` where `gap = N - 8*M > 0` strictly (scaled by S) if excluded.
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
) -> Option<i128> {
    let arc = &own.arc;
    let w_lo = arc.slo;
    if w_lo <= 0 || own.rlo <= 0 {
        return None;
    }
    let mut lams_buf = [0i128; 256];
    let nr = fan.rays.len();
    assert!(nr <= lams_buf.len());
    let lams = &mut lams_buf[..nr];
    let cap_lam = lam_cap * S;
    for (i, &(px, py, e, _, _)) in fan.rays.iter().enumerate() {
        let h = early_up(kap, px, e)
            .max(own.sup(arc.up(px, py), e))
            .max(oth.sup(oth.arc.up(px, gam_dot_up(g0, g1, py)), e))
            .max(1);
        lams[i] = (S2 / h).min(cap_lam);
    }
    let hnum = divu(S, own.rlo) - arc.c0;
    if hnum <= 0 {
        return None;
    }
    let h = divu(hnum, w_lo);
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
                let term = U256::mul_u128_u128(d_l as u128, quad as u128)
                    .div_floor(U256::from_u128(S2 as u128))
                    .to_u128_checked() as i128;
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
                let r = isqrt_u128(n2);
                (if r * r == n2 { r } else { r + 1 }) as i128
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
    // Strict: total * dl > 81 * S^2
    let lhs = U256::mul_u128_u128(total as u128, dl as u128);
    let rhs = U256::from_u128(81).mul(U256::from_u128(S2 as u128));
    lhs.gt(rhs)
}

/// First-pole lower-bound triangle cut in `own`'s meridian plane (`c22low.md` / `arms.tex:468-487`).
///
/// Write `q_2 = r n`, `q_1 = (e + p)/2` with `|p| <= 1` and `p.n >= 2r - e.n`.
/// For any `X = (x, y)` in `own`'s meridian and any `lambda >= 0`:
///   `2 q_1 . X >= x + lambda * (2r - d) - |X - lambda n|`.
/// If this lower bound strictly exceeds `2`, then `X` lies outside the section.
///
/// Given a triangle with vertices `(x0, H2(x0))`, `(1, H2(1))`, `(1, Y)` where `Y < H2(1)`,
/// if `2 q_1 . X > 2` holds at `(x0, H2(x0))` and `(1, Y)` (and `(1, H2(1))`),
/// by convexity of `X -> |X - lambda n|` (concavity of the lower bound), it holds on the
/// entire triangle, so `12 int_triangle F_+^2` may be subtracted from `M` when all three
/// vertices satisfy `F = x + t y >= 0`.
pub fn first_pole_exceeds_2_lo(r_lo: i128, r_hi: i128, arc: &Arc, x: i128, y: i128, lam: i128) -> bool {
    if lam < 0 {
        return false;
    }
    // Need lower bound of: x + lam * (2r - d) - sqrt((x - lam d)^2 + (y - lam w)^2) > 2
    // Equivalently: (x + lam*(2r - d) - 2) > sqrt(x^2 + y^2 + lam^2 - 2 lam (d x + w y))
    // Lower bound the LHS using r_lo and c1 (max d):
    let two_r_minus_d_lo = 2 * r_lo - arc.c1;
    let lhs_lo = x + muld(lam, two_r_minus_d_lo) - 2 * S;
    if lhs_lo <= 0 {
        return false;
    }
    // Upper bound d*x + w*y? No, we need LOWER bound of d*x + w*y to UPPER bound |X - lam n|^2!
    let dot_lo = arc.low(x, y);
    // |X - lam n|^2 <= x^2 + y^2 + lam^2 - 2 lam dot_lo (all scaled by S^2)
    let x2 = U256::mul_u128_u128(x.unsigned_abs(), x.unsigned_abs());
    let y2 = U256::mul_u128_u128(y.unsigned_abs(), y.unsigned_abs());
    let l2 = U256::mul_u128_u128(lam as u128, lam as u128);
    let mut dist2 = x2.add(y2).add(l2);
    let two_lam_dot = U256::mul_u128_u128((2 * lam) as u128, dot_lo.unsigned_abs());
    if dot_lo >= 0 {
        dist2 = if dist2.ge(two_lam_dot) { dist2.sub(two_lam_dot) } else { U256::ZERO };
    } else {
        dist2 = dist2.add(two_lam_dot);
    }
    let _ = r_hi;
    let lhs2 = U256::mul_u128_u128(lhs_lo as u128, lhs_lo as u128);
    lhs2.gt(dist2)
}

/// Optional lower bound on `12 int_triangle F_+^2` for a valid c22low first-pole triangle
/// with vertices `(x0, y0)`, `(1, y1)`, `(1, y_cut)` inside `{x <= 1, H_2(x) >= y, F >= 0}`.
/// Returns 0 if no valid cut is certified.
pub fn first_pole_cut_lower(own: &Pivot, tn: i128, td: i128) -> i128 {
    // Only apply to depth-2 pivots with w_lo > 0 and rlo > 0.
    let arc = &own.arc;
    let w_lo = arc.slo;
    if own.j != 5 || w_lo <= 0 || own.rlo <= 0 {
        return 0;
    }
    // At x = 1, upper ordinate from pivot 2 is H_2(1) = (1/r - d)/w.
    // Choose a conservative lower bound of H_2(1):
    let h1_num_lo = divd(S, own.rhi) - arc.c1;
    if h1_num_lo <= 0 {
        return 0;
    }
    let h1_lo = divd(h1_num_lo, arc.shi);
    // Test a couple of conservative candidate (x0, y_cut, lam) triples that are strictly sound.
    // For the true upper line H_2(x) = (1/r - d x)/w, we need F(x, y) = x + t y >= 0 on the triangle.
    let mut best = 0i128;
    for &(lam_num, lam_den) in &[(1i128, 1i128), (12, 10), (15, 10), (8, 10)] {
        let lam = rat_lo(lam_num, lam_den);
        for &(xc_num, xc_den) in &[(7i128, 10i128), (5, 10), (85, 100)] {
            let x0 = rat_hi(xc_num, xc_den);
            if x0 >= S {
                continue;
            }
            // Conservative upper ordinate at x0 must be <= H_2(x0) for triangle to lie inside
            // the outer region (and we check first_pole_exceeds_2_lo at a true upper bound y0_hi).
            let y0_lo = divd((divd(S, own.rhi) - mulu(arc.c1, x0)).max(0), arc.shi);
            let y0_hi = divu((divu(S, own.rlo) - muld(arc.c0, x0)).max(0), w_lo);
            let y1_hi = divu((divu(S, own.rlo) - arc.c0).max(0), w_lo);
            if !first_pole_exceeds_2_lo(own.rlo, own.rhi, arc, x0, y0_lo, lam)
                || !first_pole_exceeds_2_lo(own.rlo, own.rhi, arc, x0, y0_hi, lam)
                || !first_pole_exceeds_2_lo(own.rlo, own.rhi, arc, S, h1_lo, lam)
                || !first_pole_exceeds_2_lo(own.rlo, own.rhi, arc, S, y1_hi, lam)
            {
                continue;
            }
            // Binary search smallest y_cut in [0, h1_lo] excluded at (1, y_cut) (strictly!).
            let mut lo_y = 0i128;
            let mut hi_y = h1_lo;
            for _ in 0..16 {
                let mid = (lo_y + hi_y) / 2;
                if first_pole_exceeds_2_lo(own.rlo, own.rhi, arc, S, mid, lam) {
                    hi_y = mid;
                } else {
                    lo_y = mid;
                }
            }
            let y_cut = hi_y;
            if y_cut >= h1_lo {
                continue;
            }
            // Ensure F = x + t y >= 0 on all three vertices (x0, y0_lo), (1, h1_lo), (1, y_cut).
            // Since x0 > 0, t > 0, y >= 0, this holds automatically.
            let base = h1_lo - y_cut;
            let height = S - x0;
            // Exact integral 12 int_T F^2 = 2 * area_x2 * (f0^2 + f1^2 + f2^2 + f0f1 + f0f2 + f1f2) / 6
            //Wait: int_T F^2 = (area / 6) * (f0^2 + f1^2 + f2^2 + f0f1 + f0f2 + f1f2), area = base*height/2.
            //So 12 * int_T F^2 = base * height * (f0^2 + f1^2 + f2^2 + f0f1 + f0f2 + f1f2).
            let f0 = x0 + mul_div_floor_i128(tn, y0_lo, td);
            let f1 = S + mul_div_floor_i128(tn, h1_lo, td);
            let f2 = S + mul_div_floor_i128(tn, y_cut, td);
            let bh = muld(base, height);
            let sum_sq = muld(f0, f0)
                + muld(f1, f1)
                + muld(f2, f2)
                + muld(f0, f1)
                + muld(f0, f2)
                + muld(f1, f2);
            let cut_val = muld(bh, sum_sq);
            if cut_val > best {
                best = cut_val;
            }
        }
    }
    best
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

/// Depth-first bisection of a closed 5-D box with exact integer endpoints at `BSCALE = 2^48`.
/// `test(&box)` returns `Some(label_idx)` if the entire closed box is excluded, else `None`.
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
        // Choose widest weighted side using exact cross-multiplication (zero floats!).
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
            if best_k.is_none() || U256::mul_ge_i128(num, best_den, best_num, w0) && (num != best_num || w0 != best_den) {
                // Strict '>' check to keep exact tie-breaking deterministic (first side wins ties)
                if best_k.is_none() || !U256::mul_ge_i128(best_num, w0, num, best_den) {
                    best_k = Some(i);
                    best_num = num;
                    best_den = w0;
                }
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
