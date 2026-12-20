//! Clean-room exact i128/U256 engine for S66u (6+6, sqrt(z) >= 0.24).
//!
//! Covers all Step-1 and Step-3 large-alignment bands in `lf66b/domain.py` & `lf66b/logcover.py`:
//!   - `l23split`:    (B+, B-) in [0, 1]^2, s in [.24, .708], Q in [1.50, 2.40], R in [1, 1.86]
//!   - `l24broad`:    (B+, B-) in [.1, 1.2]^2 \ [.1, 1]^2, s in [.24, .708], Q in [1.50, 2.20], R in [1, 1.50]
//!   - `l26region`:   (B+, B-) in [1.2, 1.4]^2, s in [.24, .708], Q in [1.50, 2.30], R in [1, 1.55]
//!   - `l26mixed_a`:  [.1, 1.2] x [1.2, 1.4], s in [.24, .708], Q in [1.50, 2.30], R in [1, 1.55]
//!   - `l26mixed_b`:  [1.2, 1.4] x [.1, 1.2], s in [.24, .708], Q in [1.50, 2.30], R in [1, 1.55]
//!   - `l26pivot_23`: types (2, 3), B+ in [.1, 1.4], B- in [-.02, 1.3], s in [.24, .50], Q in [1.37, 2.40], R in [1, 1.76]
//!   - `l26pivot_32`: types (3, 2), B+ in [-.02, 1.3], B- in [.1, 1.4], s in [.24, .50], Q in [1.37, 2.40], R in [1, 1.76]
//!   - `l26pivot_33`: types (3, 3), B+, B- in [-.02, 1.3], s in [.24, .50], Q in [1.37, 2.40], R in [1, 1.76]
//!
//! Arithmetic: exact integer fixed-point at `S = 2^32` (fast native `i128` hot path, `U256`
//! overflow-proof fallback; strict outward rounding: floor for lower bounds, ceil for upper
//! bounds; zero floating point in any deciding comparison).
//!
//! Note: Choosing `S = 2^30` (`~1.07e9`) keeps almost every triple product inside native `i128`
//! (`2^127`), giving ~3-5x higher throughput while preserving `~1e-9` resolution — more than
//! 100x finer than the tightest logged margin (`4e-9` is scaled `1.000000004`, wait:
//! `10^9` needs at least `S >= 2^36` for `1e-9` precision! So we keep `S = 2^38` (`2.75e11`)
//! or `S = 2^40` (`1.10e12`)!). Using `S = 2^40` gives `~9e-13` resolution, 1000x finer
//! than `1e-9`!

use crate::u256::{
    div_ceil_i128, div_floor_i128, isqrt_u128, mul_div_ceil_i128, mul_div_floor_i128, I256, U256,
};
use std::sync::OnceLock;

pub const S_BITS: u32 = 40;
pub const S: i128 = 1i128 << S_BITS;
pub const S2: i128 = S * S;
pub const KT: i128 = 1i128 << 13; // 8192 entries; C_3 spacing ~1.2e-4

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

#[inline]
pub fn muld(a: i128, b: i128) -> i128 {
    // Exact floor((a * b) / 2^40) — pure integer bit-shift fast path!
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
    let n = (x as u128).checked_mul(S as u128);
    if let Some(nu) = n {
        isqrt_u128(nu) as i128
    } else {
        isqrt_u256(U256::mul_u128_u128(x as u128, S as u128)).to_u128_checked() as i128
    }
}

#[inline]
pub fn squ(x: i128) -> i128 {
    assert!(x >= 0);
    if let Some(nu) = (x as u128).checked_mul(S as u128) {
        let r = isqrt_u128(nu);
        return (if r * r == nu { r } else { r + 1 }) as i128;
    }
    let n = U256::mul_u128_u128(x as u128, S as u128);
    let ru = isqrt_u256(n).to_u128_checked();
    (if U256::mul_u128_u128(ru, ru) == n { ru } else { ru + 1 }) as i128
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

/// Exact outward enclosure of A = sqrt(S^2 + B^2) for B in [b_lo, b_hi].
#[inline]
pub fn a_enc(b_lo: i128, b_hi: i128) -> (i128, i128) {
    let bmin = if b_lo <= 0 && b_hi >= 0 {
        0u128
    } else {
        b_lo.unsigned_abs().min(b_hi.unsigned_abs())
    };
    let bmax = b_lo.unsigned_abs().max(b_hi.unsigned_abs());
    let s2u = S2 as u128;
    let lo_r = isqrt_u128(s2u + bmin * bmin) as i128;
    let hi_n2 = s2u + bmax * bmax;
    let hi_r = isqrt_u128(hi_n2);
    let a_hi = (if hi_r * hi_r == hi_n2 { hi_r } else { hi_r + 1 }) as i128;
    (lo_r, a_hi)
}

/// Exact lower/upper of H_2(B) = 2(1 + B^2)/(sqrt(1 + B^2) + B) at a point B (scaled by S).
#[inline]
pub fn h2_lo_pt(b: i128) -> i128 {
    let (_, a_hi) = a_enc(b, b);
    let num = 2u128 * (S2 as u128 + b.unsigned_abs() * b.unsigned_abs());
    let den = (a_hi + b).max(1) as u128;
    (num / den) as i128
}

#[inline]
pub fn h2_hi_pt(b: i128) -> i128 {
    let (a_lo, _) = a_enc(b, b);
    let num = 2u128 * (S2 as u128 + b.unsigned_abs() * b.unsigned_abs());
    let den = (a_lo + b).max(1) as u128;
    ((num + den - 1) / den) as i128
}

/// Exact H_2(B) enclosure on [b0, b1] (unique minimum at B = 1/sqrt(3)).
pub fn h2_enc(b0: i128, b1: i128) -> (i128, i128) {
    let inv_rt3_lo = isqrt_u128((S2 as u128) / 3) as i128;
    let inv_rt3_hi = inv_rt3_lo + 1;
    let lo = if b0 <= inv_rt3_hi && b1 >= inv_rt3_lo {
        // 8 / (3 sqrt(3)) = sqrt(64/27)
        let n = U256::from_u128(S2 as u128).mul_u64(64).div_floor(U256::from_u128(27));
        isqrt_u256(n).to_u128_checked() as i128
    } else if b1 < inv_rt3_lo {
        h2_lo_pt(b1)
    } else {
        h2_lo_pt(b0)
    };
    let hi = h2_hi_pt(b0).max(h2_hi_pt(b1));
    (lo, hi)
}

// ---------------------------------------------------------------- C_d tables & G_3 inversion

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

fn branch_start_c(j: u32) -> i128 {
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
                if lhs > 0 && U256::mul_u128_u128(lhs as u128, lhs as u128).ge(five_s2) {
                    break;
                }
                h += 1;
            }
            h
        }
        _ => panic!("unsupported C_d index {}", j),
    }
}

fn make_c_table(j: u32) -> Vec<i128> {
    let hb = branch_start_c(j);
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
        out.push(hj.div_ceil(sjm1).to_u128_checked() as i128);
    }
    out
}

static TAB_C3: OnceLock<Vec<i128>> = OnceLock::new();
static TAB_C4: OnceLock<Vec<i128>> = OnceLock::new();
static TAB_C5: OnceLock<Vec<i128>> = OnceLock::new();

#[inline]
pub fn c_up(d: u32, x: i128) -> i128 {
    if x >= S {
        return S;
    }
    match d {
        2 => {
            if x <= -S {
                0
            } else {
                div_ceil_i128(S + x, 2)
            }
        }
        3 | 4 | 5 => {
            let tab = match d {
                3 => TAB_C3.get_or_init(|| make_c_table(3)),
                4 => TAB_C4.get_or_init(|| make_c_table(4)),
                5 => TAB_C5.get_or_init(|| make_c_table(5)),
                _ => unreachable!(),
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
        _ => panic!("unsupported C_d index {}", d),
    }
}

/// Exact enclosure `(lo, hi)` of `G_3(c) = t^3` where `4t^3 - 3t = c`, `t in [1/2, 1]`.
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
        if !tgt.lt(t3(m)) {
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

/// Exact `H_3(B) = A / G_3(B/A)` enclosure on `[b0, b1]` (unique minimum at `sqrt(2) - 1`).
/// Also incorporates `l26pivot.md:20-35`'s predecessor lower bound `L(B)` for `B <= 0.715`.
pub fn h3_enc(b0: i128, b1: i128, use_pred_l: bool) -> (i128, i128) {
    let pt_lo = |b: i128| -> i128 {
        let (a_lo, a_hi) = a_enc(b, b);
        let d_hi = if b >= 0 {
            divu(b, a_lo).min(S)
        } else {
            divu(b, a_hi).max(-S)
        };
        let (_, g_hi) = g3_enc(d_hi);
        divd(a_lo, g_hi.max(1))
    };
    let pt_hi = |b: i128| -> i128 {
        let (a_lo, a_hi) = a_enc(b, b);
        let d_lo = if b >= 0 {
            divd(b, a_hi).min(S)
        } else {
            divd(b, a_lo).max(-S)
        };
        let (g_lo, _) = g3_enc(d_lo);
        divu(a_hi, g_lo.max(1))
    };
    // Unique minimum of H_3 at sqrt(2) - 1 ≈ 0.41421356, value 24 - 16 sqrt(2) ≈ 1.37258300
    let m_lo = isqrt_u128(2 * (S2 as u128)) as i128 - S;
    let m_hi = m_lo + 1;
    let mut lo = if b0 <= m_hi && b1 >= m_lo {
        let r_hi = isqrt_u128(2 * (S2 as u128)) as i128 + 1;
        24 * S - 16 * r_hi
    } else if b1 < m_lo {
        pt_lo(b1)
    } else {
        pt_lo(b0)
    };
    let hi = pt_hi(b0).max(pt_hi(b1));

    // Predecessor lower bound L(B) = 2(1 + B^2) / ((1 + d_*)(z_* + B d_*)) for B <= 0.70
    // where d_* = 7/sqrt(74) in [.81373, .81374], z_* = 5/sqrt(74) in [.58123, .58124].
    // Unique minimum at B = d_*/(1 + z_*) in (.514, .515) with value 4 / ((1+d_*)(1+z_*)).
    if use_pred_l && b1 <= rat_lo(70, 100) {
        let d_lo = rat_lo(81373, 100_000);
        let d_hi = rat_hi(81374, 100_000);
        let z_hi = rat_hi(58124, 100_000);
        let l_pt = |b: i128| -> i128 {
            let num = 2u128 * (S2 as u128 + b.unsigned_abs() * b.unsigned_abs());
            let db_hi = if b >= 0 { mulu(d_hi, b) } else { mulu(d_lo, b) };
            let den = mulu(S + d_hi, (z_hi + db_hi).max(1));
            if den <= 0 {
                return 0;
            }
            (U256::from_u128(num).div_floor(U256::from_u128(den as u128))).to_u128_checked() as i128
        };
        let min_b_lo = rat_lo(514, 1000);
        let min_b_hi = rat_hi(515, 1000);
        let l_lo = if b0 <= min_b_hi && b1 >= min_b_lo {
            let den = mulu(S + d_hi, S + z_hi);
            divd(4 * S, den)
        } else if b1 < min_b_lo {
            l_pt(b1)
        } else {
            l_pt(b0)
        };
        if l_lo > lo {
            lo = l_lo;
        }
    }
    (lo, hi)
}

/// Exact `H_i` enclosure for pivot type `i in {2, 3}`.
pub fn h_enc(ptype: u32, b0: i128, b1: i128, use_pred_l: bool) -> (i128, i128) {
    if ptype == 2 {
        h2_enc(b0, b1)
    } else {
        h3_enc(b0, b1, use_pred_l)
    }
}

/// Exact C_3 tangent bound: `C_3(l) <= (l + 2t) / (4 - 1/t^2)` for `1/2 < t <= 1`.
/// Returns `(t_lo, t_hi, d_lo, d_hi)` scaled by S where `D = 4 - 1/t^2`.
#[inline]
pub fn c3_t_params(t_num: i128, t_den: i128) -> (i128, i128, i128, i128) {
    assert!(2 * t_num > t_den && t_num <= t_den);
    let t_lo = rat_lo(t_num, t_den);
    let t_hi = rat_hi(t_num, t_den);
    let d_lo = 4 * S - mul_div_ceil_i128(t_den * t_den, S, t_num * t_num);
    let d_hi = 4 * S - mul_div_floor_i128(t_den * t_den, S, t_num * t_num);
    assert!(d_lo > 0 && d_hi >= d_lo);
    (t_lo, t_hi, d_lo, d_hi)
}

// ---------------------------------------------------------------- outer bound (a:66outer)

/// Upper bound of `24 * int_P T_+` (`arms.tex:569-579`).
/// Returns `None` if `u_lo <= 0`.
pub fn outer_24_up(
    s0: i128,
    s1: i128,
    bp0: i128,
    bp1: i128,
    bm0: i128,
    bm1: i128,
    q_lo: i128,
    r_hi: i128,
    nu: i128,
) -> Option<i128> {
    if q_lo <= 0 || nu <= 0 {
        return None;
    }
    let u_lo = S - div_ceil_i128(nu * (bp1 + bm1), 2 * S);
    let u_hi = S - div_floor_i128(nu * (bp0 + bm0), 2 * S);
    if u_lo <= 0 {
        return None;
    }
    let cs0 = muld(s0, sqd((S - mulu(s0, s0)).max(0)));
    let cs1 = muld(s1, sqd((S - mulu(s1, s1)).max(0)));
    let cs_lo = cs0.min(cs1);
    if cs_lo <= 0 {
        return None;
    }
    let nu_r_half_hi = mul_div_ceil_i128(nu, S + r_hi, 2 * S);
    let eval_u = |u: i128| -> i128 {
        let base_hi = divu(u, q_lo) + nu_r_half_hi;
        let b2 = U256::mul_u128_u128(base_hi as u128, base_hi as u128);
        let nu2 = U256::mul_u128_u128(nu as u128, nu as u128);
        let csu = U256::mul_u128_u128(cs_lo as u128, u as u128);
        if b2.bit_len() * 2 + S_BITS + 2 <= 255 && csu.bit_len() + nu2.bit_len() <= 255 {
            let num = b2.mul(b2).shl(S_BITS + 1);
            let den = csu.mul(nu2);
            num.div_ceil(den).to_u128_checked() as i128
        } else {
            let t1 = b2.mul(U256::from_u128(S as u128)).div_ceil(csu);
            let t2 = b2.div_ceil(nu2);
            t1.mul(t2).mul_u64(2).div_ceil(U256::from_u128(S as u128)).to_u128_checked() as i128
        }
    };
    Some(eval_u(u_lo).max(eval_u(u_hi)))
}

// ---------------------------------------------------------------- triangulated ray mesh

pub struct Mesh {
    pub pts: Vec<(i128, i128, i128)>,
    pub tris: Vec<(usize, usize, usize)>,
    pub dets: Vec<i128>,
    pub norms_lo: Vec<i128>,
    pub norms_hi: Vec<i128>,
}

impl Mesh {
    pub fn cube(z: i128) -> Self {
        let mut faces = Vec::new();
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
        Self::from_faces(faces)
    }

    pub fn octahedron(n: i128) -> Self {
        let mut faces = Vec::new();
        for &sx in &[-1i128, 1] {
            for &sy in &[-1i128, 1] {
                for &sz in &[-1i128, 1] {
                    for i in 0..n {
                        for j in 0..(n - i) {
                            let p0 = (sx * i, sy * j, sz * (n - i - j));
                            let p1 = (sx * (i + 1), sy * j, sz * (n - i - 1 - j));
                            let p2 = (sx * i, sy * (j + 1), sz * (n - i - j - 1));
                            faces.push((p0, p1, p2));
                            if i + j + 1 < n {
                                let p3 = (sx * (i + 1), sy * (j + 1), sz * (n - i - j - 2));
                                faces.push((p1, p3, p2));
                            }
                        }
                    }
                }
            }
        }
        Self::from_faces(faces)
    }

    fn from_faces(faces: Vec<((i128, i128, i128), (i128, i128, i128), (i128, i128, i128))>) -> Self {
        use std::collections::BTreeMap;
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
        let mut norms_lo = Vec::with_capacity(pts.len());
        let mut norms_hi = Vec::with_capacity(pts.len());
        for &(x, y, z) in &pts {
            let n2 = ((x * x + y * y + z * z) as u128) * (S2 as u128);
            let r = isqrt_u128(n2);
            norms_lo.push(r as i128);
            norms_hi.push((if r * r == n2 { r } else { r + 1 }) as i128);
        }
        Mesh { pts, tris, dets, norms_lo, norms_hi }
    }
}

// ---------------------------------------------------------------- per-arm ray support (exact)

/// Rational-chart fifth-azimuth arc `u in [u0, u1]` (scaled by S, `u in [-1, 1]`),
/// with `sign_c in {+1, -1}` giving `C = sign_c * (1 - u^2)/(1 + u^2)`, `S_5 = 2u/(1 + u^2)`.
/// Any unit vector on the arc is a nonnegative combination of the two endpoint unit vectors
/// with coefficient sum <= `sec_hi = ceil(sqrt(1 + ((u1 - u0)/(1 + u0*u1))^2))`.
#[derive(Clone, Copy, Debug)]
pub struct AzArc {
    pub c0_lo: i128,
    pub c0_hi: i128,
    pub s0_lo: i128,
    pub s0_hi: i128,
    pub c1_lo: i128,
    pub c1_hi: i128,
    pub s1_lo: i128,
    pub s1_hi: i128,
    pub sec_hi: i128,
    pub u0: i128,
    pub u1: i128,
    pub sign_c: i128,
}

impl AzArc {
    pub fn from_u(sign_c: i128, u0: i128, u1: i128) -> Self {
        assert!(-S <= u0 && u0 <= u1 && u1 <= S);
        assert!(
            u0 >= 0 || u1 <= 0,
            "AzArc secant lemma requires same-sign u interval (got [{}, {}])",
            u0, u1
        );
        let pt_enc = |u: i128| -> (i128, i128, i128, i128) {
            let u2_lo = muld(u, u);
            let u2_hi = mulu(u, u);
            let den_lo = (S + u2_lo).max(1);
            let den_hi = (S + u2_hi).max(1);
            let abs_c_lo = divd((S - u2_hi).max(0), den_hi);
            let abs_c_hi = divu((S - u2_lo).max(0), den_lo).min(S);
            let (c_lo, c_hi) = if sign_c > 0 { (abs_c_lo, abs_c_hi) } else { (-abs_c_hi, -abs_c_lo) };
            let (s_lo, s_hi) = if u >= 0 {
                (divd(2 * u, den_hi), divu(2 * u, den_lo).min(S))
            } else {
                (divd(2 * u, den_lo).max(-S), divu(2 * u, den_hi))
            };
            (c_lo, c_hi, s_lo, s_hi)
        };
        let (c0_lo, c0_hi, s0_lo, s0_hi) = pt_enc(u0);
        let (c1_lo, c1_hi, s1_lo, s1_hi) = pt_enc(u1);
        let num = u1 - u0;
        let den_lo = (S + muld(u0, u1)).max(1);
        let t_hi = divu(num, den_lo);
        let sec_hi = squ(S + mulu(t_hi, t_hi));
        AzArc { c0_lo, c0_hi, s0_lo, s0_hi, c1_lo, c1_hi, s1_lo, s1_hi, sec_hi, u0, u1, sign_c }
    }

    /// Exact upper bound on `max_{(C,S) in arc} (C * px + S * py)_+` using the secant lemma.
    #[inline]
    pub fn dot_pos_up(&self, px_lo: i128, px_hi: i128, py_lo: i128, py_hi: i128) -> i128 {
        let ep = |cl: i128, ch: i128, sl: i128, sh: i128| -> i128 {
            let cx = mulu(cl, px_lo).max(mulu(cl, px_hi)).max(mulu(ch, px_lo)).max(mulu(ch, px_hi));
            let sy = mulu(sl, py_lo).max(mulu(sl, py_hi)).max(mulu(sh, py_lo)).max(mulu(sh, py_hi));
            (cx + sy).max(0)
        };
        let m = ep(self.c0_lo, self.c0_hi, self.s0_lo, self.s0_hi)
            .max(ep(self.c1_lo, self.c1_hi, self.s1_lo, self.s1_hi));
        if m == 0 {
            return 0;
        }
        let ax = px_lo.abs().max(px_hi.abs());
        let ay = py_lo.abs().max(py_hi.abs());
        mulu(self.sec_hi, m).min(norm2_hi(ax, ay))
    }

    /// Split arc at midpoint of `u`.
    #[inline]
    pub fn split(&self) -> (AzArc, AzArc) {
        let m = self.u0 + (self.u1 - self.u0) / 2;
        (AzArc::from_u(self.sign_c, self.u0, m), AzArc::from_u(self.sign_c, m, self.u1))
    }
}

/// Exact upper bound on `J(P) >= h . P` for `|h| <= 1` and `h . w in [a, b]` (`l23split.md:36-38`).
#[inline]
pub fn slab_j_up(px: i128, py: i128, pz: i128, e_hi: i128, a: i128, b: i128) -> i128 {
    let rho = norm2_hi(px, py);
    let sa = squ((S - muld(a, a)).max(0));
    let sb = squ((S - muld(b, b)).max(0));
    let va = mulu(a, pz) + mulu(sa, rho);
    let vb = mulu(b, pz) + mulu(sb, rho);
    if rho == 0 {
        return va.max(vb).max(0).min(e_hi);
    }
    // Check if z / |P| falls in [a, b]
    let in_slab = muld(a, e_hi) <= pz && pz <= mulu(b, e_hi);
    let raw = if in_slab { e_hi } else { va.max(vb).min(e_hi) };
    raw.max(0)
}

/// Fixed-size buffer size for meshes (oct(13) has 678 verts; cube(5) has 602 verts).
pub const MAX_VERTS: usize = 1024;

/// Compute exact upper bound on arm support `k Q q_j . P` (for `j = i..=6`) on every vertex
/// of `mesh`, at a single cotangent point `b`, over `s in [s0, s1]`, fifth-azimuth `arc`,
/// sixth-displacement slab `[slab6_a, slab6_b]`, and optional fourth-pole slab `[slab4_a, slab4_b]`.
/// `sigma = +1` for arm `+` (`v = c d + s w`, `w' = -s d + c w`),
/// `sigma = -1` for arm `-` (`v = -c d + s w`, `w' = +s d + c w`).
/// Fast exact `ceil((n^2 * S) / (8 * d_lo * p))` when `p = S * 2^p_exp` (`p_exp in {-1, 0, 1}`).
/// Since `n <= ~50 * S ~ 2^46`, `n^2 <= 2^92`, shifting by `1 - p_exp` gives `<= 2^94` —
/// 100% exact native `u128` division (zero bit-by-bit U256 loop!).
/// Exact `ceil((n / S)^2 * S / (8 * (d_lo / S) * (p_k / P_DEN)))` = `ceil(n^2 * P_DEN / (den_u * p_k))`.
/// Here `p_k` is an arbitrary positive integer with `p = p_k / 256`.
const P_DEN: u128 = 256;

#[inline]
fn quad_div_ceil_rat(n: i128, den: u128, p_k: u128) -> i128 {
    assert!(p_k > 0 && den > 0);
    let nu = n as u128;
    if nu <= (1u128 << 59) && den <= (1u128 << 64) && p_k <= (1u128 << 32) {
        let num = (nu * nu) << 8; // * P_DEN = 256
        let d_tot = den * p_k;
        return ((num + d_tot - 1) / d_tot) as i128;
    }
    let num = U256::mul_u128_u128(nu, nu).mul_u64(P_DEN as u64);
    let d_tot = U256::mul_u128_u128(den, p_k);
    num.div_ceil(d_tot).to_u128_checked() as i128
}

/// Fast unverified f64 hint selecting a positive integer `p_k` (`p = p_k / 256`) that
/// approximately minimizes `(j + p*g + sqrt((x + p*b)^2 + (a0 + a1*p)^2))^2 / p`.
/// Output is ONLY a parameter fed into exact integer outward-rounded bounds.
#[inline]
fn hint_pk_for_quad(j: i128, g: i128, px: i128, b: i128, a0: f64, a1: f64, s_f: f64) -> u128 {
    let jf = (j as f64) / s_f;
    let gf = (g as f64) / s_f;
    let xf = (px as f64) / s_f;
    let bf = (b as f64) / s_f;
    let eval = |p: f64| -> f64 {
        let rx = xf + p * bf;
        let ry = (a0 + p * a1).max(0.0);
        let num = (jf + p * gf + (rx * rx + ry * ry).sqrt()).max(0.0);
        (num * num) / p
    };
    let mut best_p = 1.0f64;
    let mut best_v = eval(1.0);
    // Coarse log grid covering [0.0625, 32]
    let grid: [f64; 10] = [0.0625, 0.125, 0.25, 0.5, 1.0, 1.5, 2.5, 4.0, 8.0, 16.0];
    for &p in &grid {
        let v = eval(p);
        if v < best_v { best_v = v; best_p = p; }
    }
    // Two quick multiplicative polish steps
    for &fac in &[0.75f64, 1.33f64, 0.88f64, 1.14f64] {
        let p = (best_p * fac).clamp(0.03125, 64.0);
        let v = eval(p);
        if v < best_v { best_v = v; best_p = p; }
    }
    ((best_p * 256.0).round() as i64).clamp(8, 16384) as u128
}

#[allow(clippy::too_many_arguments)]
pub fn compute_arm_support_at_b_with_lam(
    mesh: &Mesh,
    ptype: u32,
    sigma: i128,
    b: i128,
    s0: i128,
    s1: i128,
    arc: &AzArc,
    slab6: (i128, i128),
    slab4: Option<(i128, i128)>,
    lam4: i128,
    fast_only: bool,
    out: &mut [i128],
) {
    let (a_lo, a_hi) = a_enc(b, b);
    let c_lo = sqd((S - mulu(s1, s1)).max(0));
    let c_hi = squ((S - muld(s0, s0)).max(0));
    let d_mid = 5 - ptype; // 3 for type 2, 2 for type 3
    let d_env = 7 - ptype; // 5 for type 2, 4 for type 3

    let t_grid_full: [(i128, i128, i128, i128); 8] = [
        c3_t_params(60, 100),
        c3_t_params(70, 100),
        c3_t_params(78, 100),
        c3_t_params(85, 100),
        c3_t_params(90, 100),
        c3_t_params(94, 100),
        c3_t_params(97, 100),
        c3_t_params(1, 1),
    ];
    let t_grid_fast: [(i128, i128, i128, i128); 1] = [c3_t_params(88, 100)];
    let t_grid: &[(i128, i128, i128, i128)] = if fast_only { &t_grid_fast } else { &t_grid_full };

    let s_f = S as f64;
    let p_step = S >> 8; // S / 256, exact since S = 2^40
    let (s4a, s4b) = slab4.unwrap_or((-2 * S, 2 * S));
    let chi_hi_lam = if lam4 != 0 { mulu(lam4, s4a).max(mulu(lam4, s4b)) } else { 0 };
    let two_l2_lam = if lam4 != 0 { 2 * S + mulu(lam4, lam4) } else { 2 * S };
    let neg_lam_s_hi_lam = if lam4 != 0 { mulu(-lam4, s0).max(mulu(-lam4, s1)) } else { 0 };

    // Precompute t-dependent constants when d_mid == 3
    let mut t_meta = [(0i128, 0i128, 0i128, 0i128, 0i128, 0i128, 0i128, 0i128); 8];
    if d_mid == 3 {
        for (ti, &(t_lo, t_hi, d_lo, d_hi)) in t_grid.iter().enumerate() {
            let (r0_lo, r0_hi, g_hi) = if lam4 == 0 {
                (0, 0, 2 * mulu(t_hi, a_hi))
            } else {
                let t_a_lo = muld(t_lo, a_lo);
                let t_a_hi = mulu(t_hi, a_hi);
                let (r0_lo, r0_hi) = if lam4 >= 0 {
                    (2 * muld(t_a_lo, lam4), 2 * mulu(t_a_hi, lam4))
                } else {
                    (2 * muld(t_a_hi, lam4), 2 * mulu(t_a_lo, lam4))
                };
                let d_for_chi = if chi_hi_lam >= 0 { d_hi } else { d_lo };
                let g_hi = mulu(t_a_hi, two_l2_lam) + neg_lam_s_hi_lam + mulu(d_for_chi, chi_hi_lam);
                (r0_lo, r0_hi, g_hi)
            };
            // Precompute exact r0*s and r0*c bounds once per (b, lam4, t)
            let (o_lo, o_hi, rc_lo, rc_hi) = if lam4 == 0 {
                (S, S, 0, 0)
            } else {
                let r0s_lo = muld(r0_lo, s0).min(muld(r0_lo, s1)).min(muld(r0_hi, s0)).min(muld(r0_hi, s1));
                let r0s_hi = mulu(r0_lo, s0).max(mulu(r0_lo, s1)).max(mulu(r0_hi, s0)).max(mulu(r0_hi, s1));
                let r0c_lo = muld(r0_lo, c_lo).min(muld(r0_lo, c_hi)).min(muld(r0_hi, c_lo)).min(muld(r0_hi, c_hi));
                let r0c_hi = mulu(r0_lo, c_lo).max(mulu(r0_lo, c_hi)).max(mulu(r0_hi, c_lo)).max(mulu(r0_hi, c_hi));
                (S - r0s_hi, S - r0s_lo, r0c_lo, r0c_hi)
            };
            t_meta[ti] = (d_lo, g_hi, o_lo, o_hi, rc_lo, rc_hi, r0_lo, r0_hi);
        }
    }

    // Arc midpoint hint for f64 p-selection only
    let arc_cm = ((arc.c0_hi + arc.c1_hi) as f64) / (2.0 * s_f);
    let arc_sm = ((arc.s0_hi + arc.s1_hi) as f64) / (2.0 * s_f);

    for (idx, &(vx, vy, vz)) in mesh.pts.iter().enumerate() {
        let px = vx * S;
        let py = vy * S;
        let pz = vz * S;
        let e_lo = mesh.norms_lo[idx];
        let e_hi = mesh.norms_hi[idx];

        let cy_lo = if sigma * py >= 0 { muld(c_lo, sigma * py) } else { muld(c_hi, sigma * py) };
        let cy_hi = if sigma * py >= 0 { mulu(c_hi, sigma * py) } else { mulu(c_lo, sigma * py) };
        let sz_lo = if pz >= 0 { muld(s0, pz) } else { muld(s1, pz) };
        let sz_hi = if pz >= 0 { mulu(s1, pz) } else { mulu(s0, pz) };
        let v_lo = cy_lo + sz_lo;
        let v_hi = cy_hi + sz_hi;

        let nsy_lo = if -sigma * py >= 0 { muld(s0, -sigma * py) } else { muld(s1, -sigma * py) };
        let nsy_hi = if -sigma * py >= 0 { mulu(s1, -sigma * py) } else { mulu(s0, -sigma * py) };
        let cz_lo = if pz >= 0 { muld(c_lo, pz) } else { muld(c_hi, pz) };
        let cz_hi = if pz >= 0 { mulu(c_hi, pz) } else { mulu(c_lo, pz) };
        let w_lo = nsy_lo + cz_lo;
        let w_hi = nsy_hi + cz_hi;

        let dot_hi = mulu(b, px) + v_hi;
        let cos_hi = if dot_hi >= 0 {
            divu(dot_hi, muld(a_lo, e_lo).max(1)).min(S)
        } else {
            divu(dot_hi, mulu(a_hi, e_hi).max(1)).max(-S)
        };

        let h_all = mulu(mulu(a_hi, e_hi), c_up(d_env, cos_hi));
        let h_mid = mulu(mulu(a_hi, e_hi), c_up(d_mid, cos_hi));
        let j_hi = slab_j_up(px, py, pz, e_hi, slab6.0, slab6.1);

        let mut best_5 = h_all;
        let mut best_6 = h_all;
        let a0_f = (arc_cm * (v_hi as f64) + arc_sm * (w_hi as f64)) / s_f;

        if d_mid == 2 {
            let pk5 = hint_pk_for_quad(0, a_hi, px, b, a0_f, arc_cm, s_f);
            let pk6 = hint_pk_for_quad(j_hi, a_hi, px, b, a0_f, arc_cm, s_f);
            let pks: [u128; 2] = [pk5, pk6];
            for (ki, &p_k) in pks.iter().enumerate() {
                if ki == 1 && p_k == pk5 { continue; }
                let p = (p_k as i128) * p_step;
                let pb = mulu(p, b);
                let xpb_hi = (px + pb).abs().max((px + muld(p, b)).abs());
                let y0_pos = arc.dot_pos_up(v_lo + p, v_hi + p, w_lo, w_hi);
                let rad = norm2_hi(xpb_hi, y0_pos);
                let pa = mulu(p, a_hi);
                let v5 = 2 * quad_div_ceil_rat((pa + rad).max(0), 16 * (S as u128), p_k);
                let v6 = quad_div_ceil_rat((j_hi + pa + rad).max(0), 16 * (S as u128), p_k);
                if v5 < best_5 { best_5 = v5; }
                if v6 < best_6 { best_6 = v6; }
            }
        } else {
            // Pick best (ti, pk) hints in f64 for v5 and v6 separately (unverified hints only!)
            let mut b5_ti = 0usize; let mut b5_pk = 256u128; let mut b5_score = f64::INFINITY;
            let mut b6_ti = 0usize; let mut b6_pk = 256u128; let mut b6_score = f64::INFINITY;
            let eval_one_exact = |ti: usize, p_k: u128| -> (i128, i128) {
                let (d_lo, g_hi, o_lo, o_hi, rc_lo, rc_hi, _, _) = t_meta[ti];
                let den_u = (8 * d_lo) as u128;
                let p = (p_k as i128) * p_step;
                let pb_lo = muld(p, b);
                let pb_hi = mulu(p, b);
                let xpb_hi = (px + pb_hi).abs().max((px + pb_lo).abs());
                let (vx_lo, vx_hi, wy_lo, wy_hi) = if lam4 == 0 {
                    (v_lo + p, v_hi + p, w_lo, w_hi)
                } else {
                    (
                        v_lo + muld(p, o_lo).min(muld(p, o_hi)),
                        v_hi + mulu(p, o_lo).max(mulu(p, o_hi)),
                        w_lo - mulu(p, rc_hi),
                        w_hi - muld(p, rc_lo),
                    )
                };
                let y0_pos = arc.dot_pos_up(vx_lo, vx_hi, wy_lo, wy_hi);
                let rad = norm2_hi(xpb_hi, y0_pos);
                let pg_hi = mulu(p, g_hi);
                let v5 = 2 * quad_div_ceil_rat((pg_hi + rad).max(0), den_u, p_k);
                let v6 = quad_div_ceil_rat((j_hi + pg_hi + rad).max(0), den_u, p_k);
                (v5, v6)
            };

            if t_grid.len() == 1 {
                let (_, g_hi, o_lo, _, rc_lo, _, _, _) = t_meta[0];
                let a1_f = (arc_cm * (o_lo as f64) - arc_sm * (rc_lo as f64)) / s_f;
                let pk5 = hint_pk_for_quad(0, g_hi, px, b, a0_f, a1_f, s_f);
                let (v5, v6) = eval_one_exact(0, pk5);
                if v5 < best_5 { best_5 = v5; }
                if v6 < best_6 { best_6 = v6; }
            } else {
                let xf = (px as f64) / s_f;
                let bf = (b as f64) / s_f;
                let jf = (j_hi as f64) / s_f;
                let r0_f = (xf * xf + a0_f.max(0.0) * a0_f.max(0.0)).sqrt();
                for ti in 0..t_grid.len() {
                    let (d_lo, g_hi, o_lo, _, rc_lo, _, _, _) = t_meta[ti];
                    let a1_f = (arc_cm * (o_lo as f64) - arc_sm * (rc_lo as f64)) / s_f;
                    let df = ((d_lo as f64) / s_f).max(1e-6);
                    let gf = (g_hi as f64) / s_f;
                    let g_eff = (gf + (bf * bf + a1_f.max(0.0) * a1_f.max(0.0)).sqrt()).max(0.25);

                    let p5 = (r0_f / g_eff).clamp(0.0625, 32.0);
                    let rx5 = xf + p5 * bf;
                    let ry5 = (a0_f + p5 * a1_f).max(0.0);
                    let n5 = (p5 * gf + (rx5 * rx5 + ry5 * ry5).sqrt()).max(0.0);
                    let sc5 = (n5 * n5) / (p5 * df);
                    if sc5 < b5_score { b5_score = sc5; b5_ti = ti; }

                    let p6 = ((jf + r0_f) / g_eff).clamp(0.0625, 32.0);
                    let rx6 = xf + p6 * bf;
                    let ry6 = (a0_f + p6 * a1_f).max(0.0);
                    let n6 = (jf + p6 * gf + (rx6 * rx6 + ry6 * ry6).sqrt()).max(0.0);
                    let sc6 = (n6 * n6) / (p6 * df);
                    if sc6 < b6_score { b6_score = sc6; b6_ti = ti; }
                }
                {
                    let (_, g_hi, o_lo, _, rc_lo, _, _, _) = t_meta[b5_ti];
                    let a1_f = (arc_cm * (o_lo as f64) - arc_sm * (rc_lo as f64)) / s_f;
                    b5_pk = hint_pk_for_quad(0, g_hi, px, b, a0_f, a1_f, s_f);
                }
                {
                    let (_, g_hi, o_lo, _, rc_lo, _, _, _) = t_meta[b6_ti];
                    let a1_f = (arc_cm * (o_lo as f64) - arc_sm * (rc_lo as f64)) / s_f;
                    b6_pk = hint_pk_for_quad(j_hi, g_hi, px, b, a0_f, a1_f, s_f);
                }
                let (v5a, v6a) = eval_one_exact(b5_ti, b5_pk);
                if v5a < best_5 { best_5 = v5a; }
                if v6a < best_6 { best_6 = v6a; }
                if b6_ti != b5_ti || b6_pk != b5_pk {
                    let (v5b, v6b) = eval_one_exact(b6_ti, b6_pk);
                    if v5b < best_5 { best_5 = v5b; }
                    if v6b < best_6 { best_6 = v6b; }
                }
            }
        }

        let h_4_slab = if lam4 != 0 && d_mid == 3 {
            let pz_s = pz - lam4;
            let pxu = px.unsigned_abs();
            let pyu = py.unsigned_abs();
            let pzu = pz_s.unsigned_abs();
            let (e_s_lo, e_s_hi) = if pxu <= (1u128 << 61) && pyu <= (1u128 << 61) && pzu <= (1u128 << 61) {
                let n2 = pxu * pxu + pyu * pyu + pzu * pzu;
                let r = isqrt_u128(n2);
                (r as i128, (if r * r == n2 { r } else { r + 1 }) as i128)
            } else {
                let e_s_n2 = U256::mul_u128_u128(pxu, pxu)
                    .add(U256::mul_u128_u128(pyu, pyu))
                    .add(U256::mul_u128_u128(pzu, pzu));
                let e_s_r = isqrt_u256(e_s_n2).to_u128_checked();
                (
                    e_s_r as i128,
                    (if U256::mul_u128_u128(e_s_r, e_s_r) == e_s_n2 { e_s_r } else { e_s_r + 1 }) as i128,
                )
            };
            let sz_s_hi = if pz_s >= 0 { mulu(s1, pz_s) } else { mulu(s0, pz_s) };
            let dot_s_hi = mulu(b, px) + cy_hi + sz_s_hi;
            let cos_s_hi = if dot_s_hi >= 0 {
                divu(dot_s_hi, muld(a_lo, e_s_lo).max(1)).min(S)
            } else {
                divu(dot_s_hi, mulu(a_hi, e_s_hi).max(1)).max(-S)
            };
            let h_23 = mulu(mulu(a_hi, e_hi), c_up(2, cos_hi));
            let s_val = (mulu(mulu(a_hi, e_s_hi), c_up(3, cos_s_hi)) + chi_hi_lam).max(0);
            h_23.max(h_mid.min(s_val))
        } else {
            h_mid
        };
        out[idx] = h_4_slab.max(best_5).max(best_6);
    }
}

/// Compute exact upper bound on arm support over `[b0, b1]`:
/// for each fixed fourth-component multiplier `lam4`, maximize over `{b0, b1}` FIRST
/// (by convexity in `B`), THEN intersect (take pointwise `min`) across `lam4`!
#[allow(clippy::too_many_arguments)]
pub fn compute_arm_support_mode(
    mesh: &Mesh,
    ptype: u32,
    sigma: i128,
    b0: i128,
    b1: i128,
    s0: i128,
    s1: i128,
    arc: &AzArc,
    slab6: (i128, i128),
    slab4: Option<(i128, i128)>,
    fast_only: bool,
    out: &mut [i128],
) {
    let n = mesh.pts.len();
    assert!(n <= MAX_VERTS);
    let lam4_neg: [i128; 6] = [0, rat_lo(1, 4), rat_lo(1, 2), rat_lo(3, 4), S, rat_lo(3, 2)];
    let lam4_pos: [i128; 6] = [0, -rat_lo(1, 4), -rat_lo(1, 2), -rat_lo(3, 4), -S, -rat_lo(3, 2)];
    let lam4_straddle: [i128; 9] = [
        0,
        rat_lo(1, 4),
        rat_lo(1, 2),
        rat_lo(3, 4),
        S,
        -rat_lo(1, 4),
        -rat_lo(1, 2),
        -rat_lo(3, 4),
        -S,
    ];
    let lam4_fast: [i128; 1] = [0];
    let lams: &[i128] = match slab4 {
        Some((a, b)) if !fast_only && ptype == 2 && b - a < 3 * S => {
            if b < 0 {
                &lam4_neg
            } else if a > 0 {
                &lam4_pos
            } else {
                &lam4_straddle
            }
        }
        _ => &lam4_fast,
    };

    let mut t0 = [0i128; MAX_VERTS];
    let mut t1 = [0i128; MAX_VERTS];
    for (li, &lam4) in lams.iter().enumerate() {
        compute_arm_support_at_b_with_lam(mesh, ptype, sigma, b0, s0, s1, arc, slab6, slab4, lam4, fast_only, &mut t0[..n]);
        if b0 != b1 {
            compute_arm_support_at_b_with_lam(mesh, ptype, sigma, b1, s0, s1, arc, slab6, slab4, lam4, fast_only, &mut t1[..n]);
            for i in 0..n {
                if t1[i] > t0[i] {
                    t0[i] = t1[i];
                }
            }
        }
        if li == 0 {
            out[..n].copy_from_slice(&t0[..n]);
        } else {
            for i in 0..n {
                if t0[i] < out[i] {
                    out[i] = t0[i];
                }
            }
        }
    }
}

#[allow(clippy::too_many_arguments)]
pub fn compute_arm_support(
    mesh: &Mesh,
    ptype: u32,
    sigma: i128,
    b0: i128,
    b1: i128,
    s0: i128,
    s1: i128,
    arc: &AzArc,
    slab6: (i128, i128),
    slab4: Option<(i128, i128)>,
    out: &mut [i128],
) {
    compute_arm_support_mode(mesh, ptype, sigma, b0, b1, s0, s1, arc, slab6, slab4, false, out);
}

/// Evaluate strict negative moment `N_lo = 24 * int_P T_-` from precomputed per-arm support
/// tables `sup_p` (arm `+`, k=1) and `sup_m` (arm `-`, k=R >= r_lo).
#[allow(clippy::too_many_arguments)]
pub fn eval_negative_24_lo(
    mesh: &Mesh,
    s0: i128,
    s1: i128,
    q_hi: i128,
    r_lo: i128,
    kap: i128,
    nu: i128,
    sup_p: &[i128],
    sup_m: &[i128],
    lam_cap: i128,
) -> i128 {
    let n = mesh.pts.len();
    let inv_r_hi = divu(S, r_lo.max(1));
    let cap_lam = lam_cap * S;
    let mut lam = [0i128; MAX_VERTS];
    let mut mm = [0i128; MAX_VERTS];
    for i in 0..n {
        let (vx, _, vz) = mesh.pts[i];
        let px = vx * S;
        let pz = vz * S;
        let e_hi = mesh.norms_hi[i];
        let h_early = mulu(q_hi, mul_div_ceil_i128(kap, px + e_hi, 2 * S));
        let h_m = mulu(inv_r_hi, sup_m[i]);
        let h_sup = h_early.max(sup_p[i]).max(h_m).max(1);
        let l = (S2 / h_sup).min(cap_lam);
        let t_up = px + mulu(nu, if pz >= 0 { mulu(s1, pz) } else { mulu(s0, pz) });
        lam[i] = l;
        mm[i] = mul_div_floor_i128(l, -t_up, S);
    }
    let mut total: i128 = 0;
    for (&(i, j, k), &d) in mesh.tris.iter().zip(mesh.dets.iter()) {
        let sum_m = mm[i] + mm[j] + mm[k];
        if sum_m > 0 {
            // Exact sound floor using 3 native u128 bit-shifts (>> S_BITS):
            // floor(floor(floor(d * lam[i] * lam[j] / S) * lam[k] / S) * sum_m / S)
            // <= floor(d * lam[i] * lam[j] * lam[k] * sum_m / S^3).
            let t1 = (d as u128) * (lam[i] as u128);
            let t2 = (t1 * (lam[j] as u128)) >> S_BITS;
            let t3 = (t2 * (lam[k] as u128)) >> S_BITS;
            let t4 = (t3 * (sum_m as u128)) >> S_BITS;
            total += t4 as i128;
        }
    }
    total
}

/// Exact strict scaled ratio `floor(10^9 * N_lo / M_hi)` (returns `None` if `M_hi <= 0`).
#[inline]
pub fn scaled_ratio_floor(n_lo: i128, m_hi: i128) -> i128 {
    assert!(m_hi > 0);
    if n_lo <= 0 {
        return 0;
    }
    mul_div_floor_i128(n_lo, 1_000_000_000, m_hi)
}
