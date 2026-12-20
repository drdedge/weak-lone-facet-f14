//! Clean-room exact i128/U256 support & mesh helpers adapted from
//! `research/closeout/paths/rust66_s66u/src/s66u.rs` (kept untouched).
//!
//! Extended for S57k (`l26eps57`, `l26short`):
//!   - Supports suffix penultimate order `m in {1, 2, 3, 4}`:
//!     - `m = 1`: `S_3` (5-arm depth 3, suffix order `j = 3`)
//!     - `m = 2`: `S_2` (5-arm depth 2, suffix order `j = 4`)
//!     - `m = 3`: `L_3` (7-arm depth 3, suffix order `j = 5`)
//!     - `m = 4`: `L_2` (7-arm depth 2, suffix order `j = 6`)
//!   - Reuses `crate::tpk` scale `S = 2^40`, `KT = 2^14`, `c_up`, `g3_enc`, `muld/u`, `divd/u`,
//!     `sqd/u`, `norm2_hi`, `isqrt_u256`.

use crate::tpk::{
    c_up, divd, divu, g3_enc, isqrt_u256, muld, mulu, norm2_hi, rat_hi, rat_lo, sqd, squ, S, S2,
};
use crate::u256::{isqrt_u128, mul_div_ceil_i128, mul_div_floor_i128, U256};

pub const MAX_VERTS: usize = 1024;
const P_DEN: u128 = 256;

/// Exact outward enclosure of `A = sqrt(S^2 + B^2)` for `B in [b_lo, b_hi]`.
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

/// Exact `H_2(B) = A / G_2(B/A)` enclosure on `[b0, b1]` (unique minimum at `1/sqrt(3)`).
pub fn h2_enc(b0: i128, b1: i128) -> (i128, i128) {
    let inv_rt3_lo = isqrt_u128((S2 as u128) / 3) as i128;
    let inv_rt3_hi = inv_rt3_lo + 1;
    let lo = if b0 <= inv_rt3_hi && b1 >= inv_rt3_lo {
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

/// Exact `H_3(B) = A / G_3(B/A)` enclosure on `[b0, b1]` (unique minimum at `sqrt(2) - 1`).
/// Optional predecessor lower bound `L(B)` with `(d_*, z_*)`:
///   - `long_arm = true`: `L_3` with `d_* = 4/sqrt(41)`, `z_* = 5/sqrt(41)` (`B <= 0.215`, `l26eps57`).
///   - `long_arm = false`: `S_3` with `1/r <= (1+B^2)/(0.9*(0.6+0.8*B))` (`B <= 0.67`, `l26short`).
pub fn h3_enc_arm(b0: i128, b1: i128, long_arm: bool) -> (i128, i128) {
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

    if long_arm && b1 <= rat_lo(215, 1000) {
        // L_3 turn bound: 2(1+B^2) / ((1+d_*)(z_* + B d_*)), d_* = 4/sqrt(41), z_* = 5/sqrt(41).
        // Exact enclosure: 4/sqrt(41) in [0.624695, 0.624696], 5/sqrt(41) in [0.780868, 0.780869].
        let rt41_lo = isqrt_u128(41u128 * (S2 as u128)) as i128;
        let rt41_hi = rt41_lo + 1;
        let d_lo = divd(4 * S, rt41_hi);
        let d_hi = divu(4 * S, rt41_lo);
        let z_hi = divu(5 * S, rt41_lo);
        let l_pt = |b: i128| -> i128 {
            let num = 2u128 * (S2 as u128 + b.unsigned_abs() * b.unsigned_abs());
            let db_hi = if b >= 0 { mulu(d_hi, b) } else { mulu(d_lo, b) };
            let den = mulu(S + d_hi, (z_hi + db_hi).max(1));
            if den <= 0 {
                return 0;
            }
            U256::from_u128(num).div_floor(U256::from_u128(den as u128)).to_u128_checked() as i128
        };
        // Derivative of (1+B^2)/(z+dB) is zero at B* = (-z + sqrt(z^2+d^2))/d = (1 - z)/d ≈ 0.3508 > 0.215!
        // So strictly decreasing on [-0.44, 0.215] -> minimum at b1!
        let min_b = rat_lo(35, 100);
        let l_lo = if b1 <= min_b {
            l_pt(b1)
        } else if b0 >= min_b {
            l_pt(b0)
        } else {
            l_pt(b0).min(l_pt(b1))
        };
        if l_lo > lo {
            lo = l_lo;
        }
    } else if !long_arm && b1 <= rat_lo(67, 100) {
        // S_3 turn bound: (1 + B^2) / (0.9 * (0.6 + 0.8 B)), unique min at B = 0.5!
        let s_pt = |b: i128| -> i128 {
            let num = U256::from_u128(S2 as u128 + b.unsigned_abs() * b.unsigned_abs());
            let lin = rat_hi(6, 10)
                + if b >= 0 { mulu(rat_hi(8, 10), b) } else { mulu(rat_lo(8, 10), b) };
            let den = mulu(rat_hi(9, 10), lin.max(1));
            if den <= 0 {
                return 0;
            }
            num.div_floor(U256::from_u128(den as u128)).to_u128_checked() as i128
        };
        let b_half = S / 2;
        let s_lo = if b0 <= b_half && b1 >= b_half {
            // Exact minimum at B = 0.5: (1.25) / (0.9 * 1.0) = 1.25 / 0.9 = 25/18
            rat_lo(25, 18)
        } else if b1 < b_half {
            s_pt(b1)
        } else {
            s_pt(b0)
        };
        if s_lo > lo {
            lo = s_lo;
        }
    }
    (lo, hi)
}

/// Exact `C_3` tangent bound: `C_3(l) <= (l + 2t) / (4 - 1/t^2)` for `1/2 < t <= 1`.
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

/// Exact `G_4` tangent bound: `G_4(l) <= ((1 + t) / (8 t)) * (l + 1 + 2t)` for `t in (0, 1]`.
/// Returns `(one_plus_2t_hi, d_lo)` where `d_lo <= 64 * t / (1 + t)` scaled by S.
#[inline]
pub fn c4_t_params(t_num: i128, t_den: i128) -> (i128, i128) {
    assert!(t_num > 0 && t_num <= t_den);
    let one_plus_2t_hi = rat_hi(t_den + 2 * t_num, t_den);
    let d_lo = mul_div_floor_i128(64 * t_num, S, t_den + t_num);
    assert!(d_lo > 0);
    (one_plus_2t_hi, d_lo)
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

// ---------------------------------------------------------------- penultimate azimuth arc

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
        assert!(u0 >= 0 || u1 <= 0, "AzArc requires same-sign u interval");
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

    #[inline]
    pub fn split(&self) -> (AzArc, AzArc) {
        let m = self.u0 + (self.u1 - self.u0) / 2;
        (AzArc::from_u(self.sign_c, self.u0, m), AzArc::from_u(self.sign_c, m, self.u1))
    }
}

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
    // Mesh norm is rounded up by less than one unit. Check both
    // ends of the norm interval when the slab boundary changes sign.
    let e_lo = (e_hi - 1).max(0);
    let in_slab = muld(a, if a < 0 { e_hi } else { e_lo }) <= pz
        && pz <= mulu(b, if b < 0 { e_lo } else { e_hi });
    let raw = if in_slab { e_hi } else { va.max(vb).min(e_hi) };
    raw.max(0)
}

#[inline]
pub fn quad_div_ceil_rat(n: i128, den: u128, p_k: u128) -> i128 {
    assert!(p_k > 0 && den > 0);
    let nu = n.max(0) as u128;
    if nu <= (1u128 << 59) && den <= (1u128 << 64) && p_k <= (1u128 << 32) {
        let num = (nu * nu) << 8;
        let d_tot = den * p_k;
        return ((num + d_tot - 1) / d_tot) as i128;
    }
    let num = U256::mul_u128_u128(nu, nu).mul_u64(P_DEN as u64);
    let d_tot = U256::mul_u128_u128(den, p_k);
    num.div_ceil(d_tot).to_u128_checked() as i128
}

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
    for &p in &[0.0625f64, 0.125, 0.25, 0.5, 1.0, 1.5, 2.5, 4.0, 8.0, 16.0] {
        let v = eval(p);
        if v < best_v { best_v = v; best_p = p; }
    }
    for &fac in &[0.75f64, 1.33f64, 0.88f64, 1.14f64] {
        let p = (best_p * fac).clamp(0.03125, 64.0);
        let v = eval(p);
        if v < best_v { best_v = v; best_p = p; }
    }
    ((best_p * 256.0).round() as i64).clamp(8, 16384) as u128
}

/// Unified exact upper bound on arm support `k Q q_j . P` for penultimate order `m in {1, 2, 3, 4}`.
/// `m = 1`: `S_3` (`j = 3`)
/// `m = 2`: `S_2` (`j = 4`)
/// `m = 3`: `L_3` (`j = 5`)
/// `m = 4`: `L_2` (`j = 6`)
#[allow(clippy::too_many_arguments)]
pub fn compute_arm_support_m_at_b(
    mesh: &Mesh,
    m: u32,
    sigma: i128,
    b: i128,
    s0: i128,
    s1: i128,
    arc: &AzArc,
    slab_last: (i128, i128),
    fast_only: bool,
    out: &mut [i128],
) {
    assert!(m >= 1 && m <= 4);
    let (a_lo, a_hi) = a_enc(b, b);
    let c_lo = sqd((S - mulu(s1, s1)).max(0));
    let c_hi = squ((S - muld(s0, s0)).max(0));
    let d_env = m + 2; // 3, 4, 5, 6
    let s_f = S as f64;
    let p_step = S >> 8;

    let t3_full: [(i128, i128, i128, i128); 8] = [
        c3_t_params(60, 100),
        c3_t_params(70, 100),
        c3_t_params(78, 100),
        c3_t_params(85, 100),
        c3_t_params(90, 100),
        c3_t_params(94, 100),
        c3_t_params(97, 100),
        c3_t_params(1, 1),
    ];
    let t3_fast: [(i128, i128, i128, i128); 1] = [c3_t_params(88, 100)];
    let t3_grid: &[(i128, i128, i128, i128)] = if fast_only { &t3_fast } else { &t3_full };

    let t4_full: [(i128, i128); 7] = [
        c4_t_params(20, 100),
        c4_t_params(30, 100),
        c4_t_params(42, 100),
        c4_t_params(55, 100),
        c4_t_params(70, 100),
        c4_t_params(85, 100),
        c4_t_params(1, 1),
    ];
    let t4_fast: [(i128, i128); 1] = [c4_t_params(60, 100)];
    let t4_grid: &[(i128, i128)] = if fast_only { &t4_fast } else { &t4_full };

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
        let h_mid = if m == 1 {
            dot_hi.max(0)
        } else {
            mulu(mulu(a_hi, e_hi), c_up(m, cos_hi))
        };
        let j_hi = slab_j_up(px, py, pz, e_hi, slab_last.0, slab_last.1);
        let a0_f = (arc_cm * (v_hi as f64) + arc_sm * (w_hi as f64)) / s_f;

        let mut best_pen = h_all;
        let mut best_last = h_all;

        match m {
            1 => {
                // L_1(j) <= (j + sqrt((x + a B)^2 + [C(V + a) + S W]_+^2))^2 / (8 a)
                let pk_p = hint_pk_for_quad(0, 0, px, b, a0_f, arc_cm, s_f);
                let pk_l = hint_pk_for_quad(j_hi, 0, px, b, a0_f, arc_cm, s_f);
                for (ki, &p_k) in [pk_p, pk_l].iter().enumerate() {
                    if ki == 1 && p_k == pk_p { continue; }
                    let p = (p_k as i128) * p_step;
                    let xpb_hi = (px + mulu(p, b)).abs().max((px + muld(p, b)).abs());
                    let y0_pos = arc.dot_pos_up(v_lo + p, v_hi + p, w_lo, w_hi);
                    let rad = norm2_hi(xpb_hi, y0_pos);
                    // Penultimate pole has support 2 L_1(0), last pole has L_1(J).
                    let vp = 2 * quad_div_ceil_rat(rad, 8 * (S as u128), p_k);
                    let vl = quad_div_ceil_rat((j_hi + rad).max(0), 8 * (S as u128), p_k);
                    if vp < best_pen { best_pen = vp; }
                    if vl < best_last { best_last = vl; }
                }
            }
            2 => {
                let pk_p = hint_pk_for_quad(0, a_hi, px, b, a0_f, arc_cm, s_f);
                let pk_l = hint_pk_for_quad(j_hi, a_hi, px, b, a0_f, arc_cm, s_f);
                for (ki, &p_k) in [pk_p, pk_l].iter().enumerate() {
                    if ki == 1 && p_k == pk_p { continue; }
                    let p = (p_k as i128) * p_step;
                    let xpb_hi = (px + mulu(p, b)).abs().max((px + muld(p, b)).abs());
                    let y0_pos = arc.dot_pos_up(v_lo + p, v_hi + p, w_lo, w_hi);
                    let rad = norm2_hi(xpb_hi, y0_pos);
                    let pa = mulu(p, a_hi);
                    let vp = 2 * quad_div_ceil_rat((pa + rad).max(0), 16 * (S as u128), p_k);
                    let vl = quad_div_ceil_rat((j_hi + pa + rad).max(0), 16 * (S as u128), p_k);
                    if vp < best_pen { best_pen = vp; }
                    if vl < best_last { best_last = vl; }
                }
            }
            3 => {
                let xf = (px as f64) / s_f;
                let bf = (b as f64) / s_f;
                let jf = (j_hi as f64) / s_f;
                let r0_f = (xf * xf + a0_f.max(0.0) * a0_f.max(0.0)).sqrt();
                let mut bp_ti = 0usize; let mut bp_sc = f64::INFINITY;
                let mut bl_ti = 0usize; let mut bl_sc = f64::INFINITY;
                for (ti, &(_, t_hi, d_lo, _)) in t3_grid.iter().enumerate() {
                    let g_hi = 2 * mulu(t_hi, a_hi);
                    let df = ((d_lo as f64) / s_f).max(1e-6);
                    let gf = (g_hi as f64) / s_f;
                    let g_eff = (gf + (bf * bf + arc_cm.max(0.0) * arc_cm.max(0.0)).sqrt()).max(0.25);
                    let pp = (r0_f / g_eff).clamp(0.0625, 32.0);
                    let np = (pp * gf + ((xf + pp * bf).powi(2) + (a0_f + pp * arc_cm).max(0.0).powi(2)).sqrt()).max(0.0);
                    let sp = (np * np) / (pp * df);
                    if sp < bp_sc { bp_sc = sp; bp_ti = ti; }
                    let pl = ((jf + r0_f) / g_eff).clamp(0.0625, 32.0);
                    let nl = (jf + pl * gf + ((xf + pl * bf).powi(2) + (a0_f + pl * arc_cm).max(0.0).powi(2)).sqrt()).max(0.0);
                    let sl = (nl * nl) / (pl * df);
                    if sl < bl_sc { bl_sc = sl; bl_ti = ti; }
                }
                let eval_t3 = |ti: usize, p_k: u128| -> (i128, i128) {
                    let (_, t_hi, d_lo, _) = t3_grid[ti];
                    let g_hi = 2 * mulu(t_hi, a_hi);
                    let den_u = (8 * d_lo) as u128;
                    let p = (p_k as i128) * p_step;
                    let xpb_hi = (px + mulu(p, b)).abs().max((px + muld(p, b)).abs());
                    let y0_pos = arc.dot_pos_up(v_lo + p, v_hi + p, w_lo, w_hi);
                    let rad = norm2_hi(xpb_hi, y0_pos);
                    let pg_hi = mulu(p, g_hi);
                    (
                        2 * quad_div_ceil_rat((pg_hi + rad).max(0), den_u, p_k),
                        quad_div_ceil_rat((j_hi + pg_hi + rad).max(0), den_u, p_k),
                    )
                };
                let g1 = 2 * mulu(t3_grid[bp_ti].1, a_hi);
                let pk_p = hint_pk_for_quad(0, g1, px, b, a0_f, arc_cm, s_f);
                let (vp, vl) = eval_t3(bp_ti, pk_p);
                if vp < best_pen { best_pen = vp; }
                if vl < best_last { best_last = vl; }
                let g2 = 2 * mulu(t3_grid[bl_ti].1, a_hi);
                let pk_l = hint_pk_for_quad(j_hi, g2, px, b, a0_f, arc_cm, s_f);
                if bl_ti != bp_ti || pk_l != pk_p {
                    let (vp2, vl2) = eval_t3(bl_ti, pk_l);
                    if vp2 < best_pen { best_pen = vp2; }
                    if vl2 < best_last { best_last = vl2; }
                }
            }
            4 => {
                // L_4(j) <= ((1+t)/(64 a t)) (j + a(1+2t) A + sqrt((x + a B)^2 + [C(V+a) + S W]_+^2))^2
                let xf = (px as f64) / s_f;
                let bf = (b as f64) / s_f;
                let jf = (j_hi as f64) / s_f;
                let r0_f = (xf * xf + a0_f.max(0.0) * a0_f.max(0.0)).sqrt();
                let mut bp_ti = 0usize; let mut bp_sc = f64::INFINITY;
                let mut bl_ti = 0usize; let mut bl_sc = f64::INFINITY;
                for (ti, &(o2t_hi, d_lo)) in t4_grid.iter().enumerate() {
                    let g_hi = mulu(o2t_hi, a_hi);
                    let df = ((d_lo as f64) / s_f).max(1e-6);
                    let gf = (g_hi as f64) / s_f;
                    let g_eff = (gf + (bf * bf + arc_cm.max(0.0) * arc_cm.max(0.0)).sqrt()).max(0.25);
                    let pp = (r0_f / g_eff).clamp(0.0625, 32.0);
                    let np = (pp * gf + ((xf + pp * bf).powi(2) + (a0_f + pp * arc_cm).max(0.0).powi(2)).sqrt()).max(0.0);
                    let sp = (np * np) / (pp * df);
                    if sp < bp_sc { bp_sc = sp; bp_ti = ti; }
                    let pl = ((jf + r0_f) / g_eff).clamp(0.0625, 32.0);
                    let nl = (jf + pl * gf + ((xf + pl * bf).powi(2) + (a0_f + pl * arc_cm).max(0.0).powi(2)).sqrt()).max(0.0);
                    let sl = (nl * nl) / (pl * df);
                    if sl < bl_sc { bl_sc = sl; bl_ti = ti; }
                }
                let eval_t4 = |ti: usize, p_k: u128| -> (i128, i128) {
                    let (o2t_hi, d_lo) = t4_grid[ti];
                    let g_hi = mulu(o2t_hi, a_hi);
                    let den_u = d_lo as u128;
                    let p = (p_k as i128) * p_step;
                    let xpb_hi = (px + mulu(p, b)).abs().max((px + muld(p, b)).abs());
                    let y0_pos = arc.dot_pos_up(v_lo + p, v_hi + p, w_lo, w_hi);
                    let rad = norm2_hi(xpb_hi, y0_pos);
                    let pg_hi = mulu(p, g_hi);
                    (
                        2 * quad_div_ceil_rat((pg_hi + rad).max(0), den_u, p_k),
                        quad_div_ceil_rat((j_hi + pg_hi + rad).max(0), den_u, p_k),
                    )
                };
                let g1 = mulu(t4_grid[bp_ti].0, a_hi);
                let pk_p = hint_pk_for_quad(0, g1, px, b, a0_f, arc_cm, s_f);
                let (vp, vl) = eval_t4(bp_ti, pk_p);
                if vp < best_pen { best_pen = vp; }
                if vl < best_last { best_last = vl; }
                let g2 = mulu(t4_grid[bl_ti].0, a_hi);
                let pk_l = hint_pk_for_quad(j_hi, g2, px, b, a0_f, arc_cm, s_f);
                if bl_ti != bp_ti || pk_l != pk_p {
                    let (vp2, vl2) = eval_t4(bl_ti, pk_l);
                    if vp2 < best_pen { best_pen = vp2; }
                    if vl2 < best_last { best_last = vl2; }
                }
            }
            _ => unreachable!(),
        }
        out[idx] = h_mid.max(best_pen).max(best_last);
    }
}

/// Evaluate exact upper bound over `[b0, b1]` by convexity in `B` (max of endpoints `b0, b1`).
#[allow(clippy::too_many_arguments)]
pub fn compute_arm_support_m(
    mesh: &Mesh,
    m: u32,
    sigma: i128,
    b0: i128,
    b1: i128,
    s0: i128,
    s1: i128,
    arc: &AzArc,
    slab_last: (i128, i128),
    fast_only: bool,
    out: &mut [i128],
) {
    let n = mesh.pts.len();
    assert!(n <= MAX_VERTS);
    compute_arm_support_m_at_b(mesh, m, sigma, b0, s0, s1, arc, slab_last, fast_only, &mut out[..n]);
    if b0 != b1 {
        let mut t1 = [0i128; MAX_VERTS];
        compute_arm_support_m_at_b(mesh, m, sigma, b1, s0, s1, arc, slab_last, fast_only, &mut t1[..n]);
        for i in 0..n {
            if t1[i] > out[i] {
                out[i] = t1[i];
            }
        }
    }
}

/// Exact strict scaled ratio `floor(scale * N_lo / M_hi)`.
#[inline]
pub fn scaled_ratio_floor_n(n_lo: i128, m_hi: i128, scale: i128) -> i128 {
    assert!(m_hi > 0);
    if n_lo <= 0 {
        return 0;
    }
    mul_div_floor_i128(n_lo, scale, m_hi)
}

/// Direct exact evaluation of `L_4` and `L_1` upper bounds for selftests.
pub fn eval_l4_quad_up(j: i128, px: i128, v: i128, w: i128, b: i128, c: i128, s: i128, a_k: u128, t_num: i128, t_den: i128) -> i128 {
    let (_, a_hi) = a_enc(b, b);
    let (o2t_hi, d_lo) = c4_t_params(t_num, t_den);
    let p = (a_k as i128) * (S >> 8);

    let rx_hi = (px + mulu(p, b)).abs().max((px + muld(p, b)).abs());

    let ry_pos = (mulu(c, v + p) + mulu(s, w)).max(0);
    let rad = norm2_hi(rx_hi, ry_pos);
    let num = (j + mulu(p, mulu(o2t_hi, a_hi)) + rad).max(0);
    quad_div_ceil_rat(num, d_lo as u128, a_k)
}

pub fn eval_l1_quad_up(j: i128, px: i128, v: i128, w: i128, b: i128, c: i128, s: i128, a_k: u128) -> i128 {
    let p = (a_k as i128) * (S >> 8);
    let rx_hi = (px + mulu(p, b)).abs().max((px + muld(p, b)).abs());
    let ry_pos = (mulu(c, v + p) + mulu(s, w)).max(0);
    let rad = norm2_hi(rx_hi, ry_pos);
    let num = (j + rad).max(0);
    quad_div_ceil_rat(num, 8 * (S as u128), a_k)
}

/// At B=0, C=1, P=e, psi=pi/4 the penultimate projection is
/// sin(psi) cos(psi)=1/2. The pivot and J are zero for this slab.
/// Omitting the factor two therefore gives a detectable underestimate.
pub fn selftest_penultimate() {
    let mesh = Mesh::octahedron(1);
    let idx = mesh.pts.iter().position(|&v| v == (1, 0, 0)).unwrap();
    let arc = AzArc::from_u(1, 0, 0);
    let mut out = vec![0; mesh.pts.len()];
    compute_arm_support_m_at_b(&mesh, 1, 1, 0, 0, 0, &arc, (S, S), true, &mut out);
    assert!(2 * out[idx] >= S);
    let missing_factor = eval_l1_quad_up(0, S, 0, 0, 0, S, 0, 256);
    assert!(2 * missing_factor < S);
    assert_eq!(slab_j_up(3 * S, 0, -4 * S, 5 * S, -S, 0), 5 * S);
    assert_eq!(slab_j_up(3 * S, 0, 4 * S, 5 * S, 0, S), 5 * S);
}
