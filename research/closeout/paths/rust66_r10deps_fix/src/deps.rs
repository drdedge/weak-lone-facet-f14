//! Clean-room exact i128/U256 implementations for the 7 R10 dependencies:
//!   1. `e17prefix`:  k_i < 57/40 (i<=3), k_4 < 143/100 (exact angular 2-D cover, `e17prefix.md` + `e17proof.md`)
//!   2. `c17angles`:  u > 0.1 or rho > 0.833334 (modes 2,3,4,5 + `c17angles` first-pole cut)
//!   3. `c17both`:    u_2 > 0 on both arms (modes 6,7,8,9: L,M / M,L / H,L / L,H)
//!   4. `c17high`:    u_2 < 0.999 on both arms (modes 10,11,12,13: J,M / M,J / J,H / H,J)
//!   5. `c18proof`:   gamma < 0.70 (modes 9,10,11,12: 2,2 / 3,2 / 2,3 / 3,3 + turn check)
//!   6. `a17joint`:   0.1 < u < 0.96 and rho > 0.833334 (E,E / E,L / L,E / E,H / H,E)
//!   7. `l22quarter`: gamma < 0.25 (2,2 / 3,2 / 3,3 + volume + rotated meridian + inclined plane)
//!
//! Also implements the exact `c22low.md` two-sided first-pole correction (formulas (1)-(2)).
//! Zero floating point is used in any deciding comparison.

use crate::tpk::{
    box_rat_hi, box_rat_lo, b_hi, b_lo, cut_lower, divd, divu, early_up, gam_dot_up,
    make_pivot, make_pivot_actual, muld, mulu, rat_hi, rat_lo, sqd, squ, volume_test, Arc, Box5,
    CoverStats, Cube, Fan, Pivot, S, S2,
};
use crate::u256::{div_ceil_i128, isqrt_u128, mul_div_ceil_i128, mul_div_floor_i128, BSCALE, U256};
use std::sync::atomic::{AtomicBool, AtomicUsize, Ordering};
use std::sync::Mutex;
use std::time::Instant;

// ---------------------------------------------------------------- exact first-pole cuts

/// Exact `c17angles.md:20-87` first-pole cut for a depth-2 pivot in its own meridian (`g = 1`).
/// Valid when `own.j == 5`, `u_hi <= u_limit`, `r_lo > u_hi`, and `w_lo > 0`.
pub fn c17_first_pole_cut_lo(own: &Pivot, tn: i128, td: i128, u_limit: i128) -> i128 {
    let arc = &own.arc;
    if own.j != 5 || arc.c1 > u_limit || arc.slo <= 0 || own.rlo <= arc.c1 {
        return 0;
    }
    let u_lo = arc.c0;
    let u_hi = arc.c1;
    let w_hi = arc.shi;
    let r_lo = own.rlo;
    let r_hi = own.rhi;

    let z_lo = 2 * r_lo - u_hi;
    let z_hi = 2 * r_hi - u_lo;
    if z_lo <= 0 || z_lo >= S {
        return 0;
    }
    let sq_lo = squ((S - muld(z_lo, z_lo)).max(0));
    let uz_lo = if u_lo >= 0 { muld(u_lo, z_lo) } else { muld(u_lo, z_hi.min(S)) };
    let p_lo = divd(S + uz_lo - mulu(w_hi, sq_lo), 2 * S).max(0);
    if p_lo <= 0 || p_lo >= S {
        return 0;
    }
    let den_h1 = r_lo - mulu(p_lo, u_hi);
    if den_h1 <= 0 {
        return 0;
    }
    let h1_hi = divu(mulu(w_hi, S - p_lo), den_h1);
    let h2_lo = divd(divd(S, r_hi) - u_hi, w_hi);
    if h2_lo <= h1_hi || h1_hi < 0 {
        return 0;
    }
    let x0_hi = if u_hi <= 0 { 0 } else { divu(u_hi, r_lo) };
    if x0_hi >= S {
        return 0;
    }
    // Check base condition: A = t / (r_hi * w_hi) (scaled by S)
    let a = mul_div_floor_i128(tn, S2, td * mulu(r_hi, w_hi));
    let b = S + mul_div_floor_i128(tn, h2_lo, td);
    let c = S + mul_div_floor_i128(tn, h1_hi, td);
    if a < 0 || b < 0 || c < 0 {
        return 0;
    }
    let sum_sq = muld(a, a)
        + muld(b, b)
        + muld(c, c)
        + muld(a, b)
        + muld(b, c)
        + muld(c, a);
    muld(muld(S - x0_hi, h2_lo - h1_hi), sum_sq)
}

/// Exact `c22low.md` two-sided first-pole correction (formulas (1)-(2)).
/// `g_lo` is the lower bound of `g = v . D > 0` (`g_lo = S` for own meridian; `g_lo = -g1` for opposite).
/// `tau_num / tau_den` is `+nu` on own side and `-nu` on opposite side.
pub fn c22low_first_pole_cut_lo(
    piv: &Pivot,
    g_lo: i128,
    tn: i128,
    td: i128,
    opposite: bool,
) -> i128 {
    let arc = &piv.arc;
    if piv.j != 5 || g_lo <= 0 || arc.c0 < 0 || piv.rlo <= arc.c1 || arc.slo <= 0 {
        return 0;
    }
    let u_lo = arc.c0;
    let u_hi = arc.c1;
    let w_lo = arc.slo;
    let w_hi = arc.shi;
    let r_lo = piv.rlo;
    let r_hi = piv.rhi;

    // delta = sqrt(1 - (2r - u)^2); upper bound uses smallest (2r - u) >= 0
    let t_lo = (2 * r_lo - u_hi).max(0);
    let delta_hi = squ((S - muld(t_lo, t_lo)).max(0));
    let gw_lo = muld(g_lo, w_lo);
    let den_y = gw_lo - delta_hi;
    if den_y <= 0 {
        return 0;
    }
    // (1): Y_* <= 2(r - u) / (gw - delta)
    let y_hi = divu(2 * (r_hi - u_lo), den_y);
    let h2_lo = divd(divd(S, r_hi) - u_hi, mulu(g_lo, w_hi).max(1));
    if y_hi >= h2_lo {
        return 0;
    }
    // (2): x_* = (u + eta) / (r * (1 + u * eta))
    let eta_hi = if g_lo >= S {
        0
    } else {
        let w2_d2_lo = 4 * muld(r_lo, r_lo - u_hi);
        if w2_d2_lo <= 0 {
            return 0;
        }
        let num = mulu(delta_hi, squ((S - muld(g_lo, g_lo)).max(0)));
        let den = muld(g_lo, sqd(w2_d2_lo));
        if den <= 0 {
            return 0;
        }
        divu(num, den)
    };
    if eta_hi >= S {
        return 0;
    }
    let mut x0_hi = divu(u_hi + eta_hi, muld(r_lo, S + muld(u_lo, eta_hi)).max(1));
    if opposite {
        // Require x_0 >= nu / (r * (gw + nu * u)) so A, B, C >= 0
        let den_x = muld(r_lo, gw_lo + mul_div_floor_i128(tn, u_lo, td));
        if den_x <= 0 {
            return 0;
        }
        let x_opp = mul_div_ceil_i128(tn, S2, td * den_x);
        if x_opp > x0_hi {
            x0_hi = x_opp;
        }
    }
    if x0_hi >= S {
        return 0;
    }
    let (a, b, c) = if !opposite {
        let a_v = x0_hi + mul_div_floor_i128(tn, divd((divd(S, r_hi) - mulu(u_hi, x0_hi)).max(0), w_hi), td);
        let b_v = S + mul_div_floor_i128(tn, h2_lo, td);
        let c_v = S + mul_div_floor_i128(tn, y_hi, td);
        (a_v, b_v, c_v)
    } else {
        let h2_x0_hi = divu((divu(S, r_lo) - muld(u_lo, x0_hi)).max(0), gw_lo);
        let h2_hi = divu((divu(S, r_lo) - u_lo).max(0), gw_lo);
        let a_v = x0_hi - mul_div_ceil_i128(tn, h2_x0_hi, td);
        let b_v = S - mul_div_ceil_i128(tn, h2_hi, td);
        let c_v = S - mul_div_ceil_i128(tn, y_hi, td);
        (a_v, b_v, c_v)
    };
    if a < 0 || b < 0 || c < 0 {
        return 0;
    }
    let sum_sq = muld(a, a)
        + muld(b, b)
        + muld(c, c)
        + muld(a, b)
        + muld(b, c)
        + muld(c, a);
    muld(muld(S - x0_hi, h2_lo - y_hi), sum_sq)
}

/// Extended meridian test with optional `c17angles` first-pole cut and `c22low` two-sided cut.
#[allow(clippy::too_many_arguments)]
pub fn plane_test_ext(
    own: &Pivot,
    oth: &Pivot,
    g0: i128,
    g1: i128,
    kap: i128,
    fan: &Fan,
    tilts: &[(i128, i128)],
    lam_cap: i128,
    opp_cut: bool,
    c17_u_limit: Option<i128>,
    c22_two_sided: bool,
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
        let t_num = U256::from_u128(tn as u128).shl(3 * 40);
        let t_den = U256::mul_u128_u128(own.rlo as u128, den as u128);
        let big_t = t_num.div_ceil(t_den).to_u128_checked() as i128;
        let one_th = S + mul_div_ceil_i128(tn, h, td);
        let h_t = h + div_ceil_i128(td * S, tn);
        let mut big_m = mulu(mulu(S + big_t, h_t), mulu(one_th, one_th));
        if opp_cut {
            big_m -= cut_lower(oth, g1, tn, td);
        }
        if let Some(ulim) = c17_u_limit {
            big_m -= c17_first_pole_cut_lo(own, tn, td, ulim);
        } else if c22_two_sided {
            big_m -= c22low_first_pole_cut_lo(own, S, tn, td, false);
            if g1 < 0 {
                big_m -= c22low_first_pole_cut_lo(oth, -g1, tn, td, true);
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

/// Rotated meridian test (`l22quarter.md:100-107`): plane rotated by transverse cosine `c_rot`.
#[allow(clippy::too_many_arguments)]
pub fn plane_test_rotated(
    own: &Pivot,
    oth: &Pivot,
    g0: i128,
    g1: i128,
    kap: i128,
    c_rot: i128,
    fan: &Fan,
    tilts: &[(i128, i128)],
    lam_cap: i128,
) -> Option<i128> {
    let arc = &own.arc;
    let m_lo = muld(arc.slo, c_rot);
    let m_hi = mulu(arc.shi, c_rot);
    if m_lo <= 0 || own.rlo <= 0 {
        return None;
    }
    let s_rot_lo = sqd((S - mulu(c_rot, c_rot)).max(0));
    let s_rot_hi = squ((S - muld(c_rot, c_rot)).max(0));
    let garc = Arc::new(g0, g1);
    let proj_lo = muld(g0, c_rot) + muld(garc.slo, s_rot_lo);
    let proj_hi = mulu(g1, c_rot) + mulu(garc.shi, s_rot_hi);
    let mut lams_buf = [0i128; 256];
    let nr = fan.rays.len();
    let lams = &mut lams_buf[..nr];
    let cap_lam = lam_cap * S;
    for (i, &(px, py, e, _, _)) in fan.rays.iter().enumerate() {
        // mulu rounds toward +infinity for both py >= 0 and py < 0, giving own_py >= py * c_rot.
        let own_py = mulu(py, c_rot);
        let oth_py = if py >= 0 { mulu(py, proj_hi) } else { mulu(py, proj_lo) };
        let h = early_up(kap, px, e)
            .max(own.sup(arc.up(px, own_py), e))
            .max(oth.sup(oth.arc.up(px, oth_py), e))
            .max(1);
        lams[i] = (S2 / h).min(cap_lam);
    }
    let h_up = divu((divu(S, own.rlo) - arc.c0).max(0), m_lo);
    for &(tn, td) in tilts {
        // When arc.c1 < 0, 1 - t*d/m decreases in m, so lower bound uses m_hi.
        let m_ref = if arc.c1 >= 0 { m_lo } else { m_hi };
        let den = m_ref * td - tn * arc.c1;
        if den <= 0 {
            continue;
        }
        // M <= (1 + t*(1/r - d)/m)^4 / (t * (1 - t*d/m))
        let one_th = S + mul_div_ceil_i128(tn, h_up, td);
        if one_th > 1000 * S {
            continue;
        }
        let sq = mulu(one_th, one_th);
        let num = mulu(sq, sq);
        // t * (1 - t*c1/m_ref) = (tn * den) / (td^2 * m_ref), scaled by S -> (tn * S * den) / (td^2 * m_ref)
        let t_den_lo = U256::mul_u128_u128((tn as u128) * (S as u128), den as u128)
            .div_floor(U256::mul_u128_u128((td as u128) * (td as u128), m_ref as u128))
            .to_u128_checked() as i128;
        if t_den_lo <= 0 {
            continue;
        }
        let mut big_m = divu(num, t_den_lo);
        if proj_hi < 0 {
            let b_lo_cut = muld(muld(oth.rlo, oth.arc.slo), -proj_hi);
            if b_lo_cut > 0 {
                let c0 = oth.arc.c0;
                let p_lo = muld(if c0 >= 0 { oth.rlo } else { oth.rhi }, c0).min(S);
                let xn = tn * p_lo + td * b_lo_cut;
                let c = xn - tn * S;
                if c > 0 {
                    let cu = U256::from_u128(c as u128);
                    let c4 = cu.mul(cu).mul(cu.mul(cu));
                    let d1 = U256::from_u128((td * td * tn) as u128);
                    let bu = U256::from_u128(b_lo_cut as u128);
                    let b3 = bu.mul(bu).mul(bu);
                    let xnu = U256::from_u128(xn as u128);
                    if c4.bit_len() + 40 <= 255 && xnu.bit_len() + b3.bit_len() + d1.bit_len() <= 255 {
                        big_m -= c4.shl(40).div_floor(d1.mul(xnu).mul(b3)).to_u128_checked() as i128;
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

/// Inclined plane test using both pivots (`l22quarter.md:108-129`).
#[allow(clippy::too_many_arguments)]
pub fn inclined_plane_test(
    a: &Pivot,
    b: &Pivot,
    g0: i128,
    g1: i128,
    kap: i128,
    alphas: &[i128],
    fan: &Fan,
    lam_cap: i128,
) -> Option<i128> {
    let w_lo = a.arc.slo;
    let z_lo = b.arc.slo;
    if w_lo <= 0 || z_lo <= 0 || a.rlo <= 0 || b.rlo <= 0 || g1 >= S {
        return None;
    }
    let sp_lo = sqd(((S + g0) / 2).max(0));
    let cp_lo = sqd(((S - g1) / 2).max(0));
    if cp_lo <= 0 {
        return None;
    }
    let rw_lo = muld(a.rlo, w_lo);
    let bz_lo = muld(b.rlo, z_lo);
    if rw_lo <= 0 || bz_lo <= 0 {
        return None;
    }
    let j_hi = divu(S, rw_lo) + divu(S, bz_lo);
    let h1 = divu((divu(S, a.rlo) - a.arc.c0).max(0), w_lo);
    let h2 = divu((divu(S, b.rlo) - b.arc.c0).max(0), z_lo);
    let cap_lam = lam_cap * S;
    let mut lams_buf = [0i128; 256];
    let nr = fan.rays.len();
    let lams = &mut lams_buf[..nr];

    for &al in alphas {
        let k_hi = (h1 + h2 - 2 * muld(al, sp_lo)).max(0);
        let big_m = divu(j_hi + 3 * k_hi, cp_lo);
        let al2 = mulu(al, al);
        let norm_fac = squ(S + al2);
        let cp_hi = squ(div_ceil_i128(S - g0, 2).max(0));
        let sp_hi = squ(div_ceil_i128(S + g1, 2).max(0));
        for (i, &(px, py, _e_old, _x, _y)) in fan.rays.iter().enumerate() {
            // Point is px*(e + alpha*E) + py*D, norm <= sqrt((1+alpha^2)*px^2 + py^2)
            let x_sc = mulu(px.abs(), norm_fac);
            let e_hi = {
                let n2 = U256::mul_u128_u128(x_sc as u128, x_sc as u128)
                    .add(U256::mul_u128_u128(py.unsigned_abs(), py.unsigned_abs()));
                let r = isqrt_u128(n2.to_u128_checked());
                if r * r == n2.to_u128_checked() { r as i128 } else { (r + 1) as i128 }
            };
            let al_s_lo = muld(al, sp_lo);
            let al_s_hi = mulu(al, sp_hi);
            let ua_y = (if px >= 0 { mulu(px, al_s_hi) } else { mulu(px, al_s_lo) })
                + (if py >= 0 { mulu(py, cp_hi) } else { mulu(py, cp_lo) });
            let ub_y = (if px >= 0 { mulu(px, al_s_hi) } else { mulu(px, al_s_lo) })
                + (if -py >= 0 { mulu(-py, cp_hi) } else { mulu(-py, cp_lo) });
            let h = early_up(kap, px, e_hi)
                .max(a.sup(a.arc.up(px, ua_y), e_hi))
                .max(b.sup(b.arc.up(px, ub_y), e_hi))
                .max(1);
            lams[i] = (S2 / h).min(cap_lam);
        }
        let mut big_n: i128 = 0;
        let mut prev: Option<(i128, i128)> = None;
        for (i, (&(_, _, _, x, _y), &lam)) in fan.rays.iter().zip(lams.iter()).enumerate() {
            // F = X = -x; so -F(lam P) = lam * x >= 0
            if x < 0 {
                prev = None;
                continue;
            }
            let m = lam * x;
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

// ---------------------------------------------------------------- turn bound helper (`c18proof`/`l22quarter`)

/// Exact necessary upper bound on third-pivot radius `r` given second axial cosine in `[w_lo, 1]`
/// and transverse cosine upper bound `c_lim >= 0` (`c18proof.md:69-106`, `l22quarter.md:45-62`).
pub fn third_turn_radius_hi(w_lo: i128, u_hi: i128, w_u_hi: i128, c_lim: i128) -> i128 {
    let y_hi = mulu(c_lim.max(0), w_u_hi);
    let mut best = S;
    let steps = 32i128;
    let mut max_over_a = 0i128;
    for j in 0..steps {
        let a0 = w_lo + ((S - w_lo) * j) / steps;
        let a1 = w_lo + ((S - w_lo) * (j + 1)) / steps;
        let sa_hi = squ((S - muld(a0, a0)).max(0));
        let au_hi = mulu(a0, u_hi).max(mulu(a1, u_hi));
        let br = au_hi + mulu(sa_hi, y_hi);
        if br > 0 {
            let val = mulu(div_ceil_i128(S + a1, 2), br);
            if val > max_over_a {
                max_over_a = val;
            }
        }
    }
    if max_over_a < best {
        best = max_over_a;
    }
    best
}

/// Lower-bound half-angle bound on `cos((arccos h - arccos b)_+ / k)` (`c18proof.md:95-100`).
pub fn sep_cos_hi(h_hi: i128, b_lo: i128, k: u32) -> i128 {
    if h_hi >= b_lo {
        return S;
    }
    let hh = h_hi.max(-S).min(S);
    let bb = b_lo.max(-S).min(S);
    let m_hi = (mulu(squ(div_ceil_i128(S + hh, 2).max(0)), squ(div_ceil_i128(S + bb, 2).max(0)))
        + mulu(squ(div_ceil_i128(S - hh, 2).max(0)), squ(div_ceil_i128(S - bb, 2).max(0))))
        .min(S);
    if k == 2 {
        m_hi
    } else {
        (2 * mulu(m_hi, m_hi) - S).max(0).min(S)
    }
}

/// Adaptive exact interval check certifying `rlo > max_{t in [w_lo, 1]} ((1+t)/2)*(t*u + sqrt(1-t^2)*max(0,c_lim)*w_u)`.
/// Splits `[w_lo, 1]` into 16 contiguous exact intervals and adaptively bisects up to depth 8 (width ~2.4e-5).
pub fn turn_exceeds(rlo: i128, w_lo: i128, u_hi: i128, w_u_hi: i128, c_lim: i128) -> bool {
    if rlo <= 0 || w_lo >= S {
        return false;
    }
    let y_hi = mulu(c_lim.max(0), w_u_hi);
    let mut stack = [(0i128, 0i128, 0u8); 128];
    let mut sp = 0usize;
    for j in 0..16i128 {
        let a0 = w_lo + ((S - w_lo) * j) / 16;
        let a1 = w_lo + ((S - w_lo) * (j + 1)) / 16;
        stack[sp] = (a0, a1, 0);
        sp += 1;
    }
    while sp > 0 {
        sp -= 1;
        let (a0, a1, depth) = stack[sp];
        let sa_hi = squ((S - muld(a0, a0)).max(0));
        let au_hi = mulu(a0, u_hi).max(mulu(a1, u_hi));
        let br = au_hi + mulu(sa_hi, y_hi);
        if br <= 0 {
            continue;
        }
        let val = mulu(div_ceil_i128(S + a1, 2), br);
        if val < rlo {
            continue;
        }
        if depth >= 8 || a1 <= a0 + 1 {
            return false;
        }
        let mid = a0 + (a1 - a0) / 2;
        debug_assert!(sp + 2 <= stack.len());
        stack[sp] = (a0, mid, depth + 1);
        sp += 1;
        stack[sp] = (mid, a1, depth + 1);
        sp += 1;
    }
    true
}

/// Exact upper bound on `cos((arccos g - arccos b)_+)`, which may be negative when `delta > pi/2`.
pub fn cos_delta_hi(g1: i128, b_lo: i128) -> i128 {
    if g1 >= b_lo {
        return S;
    }
    let hh = g1.max(-S).min(S);
    let bb = b_lo.max(-S).min(S);
    let sg_hi = squ((S - muld(hh, hh)).max(0));
    let sb_hi = squ((S - muld(bb, bb)).max(0));
    (mulu(hh, bb) + mulu(sg_hi, sb_hi)).min(S)
}

/// Binary-search a certified lower bound `c in [0, 1]` on the arm's own transverse cosine dot product.
/// Returns `None` unless `turn_exceeds(..., 0)` holds (guaranteeing turn angle `< pi/2`).
pub fn find_turn_c_lo(rlo: i128, w_lo: i128, u_hi: i128, w_u_hi: i128) -> Option<i128> {
    if !turn_exceeds(rlo, w_lo, u_hi, w_u_hi, 0) {
        return None;
    }
    let mut lo = 0i128;
    let mut hi = S;
    for _ in 0..10 {
        let mid = lo + (hi - lo) / 2;
        if turn_exceeds(rlo, w_lo, u_hi, w_u_hi, mid) {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    Some(lo)
}

// ---------------------------------------------------------------- parallel runner helper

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
    run_5d_range(name, root, weights, min_shards, max_nodes_per_shard, min_width, n_threads, expect_pass, None, test_fn)
}

#[allow(clippy::too_many_arguments)]
pub fn run_5d_range<F>(
    name: &str,
    root: Box5,
    weights: [i128; 5],
    min_shards: usize,
    max_nodes_per_shard: u64,
    min_width: i128,
    n_threads: usize,
    expect_pass: bool,
    shard_range: Option<(usize, usize)>,
    test_fn: F,
) -> bool
where
    F: Fn(&Box5) -> Option<(usize, Option<i128>)> + Sync,
{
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
            if w0 == 0 || w <= 1 { continue; }
            let num = w * weights[i];
            if !found || !U256::mul_ge_i128(best_num, w0, num, best_den) {
                found = true; best_k = i; best_num = num; best_den = w0;
            }
        }
        if !found { shards.push(b); break; }
        let (l, h) = b[best_k];
        let m = l + (h - l) / 2;
        let mut c1 = b; c1[best_k] = (l, m);
        let mut c2 = b; c2[best_k] = (m, h);
        shards.push(c1); shards.push(c2);
    }
    let n_shards = shards.len();
    let (s_start, s_end) = match shard_range {
        Some((s, e)) => (s.min(n_shards), e.min(n_shards)),
        None => (0, n_shards),
    };
    let slice_len = s_end.saturating_sub(s_start);
    assert!(slice_len >= 1, "{}: empty shard range", name);
    let split_nodes = if shard_range.is_none() { (n_shards - 1) as u64 } else { 0u64 };
    let next_idx = AtomicUsize::new(s_start);
    let done_cnt = AtomicUsize::new(0);
    let failed = AtomicBool::new(false);
    let results: Vec<Mutex<Option<CoverStats>>> = (0..slice_len).map(|_| Mutex::new(None)).collect();

    std::thread::scope(|scope| {
        for _ in 0..n_threads.min(slice_len) {
            scope.spawn(|| loop {
                if failed.load(Ordering::Relaxed) { break; }
                let idx = next_idx.fetch_add(1, Ordering::Relaxed);
                if idx >= s_end { break; }
                let st_t = Instant::now();
                let mut calls = 0u64;
                let st = crate::tpk::cover_box(shards[idx], root_w0, weights, max_nodes_per_shard, min_width, |b| {
                    calls += 1;
                    if slice_len <= 64 && calls % 10_000 == 0 {
                        let disp: Vec<(f64, f64)> = b.iter().map(|&(l, h)| (l as f64 / BSCALE as f64, h as f64 / BSCALE as f64)).collect();
                        eprintln!("  [{} shard {}] calls={} elapsed={:.1}s box={:?}", name, idx, calls, st_t.elapsed().as_secs_f64(), disp);
                    }
                    test_fn(b)
                });
                if !st.ok { failed.store(true, Ordering::Relaxed); }
                if slice_len <= 64 && (st.nodes > 1 || !st.ok) {
                    eprintln!("  [{} shard {}] done ok={} nodes={} leaves={} ({:.2}s)", name, idx, st.ok, st.nodes, st.total_leaves(), st_t.elapsed().as_secs_f64());
                }
                *results[idx - s_start].lock().unwrap() = Some(st);
                let d = done_cnt.fetch_add(1, Ordering::Relaxed) + 1;
                if d % 128 == 0 && slice_len >= 256 {
                    eprintln!("  [{}] progress {}/{} shards ({:.1}s)", name, d, slice_len, t0.elapsed().as_secs_f64());
                }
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
                min_gap = Some(match min_gap { None => g, Some(p) => p.min(g) });
            }
            if !st.ok { ok = false; if bad.is_none() { bad = st.unresolved; } }
        } else {
            ok = false;
        }
    }
    let lsum: u64 = leaves.iter().sum();
    if ok {
        let expected_trees = if shard_range.is_none() { 1u64 } else { slice_len as u64 };
        assert_eq!(total_nodes + expected_trees, 2 * lsum, "{}: tree invariant failed", name);
    }
    let gap_s = min_gap.map(|g| format!("{:.6e}", g as f64 / S as f64)).unwrap_or_else(|| "None".into());
    let range_s = match shard_range {
        Some((s, e)) => format!("{}[{}..{}]", name, s, e),
        None => name.to_string(),
    };
    println!(
        "{} | {} | nodes {} | leaves {} ({:?}) | min_gap {} | csum {:016x} | {:.3}s",
        range_s, if ok { "PASS" } else { "FAIL" }, total_nodes, lsum, &leaves[..6], gap_s, csum, t0.elapsed().as_secs_f64()
    );
    if !ok {
        if let Some(b) = bad {
            let disp: Vec<(f64, f64)> = b.iter().map(|&(l, h)| (l as f64 / BSCALE as f64, h as f64 / BSCALE as f64)).collect();
            println!("  unresolved: {:?}", disp);
        }
    }
    ok == expect_pass
}

// ---------------------------------------------------------------- Dependency 1: e17prefix (2-D exact)

/// Exact `cos_lo, cos_hi` and `sin_lo, sin_hi` from exact integer angle in `10^-8` rad via Taylor series.
fn pi_enc() -> (i128, i128) {
    // Machin: pi/4 = 4*atan(1/5) - atan(1/239), outward at S = 2^40
    let lo = rat_lo(3141592653589i128, 1_000_000_000_000i128);
    let hi = rat_hi(3141592653590i128, 1_000_000_000_000i128);
    (lo, hi)
}

fn sin_cos_enc(theta: i128) -> (i128, i128, i128, i128) {
    // Exact outward sin/cos using alternating Taylor series up to degree 13 on |t| <= pi
    let t = theta;
    let abs_t = t.abs();
    let (mut s_lo, mut s_hi) = (0i128, 0i128);
    let (mut c_lo, mut c_hi) = (S, S);
    let mut pow_lo = S;
    let mut pow_hi = S;
    let mut fact = 1i128;
    for k in 1..=18i128 {
        let np_lo = muld(pow_lo, abs_t);
        let np_hi = mulu(pow_hi, abs_t);
        pow_lo = np_lo;
        pow_hi = np_hi;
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
    // Conservative tail remainder bound for |t| <= pi and k > 18:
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

fn c_n_angle_up(n: u32, ang_lo: i128) -> i128 {
    let (_, pi_hi) = pi_enc();
    let a = ang_lo.max(0).min(pi_hi);
    let (_, _, _, c_hi) = sin_cos_enc(a / (n as i128));
    let mut p = S;
    for _ in 0..n {
        p = mulu(p, c_hi.max(0));
    }
    p
}

fn c_n_angle_lo(n: u32, ang_hi: i128) -> i128 {
    let (_, _, c_lo, _) = sin_cos_enc(ang_hi.max(0) / (n as i128));
    let c = c_lo.max(0);
    let mut p = S;
    for _ in 0..n {
        p = muld(p, c);
    }
    p
}

fn e17prefix_moment_test(
    j_big: u32,
    step: u32,
    p_lo: i128,
    pi_lo: i128,
    th0: i128,
    th1: i128,
    r0: i128,
    r1: i128,
) -> Option<i128> {
    let (s0_lo, s0_hi, c0_lo, c0_hi) = sin_cos_enc(th0);
    let (s1_lo, _s1_hi, c1_lo, _c1_hi) = sin_cos_enc(th1);
    let s_min = s0_lo.min(s1_lo);
    if s_min <= 0 {
        return None;
    }
    let rs0 = muld(r0, s0_lo);
    let rs1 = muld(r0, s1_lo);
    if rs0 <= 0 || rs1 <= 0 {
        return None;
    }
    // cot(theta) is strictly decreasing on (0, pi); upper bound uses theta_lo = th0.
    // When c0_hi < 0, dividing by s0_hi (upper bound on sin(th0)) avoids underestimating cot(th0).
    let cot_max = if c0_hi >= 0 { divu(c0_hi, s0_lo) } else { divu(c0_hi, s0_hi) };
    let h_pt = |r_l: i128, c_l: i128, rs_l: i128| -> i128 {
        divu((S - muld(r_l, c_l)).max(0), rs_l)
    };
    let h_hi = h_pt(r0, c0_lo, rs0).max(h_pt(r0, c1_lo, rs1));
    // Sample slope k in [0.05, 1.80] step 0.05
    let mut rays_t = Vec::with_capacity(70);
    let mut t_j = rat_lo(-156, 100);
    while t_j <= rat_hi(116, 100) {
        rays_t.push(t_j);
        t_j += rat_lo(4, 100);
    }
    let mut rhos = Vec::with_capacity(rays_t.len());
    let mut sc_rays = Vec::with_capacity(rays_t.len());
    for &tj in &rays_t {
        let (st_lo, st_hi, ct_lo, ct_hi) = sin_cos_enc(tj);
        sc_rays.push((st_lo, st_hi, ct_lo, ct_hi));
        let pi_mt = (pi_lo - tj.abs()).max(0);
        let d1 = c_n_angle_up(j_big.max(step), pi_mt);
        let d2 = divu(c_n_angle_up(7, pi_mt), p_lo);
        let a_l = (th0 + tj).abs();
        let a_h = (th1 + tj).abs();
        let beta = (pi_lo - a_l.max(a_h)).max(0);
        let d3 = mulu(r1, c_n_angle_up(7 - step, beta));
        let d_sup = d1.max(d2).max(d3).max(1);
        rhos.push(divd(S, d_sup));
    }
    for kn in (5..=180i128).step_by(5) {
        let k = rat_lo(kn, 100);
        let den = S - mulu(k, cot_max);
        if den <= 0 { continue; }
        let k_den_lo = muld(k, den);
        if k_den_lo <= 0 { continue; }
        let okh = S + mulu(k, h_hi);
        let sq = mulu(okh, okh);
        let big_m = divu(mulu(sq, sq), k_den_lo);
        let mut big_n = 0i128;
        for w in 0..(rays_t.len() - 1) {
            let (_st0, st1, ct0, _ct1) = sc_rays[w];
            let (_sn0, sn1, cn0, _cn1) = sc_rays[w + 1];
            // Since k > 0, subtracting k*sin(t_j) requires upper bound st1 / sn1 unconditionally.
            let vj = muld(rhos[w], ct0 - mulu(k, st1));
            let vn = muld(rhos[w + 1], cn0 - mulu(k, sn1));
            if vj >= 0 && vn >= 0 {
                let (sd_lo, _, _, _) = sin_cos_enc(rays_t[w + 1] - rays_t[w]);
                let quad = muld(vj, vj) + muld(vj, vn) + muld(vn, vn);
                let rr = muld(rhos[w], rhos[w + 1]);
                big_n += muld(muld(rr, sd_lo.max(0)), quad);
            }
        }
        if big_n > 8 * big_m {
            return Some(mul_div_floor_i128(big_n, 1_000_000, big_m));
        }
    }
    None
}

fn run_e17prefix_case(j_big: u32, p_num: i128, p_den: i128, delta_num: i128, expect_pass: bool) -> bool {
    let t0 = Instant::now();
    let p_lo = rat_lo(p_num, p_den);
    let delta_lo = rat_lo(delta_num, 1000);
    let delta = rat_hi(delta_num, 1000);
    let alpha_lo = rat_lo(55, 100);
    let alpha_hi = rat_hi(55, 100);
    let (pi_lo, _pi_hi) = pi_enc();
    let (_, _, cos_d_lo, _) = sin_cos_enc(delta);

    // Check threshold inequalities (`e17prefix.md:27-30`)
    let cj = c_n_angle_up(j_big, pi_lo - delta);
    let c6 = c_n_angle_up(6, pi_lo - delta);
    let (_, _, _, c7_p_hi) = sin_cos_enc((pi_lo + delta_lo) / 7);
    let mut c7p = S;
    for _ in 0..7 { c7p = mulu(c7p, c7_p_hi.max(0)); }
    let c3_base = c_n_angle_up(3, (pi_lo - alpha_lo - delta).max(0));
    if expect_pass {
        assert!(3 * cj < cos_d_lo, "e17prefix threshold C_J failed");
        assert!(3 * c6.max(c7p) < muld(p_lo, cos_d_lo), "e17prefix threshold B suffix failed");
        assert!(3 * c3_base < cos_d_lo, "e17prefix base threshold C_3(pi - alpha - delta) failed");
    }

    let mut total_nodes = (j_big - 1) as u64;
    let mut rad_boxes = 0u64;
    let mut mom_boxes = 0u64;
    let mut min_ratio = i128::MAX;
    let mut ok = true;

    for step in 1..=j_big {
        // Closed (theta, r) box: [0.55, 2.13] x [0.333, 1.0]
        let root = (alpha_lo, rat_hi(213, 100), rat_lo(333, 1000), S);
        let mut stack = vec![root];
        let mut nodes = 0u64;
        let mut s_rad = 0u64;
        let mut s_mom = 0u64;
        let mut step_ok = true;
        while let Some((th0, th1, r0, r1)) = stack.pop() {
            nodes += 1;
            if nodes > 50_000 { ok = false; step_ok = false; break; }
            // Check (4): 3 * r_hi * C_{7-step}(pi - th1 - delta) >= cos(delta)
            let c_sup = c_n_angle_up(7 - step, (pi_lo - th1 - delta).max(0));
            let mut rejected_rad = 3 * mulu(r1, c_sup) < cos_d_lo;
            // Path bound r <= C_step(th)
            if !rejected_rad && r0 > c_n_angle_up(step, th0) {
                rejected_rad = true;
            }
            // Predecessor bound (5) for step > 1 and th0 >= step*alpha/(step-1), outward for exact alpha = 0.55
            if !rejected_rad && step > 1 && th0 * ((step - 1) as i128) >= alpha_hi * (step as i128) {
                let cp = c_n_angle_up(step - 1, alpha_lo);
                let (_, _, _, c_diff) = sin_cos_enc((th0 - alpha_hi).max(0));
                if r0 > mulu(cp, c_diff.max(0)) {
                    rejected_rad = true;
                }
            }
            if rejected_rad {
                s_rad += 1;
                continue;
            }
            // Moment test (6)-(8)
            if let Some(ratio) = e17prefix_moment_test(j_big, step, p_lo, pi_lo, th0, th1, r0, r1) {
                if ratio < min_ratio { min_ratio = ratio; }
                s_mom += 1;
                continue;
            }
            if th1 - th0 <= rat_hi(1, 10_000) && r1 - r0 <= rat_hi(1, 10_000) {
                ok = false;
                step_ok = false;
                break;
            }
            if th1 - th0 >= r1 - r0 {
                let m = th0 + (th1 - th0) / 2;
                stack.push((m, th1, r0, r1));
                stack.push((th0, m, r0, r1));
            } else {
                let m = r0 + (r1 - r0) / 2;
                stack.push((th0, th1, m, r1));
                stack.push((th0, th1, r0, m));
            }
        }
        if step_ok {
            assert_eq!(nodes + 1, 2 * (s_rad + s_mom), "e17prefix step {} tree invariant failed", step);
        }
        total_nodes += nodes;
        rad_boxes += s_rad;
        mom_boxes += s_mom;
    }
    if ok {
        assert_eq!(total_nodes + 1, 2 * (rad_boxes + mom_boxes), "e17prefix total tree invariant failed");
    }
    let _ = c_n_angle_lo;
    println!(
        "e17prefix_J{} | {} | nodes {} | leaves {} (rad {} mom {}) | min_ratio(N/M*1e6) {} | {:.3}s",
        j_big, if ok { "PASS" } else { "FAIL" }, total_nodes, rad_boxes + mom_boxes, rad_boxes, mom_boxes,
        if min_ratio == i128::MAX { -1 } else { min_ratio },
        t0.elapsed().as_secs_f64()
    );
    ok == expect_pass
}

pub fn run_all_e17prefix() -> bool {
    let mut ok = true;
    ok &= run_e17prefix_case(3, 57, 40, 33, true);
    ok &= run_e17prefix_case(4, 143, 100, 30, true);
    // Negative control: relaxed p = 1.10 (strictly violates threshold -> MUST fail!)
    ok &= run_e17prefix_case(3, 110, 100, 33, false);
    // Regression negative control for cot_max sign bug (c0_hi < 0):
    // On J=4, step=4, p=57/40, th in [1.65, 1.78], r in [0.46868, 0.46968],
    // fixed cot_max yields max N/M = 7.999335 <= 8 (None), whereas buggy divu(c_max, s_min)
    // yields 8.001131 > 8 and falsely closes.
    let (pi_lo, _) = pi_enc();
    let ctl_res = e17prefix_moment_test(
        4,
        4,
        rat_lo(57, 40),
        pi_lo,
        rat_lo(165, 100),
        rat_hi(178, 100),
        rat_lo(46868, 100_000),
        rat_hi(46968, 100_000),
    );
    let ctl_ok = ctl_res.is_none();
    println!(
        "e17prefix_ctl_cot | {} | closed={:?}",
        if ctl_ok { "FAIL (expected)" } else { "PASS (REGRESSION!)" },
        ctl_res
    );
    ok &= ctl_ok;
    ok
}

// ---------------------------------------------------------------- Dependencies 2-6

pub fn run_c17angles(n_threads: usize) -> bool {
    let fan = Fan::new(24, 40);
    let tilts: &[(i128, i128)] = &[(18, 100), (24, 100), (12, 100), (32, 100), (7, 100), (42, 100), (55, 100)];
    let kap_s = S;
    let c95_lo = rat_lo(95, 100);
    let c95_hi = rat_hi(95, 100);
    let s95_hi = rat_hi(313, 1000);
    let ulim = rat_hi(10, 100);
    let min_w = box_rat_hi(1, 10_000_000);
    let cap_h = box_rat_hi(833334, 1_000_000);
    let l_u = (box_rat_lo(-1, 1), box_rat_hi(10, 100));
    let h_u = (box_rat_lo(10, 100), box_rat_hi(95, 100));

    let mut ok = true;
    // Mode 2: L,L (2,2)
    ok &= run_5d("c17angles_m2_LL", [l_u, l_u, (0, BSCALE), (0, BSCALE), (-BSCALE, BSCALE)], [3, 3, 4, 4, 1], 128, 500_000, min_w, n_threads, true, |b| {
        let p = make_pivot(b_lo(b[0].0), b_hi(b[0].1), b_lo(b[1 + 1].0), b_hi(b[2].1), 2);
        let q = make_pivot(b_lo(b[1].0), b_hi(b[1].1), b_lo(b[3].0), b_hi(b[3].1), 2);
        let _ = (p, q);
        // Correct coordinate mapping: (u, v, rho_p, rho_q, gam)
        let pp = make_pivot(b_lo(b[0].0), b_hi(b[0].1), b_lo(b[2].0), b_hi(b[2].1), 2);
        let qq = make_pivot(b_lo(b[1].0), b_hi(b[1].1), b_lo(b[3].0), b_hi(b[3].1), 2);
        let (g0, g1) = (b_lo(b[4].0).max(-S), b_hi(b[4].1).min(S));
        if 3 * pp.sup(pp.arc.up(-S, 0), S) < S { return Some((0, None)); }
        if let Some(g) = plane_test_ext(&pp, &qq, g0, g1, kap_s, &fan, tilts, 8, true, Some(ulim), false) { return Some((1, Some(g))); }
        if let Some(g) = plane_test_ext(&qq, &pp, g0, g1, kap_s, &fan, tilts, 8, true, Some(ulim), false) { return Some((2, Some(g))); }
        None
    });
    // Mode 3: L,H (2,2)
    ok &= run_5d("c17angles_m3_LH", [l_u, (box_rat_lo(10, 100), BSCALE), (0, BSCALE), (0, cap_h), (-BSCALE, BSCALE)], [3, 3, 4, 4, 1], 256, 500_000, min_w, n_threads, true, |b| {
        let pp = make_pivot(b_lo(b[0].0), b_hi(b[0].1), b_lo(b[2].0), b_hi(b[2].1), 2);
        let qq = make_pivot(b_lo(b[1].0), b_hi(b[1].1), b_lo(b[3].0), b_hi(b[3].1), 2);
        let (g0, g1) = (b_lo(b[4].0).max(-S), b_hi(b[4].1).min(S));
        if 3 * pp.sup(pp.arc.up(-S, 0), S) < S { return Some((0, None)); }
        if let Some(g) = plane_test_ext(&pp, &qq, g0, g1, kap_s, &fan, tilts, 8, true, Some(ulim), false) { return Some((1, Some(g))); }
        if let Some(g) = plane_test_ext(&qq, &pp, g0, g1, kap_s, &fan, tilts, 8, true, Some(ulim), false) { return Some((2, Some(g))); }
        None
    });
    // Mode 4: H,L (2,2)
    ok &= run_5d("c17angles_m4_HL2", [h_u, l_u, (0, cap_h), (0, BSCALE), (-BSCALE, BSCALE)], [3, 3, 4, 4, 1], 256, 1_000_000, min_w, n_threads, true, |b| {
        let pp = make_pivot(b_lo(b[0].0), b_hi(b[0].1), b_lo(b[2].0), b_hi(b[2].1), 2);
        let qq = make_pivot(b_lo(b[1].0), b_hi(b[1].1), b_lo(b[3].0), b_hi(b[3].1), 2);
        let (g0, g1) = (b_lo(b[4].0).max(-S), b_hi(b[4].1).min(S));
        if 3 * pp.sup(pp.arc.up(-S, 0), S) < S { return Some((0, None)); }
        if let Some(g) = plane_test_ext(&pp, &qq, g0, g1, kap_s, &fan, tilts, 8, true, Some(ulim), false) { return Some((1, Some(g))); }
        if let Some(g) = plane_test_ext(&qq, &pp, g0, g1, kap_s, &fan, tilts, 8, true, Some(ulim), false) { return Some((2, Some(g))); }
        None
    });
    // Mode 5: H,L (3,2)
    let cap_s_hi = rat_hi(833334, 1_000_000);
    ok &= run_5d("c17angles_m5_HL3", [(-BSCALE, BSCALE), l_u, (0, cap_h), (0, BSCALE), (-BSCALE, BSCALE)], [3, 3, 4, 4, 1], 128, 500_000, min_w, n_threads, true, |b| {
        let u1 = b_hi(b[0].1);
        let p0 = b_lo(b[2].0);
        let pp = make_pivot_actual(b_lo(b[0].0), u1, p0, b_hi(b[2].1), 3);
        if u1 < c95_lo && p0 > mulu(cap_s_hi, mulu(c95_hi, u1) + mulu(s95_hi, pp.arc.shi)) {
            return Some((0, None));
        }
        let qq = make_pivot(b_lo(b[1].0), b_hi(b[1].1), b_lo(b[3].0), b_hi(b[3].1), 2);
        let (g0, g1) = (b_lo(b[4].0).max(-S), b_hi(b[4].1).min(S));
        if 3 * pp.sup(pp.arc.up(-S, 0), S) < S { return Some((1, None)); }
        if let Some(g) = plane_test_ext(&pp, &qq, g0, g1, kap_s, &fan, tilts, 8, true, Some(ulim), false) { return Some((2, Some(g))); }
        if let Some(g) = plane_test_ext(&qq, &pp, g0, g1, kap_s, &fan, tilts, 8, true, Some(ulim), false) { return Some((3, Some(g))); }
        None
    });
    // Negative control: Mode 2 with cap = 1.0 and u up to 1.0 (must fail!)
    ok &= run_5d("c17angles_ctl", [(-BSCALE, BSCALE), (-BSCALE, BSCALE), (0, BSCALE), (0, BSCALE), (-BSCALE, BSCALE)], [3, 3, 4, 4, 1], 1, 100_000, min_w, 1, false, |b| {
        let pp = make_pivot(b_lo(b[0].0), b_hi(b[0].1), b_lo(b[2].0), b_hi(b[2].1), 2);
        let qq = make_pivot(b_lo(b[1].0), b_hi(b[1].1), b_lo(b[3].0), b_hi(b[3].1), 2);
        let (g0, g1) = (b_lo(b[4].0).max(-S), b_hi(b[4].1).min(S));
        if 3 * pp.sup(pp.arc.up(-S, 0), S) < S { return Some((0, None)); }
        if let Some(g) = plane_test_ext(&pp, &qq, g0, g1, kap_s, &fan, tilts, 8, true, Some(ulim), false) { return Some((1, Some(g))); }
        if let Some(g) = plane_test_ext(&qq, &pp, g0, g1, kap_s, &fan, tilts, 8, true, Some(ulim), false) { return Some((2, Some(g))); }
        None
    });
    ok
}

pub fn run_c17both(n_threads: usize) -> bool {
    let fan = Fan::new(24, 40);
    let tilts: &[(i128, i128)] = &[(18, 100), (24, 100), (12, 100), (32, 100), (7, 100), (42, 100), (55, 100)];
    let kap_h = rat_hi(193, 186);
    let c93_lo = rat_lo(93, 100);
    let c93_hi = rat_hi(93, 100);
    let s93_hi = rat_hi(3676, 10_000);
    let ulim = rat_hi(10, 100);
    let min_w = box_rat_hi(1, 10_000_000);
    let lu = (box_rat_lo(-1, 1), box_rat_hi(10, 100)); // u <= 0 actually; using <= 0.1 covers strictly more
    let lu0 = (box_rat_lo(-1, 1), 0i128);
    let mu = (box_rat_lo(10, 100), box_rat_hi(93, 100));
    let mut ok = true;

    for &(name, r1, r2, d1, d2, kap) in &[
        ("c17both_m6_LM", lu0, mu, 2u32, 2u32, S),
        ("c17both_m7_ML", mu, lu0, 2, 2, S),
        ("c17both_m8_HL", (-BSCALE, BSCALE), lu0, 3, 2, kap_h),
        ("c17both_m9_LH", lu0, (-BSCALE, BSCALE), 2, 3, kap_h),
    ] {
        ok &= run_5d(name, [r1, r2, (0, BSCALE), (0, BSCALE), (-BSCALE, BSCALE)], [3, 3, 4, 4, 1], 512, 1_500_000, min_w, n_threads, true, |b| {
            let pp = if d1 == 2 { make_pivot(b_lo(b[0].0), b_hi(b[0].1), b_lo(b[2].0), b_hi(b[2].1), 2) }
                     else {
                         let u1 = b_hi(b[0].1); let p0 = b_lo(b[2].0);
                         let pv = make_pivot_actual(b_lo(b[0].0), u1, p0, b_hi(b[2].1), 3);
                         if u1 < c93_lo && p0 > mulu(c93_hi, u1) + mulu(s93_hi, pv.arc.shi) { return Some((0, None)); }
                         pv
                     };
            let qq = if d2 == 2 { make_pivot(b_lo(b[1].0), b_hi(b[1].1), b_lo(b[3].0), b_hi(b[3].1), 2) }
                     else {
                         let v1 = b_hi(b[1].1); let q0 = b_lo(b[3].0);
                         let pv = make_pivot_actual(b_lo(b[1].0), v1, q0, b_hi(b[3].1), 3);
                         if v1 < c93_lo && q0 > mulu(c93_hi, v1) + mulu(s93_hi, pv.arc.shi) { return Some((0, None)); }
                         pv
                     };
            let (g0, g1) = (b_lo(b[4].0).max(-S), b_hi(b[4].1).min(S));
            if 3 * pp.sup(pp.arc.up(-S, 0), S) < S { return Some((1, None)); }
            if let Some(g) = plane_test_ext(&pp, &qq, g0, g1, kap, &fan, tilts, 8, true, Some(ulim), false) { return Some((2, Some(g))); }
            if let Some(g) = plane_test_ext(&qq, &pp, g0, g1, kap, &fan, tilts, 8, true, Some(ulim), false) { return Some((3, Some(g))); }
            None
        });
    }
    let _ = lu;
    // Negative control: u_1 in [0, 0.5] (includes centered bodies -> MUST fail)
    ok &= run_5d("c17both_ctl", [(0, box_rat_hi(5, 10)), mu, (0, BSCALE), (0, BSCALE), (-BSCALE, BSCALE)], [3, 3, 4, 4, 1], 1, 50_000, min_w, 1, false, |b| {
        let pp = make_pivot(b_lo(b[0].0), b_hi(b[0].1), b_lo(b[2].0), b_hi(b[2].1), 2);
        let qq = make_pivot(b_lo(b[1].0), b_hi(b[1].1), b_lo(b[3].0), b_hi(b[3].1), 2);
        let (g0, g1) = (b_lo(b[4].0).max(-S), b_hi(b[4].1).min(S));
        if 3 * pp.sup(pp.arc.up(-S, 0), S) < S { return Some((1, None)); }
        if let Some(g) = plane_test_ext(&pp, &qq, g0, g1, S, &fan, tilts, 8, true, Some(ulim), false) { return Some((2, Some(g))); }
        if let Some(g) = plane_test_ext(&qq, &pp, g0, g1, S, &fan, tilts, 8, true, Some(ulim), false) { return Some((3, Some(g))); }
        None
    });
    ok
}

pub fn run_c17high(n_threads: usize) -> bool {
    let fan = Fan::new(24, 40);
    let tilts: &[(i128, i128)] = &[(18, 100), (24, 100), (12, 100), (32, 100), (7, 100), (42, 100), (55, 100)];
    let kap_j = rat_hi(1001, 1000);
    let kap_h = rat_hi(1038, 1000);
    let c999_lo = rat_lo(999, 1000);
    let c999_hi = rat_hi(999, 1000);
    let s999_hi = rat_hi(4472, 100_000);
    let c93_lo = rat_lo(93, 100);
    let c93_hi = rat_hi(93, 100);
    let s93_hi = rat_hi(3676, 10_000);
    let ulim = rat_hi(85, 100);
    let min_w = box_rat_hi(1, 10_000_000);
    let mu = (0i128, box_rat_hi(93, 100));
    let mut ok = true;

    for &(name, r1, r2, d1, d2, a1, s1_lim, a2, s2_lim, kap) in &[
        ("c17high_m10_JM", (-BSCALE, BSCALE), mu, 3u32, 2u32, (c999_lo, c999_hi), s999_hi, (0, 0), 0, kap_j),
        ("c17high_m11_MJ", mu, (-BSCALE, BSCALE), 2, 3, (0, 0), 0, (c999_lo, c999_hi), s999_hi, kap_j),
        ("c17high_m12_JH", (-BSCALE, BSCALE), (-BSCALE, BSCALE), 3, 3, (c999_lo, c999_hi), s999_hi, (c93_lo, c93_hi), s93_hi, kap_h),
        ("c17high_m13_HJ", (-BSCALE, BSCALE), (-BSCALE, BSCALE), 3, 3, (c93_lo, c93_hi), s93_hi, (c999_lo, c999_hi), s999_hi, kap_h),
    ] {
        ok &= run_5d(name, [r1, r2, (0, BSCALE), (0, BSCALE), (-BSCALE, BSCALE)], [3, 3, 4, 4, 1], 1024, 2_000_000, min_w, n_threads, true, |b| {
            let pp = if d1 == 2 { make_pivot(b_lo(b[0].0), b_hi(b[0].1), b_lo(b[2].0), b_hi(b[2].1), 2) }
                     else {
                         let u1 = b_hi(b[0].1); let p0 = b_lo(b[2].0);
                         let pv = make_pivot_actual(b_lo(b[0].0), u1, p0, b_hi(b[2].1), 3);
                         if u1 < a1.0 && p0 > mulu(a1.1, u1) + mulu(s1_lim, pv.arc.shi) { return Some((0, None)); }
                         pv
                     };
            let qq = if d2 == 2 { make_pivot(b_lo(b[1].0), b_hi(b[1].1), b_lo(b[3].0), b_hi(b[3].1), 2) }
                     else {
                         let v1 = b_hi(b[1].1); let q0 = b_lo(b[3].0);
                         let pv = make_pivot_actual(b_lo(b[1].0), v1, q0, b_hi(b[3].1), 3);
                         if v1 < a2.0 && q0 > mulu(a2.1, v1) + mulu(s2_lim, pv.arc.shi) { return Some((0, None)); }
                         pv
                     };
            let (g0, g1) = (b_lo(b[4].0).max(-S), b_hi(b[4].1).min(S));
            if 3 * pp.sup(pp.arc.up(-S, 0), S) < S { return Some((1, None)); }
            if let Some(g) = plane_test_ext(&pp, &qq, g0, g1, kap, &fan, tilts, 8, true, Some(ulim), false) { return Some((2, Some(g))); }
            if let Some(g) = plane_test_ext(&qq, &pp, g0, g1, kap, &fan, tilts, 8, true, Some(ulim), false) { return Some((3, Some(g))); }
            None
        });
    }
    // Negative control: loosen J cosine from 0.999 to 0.50 (includes centered bodies -> MUST fail)
    ok &= run_5d("c17high_ctl", [(-BSCALE, BSCALE), mu, (0, BSCALE), (0, BSCALE), (-BSCALE, BSCALE)], [3, 3, 4, 4, 1], 1, 100_000, min_w, 1, false, |b| {
        let u1 = b_hi(b[0].1); let p0 = b_lo(b[2].0);
        let pp = make_pivot_actual(b_lo(b[0].0), u1, p0, b_hi(b[2].1), 3);
        if u1 < rat_lo(50, 100) && p0 > mulu(rat_hi(50, 100), u1) + mulu(rat_hi(87, 100), pp.arc.shi) { return Some((0, None)); }
        let qq = make_pivot(b_lo(b[1].0), b_hi(b[1].1), b_lo(b[3].0), b_hi(b[3].1), 2);
        let (g0, g1) = (b_lo(b[4].0).max(-S), b_hi(b[4].1).min(S));
        if 3 * pp.sup(pp.arc.up(-S, 0), S) < S { return Some((1, None)); }
        if let Some(g) = plane_test_ext(&pp, &qq, g0, g1, rat_hi(15, 10), &fan, tilts, 8, true, Some(ulim), false) { return Some((2, Some(g))); }
        if let Some(g) = plane_test_ext(&qq, &pp, g0, g1, rat_hi(15, 10), &fan, tilts, 8, true, Some(ulim), false) { return Some((3, Some(g))); }
        None
    });
    ok
}

pub fn run_c18proof_mode(mode: &str, n_threads: usize, shard_range: Option<(usize, usize)>) -> bool {
    let fan = Fan::new(24, 40);
    let tilts: &[(i128, i128)] = &[(18, 100), (24, 100), (12, 100), (32, 100), (7, 100), (42, 100), (55, 100)];
    let w93 = rat_lo(93, 100);
    let b70 = rat_lo(70, 100);
    let kap_h = rat_hi(1038, 1000);
    let r_lo_pref = box_rat_lo(701754, 1_000_000);
    let ulim = rat_hi(85, 100);
    let min_w = box_rat_hi(1, 10_000_000);
    let r2u = (0i128, box_rat_hi(93, 100));
    let mut ok = true;

    for &(tag, name, d1, d2, kap) in &[
        ("m9", "c18proof_m9_22", 2u32, 2u32, S),
        ("m10", "c18proof_m10_32", 3, 2, kap_h),
        ("m11", "c18proof_m11_23", 2, 3, kap_h),
        ("m12", "c18proof_m12_33", 3, 3, kap_h),
    ] {
        if mode != "all" && mode != tag {
            continue;
        }
        let u_r = if d1 == 2 { r2u } else { (-BSCALE, BSCALE) };
        let v_r = if d2 == 2 { r2u } else { (-BSCALE, BSCALE) };
        let p_r = if d1 == 2 { (r_lo_pref, BSCALE) } else { (0, BSCALE) };
        let q_r = if d2 == 2 { (r_lo_pref, BSCALE) } else { (0, BSCALE) };
        let g_r = if d1 == 2 && d2 == 2 { (box_rat_lo(70, 100), BSCALE) } else { (-BSCALE, BSCALE) };
        let k_cnt = (if d1 == 3 { 1 } else { 0 }) + (if d2 == 3 { 1 } else { 0 });

        ok &= run_5d_range(name, [u_r, v_r, p_r, q_r, g_r], [3, 3, 4, 4, 2], 1024, 2_000_000, min_w, n_threads, true, shard_range, |b| {
            let (g0, g1) = (b_lo(b[4].0).max(-S), b_hi(b[4].1).min(S));
            let pp = if d1 == 2 {
                make_pivot(b_lo(b[0].0), b_hi(b[0].1), b_lo(b[2].0), b_hi(b[2].1), 2)
            } else {
                let u0 = b_lo(b[0].0); let p1 = b_hi(b[2].1);
                if 57 * p1 < 20 * (S + u0) { return Some((0, None)); }
                let pv = make_pivot_actual(u0, b_hi(b[0].1), b_lo(b[2].0), p1, 3);
                if pv.rlo > third_turn_radius_hi(w93, pv.arc.c1, pv.arc.shi, S) { return Some((0, None)); }
                pv
            };
            let qq = if d2 == 2 {
                make_pivot(b_lo(b[1].0), b_hi(b[1].1), b_lo(b[3].0), b_hi(b[3].1), 2)
            } else {
                let v0 = b_lo(b[1].0); let q1 = b_hi(b[3].1);
                if 57 * q1 < 20 * (S + v0) { return Some((0, None)); }
                let pv = make_pivot_actual(v0, b_hi(b[1].1), b_lo(b[3].0), q1, 3);
                if pv.rlo > third_turn_radius_hi(w93, pv.arc.c1, pv.arc.shi, S) { return Some((0, None)); }
                pv
            };
            if k_cnt >= 1 {
                let c_lim = sep_cos_hi(g1, b70, k_cnt);
                if k_cnt == 1 {
                    let t = if d1 == 3 { &pp } else { &qq };
                    if t.rlo > third_turn_radius_hi(w93, t.arc.c1, t.arc.shi, c_lim) { return Some((0, None)); }
                } else if pp.rlo > third_turn_radius_hi(w93, pp.arc.c1, pp.arc.shi, c_lim)
                    && qq.rlo > third_turn_radius_hi(w93, qq.arc.c1, qq.arc.shi, c_lim)
                {
                    return Some((0, None));
                }
            }
            if 3 * pp.sup(pp.arc.up(-S, 0), S) < S { return Some((1, None)); }
            if let Some(g) = plane_test_ext(&pp, &qq, g0, g1, kap, &fan, tilts, 8, true, Some(ulim), false) { return Some((2, Some(g))); }
            if let Some(g) = plane_test_ext(&qq, &pp, g0, g1, kap, &fan, tilts, 8, true, Some(ulim), false) { return Some((3, Some(g))); }
            None
        });
    }
    if mode == "all" || mode == "ctl" {
        // Negative control: gamma from -1.0 (antipodal transverse directions -> MUST fail!)
        ok &= run_5d("c18proof_ctl", [r2u, r2u, (r_lo_pref, BSCALE), (r_lo_pref, BSCALE), (-BSCALE, BSCALE)], [3, 3, 4, 4, 2], 1, 100_000, min_w, 1, false, |b| {
            let pp = make_pivot(b_lo(b[0].0), b_hi(b[0].1), b_lo(b[2].0), b_hi(b[2].1), 2);
            let qq = make_pivot(b_lo(b[1].0), b_hi(b[1].1), b_lo(b[3].0), b_hi(b[3].1), 2);
            let (g0, g1) = (b_lo(b[4].0).max(-S), b_hi(b[4].1).min(S));
            if 3 * pp.sup(pp.arc.up(-S, 0), S) < S { return Some((1, None)); }
            if let Some(g) = plane_test_ext(&pp, &qq, g0, g1, S, &fan, tilts, 8, true, Some(ulim), false) { return Some((2, Some(g))); }
            if let Some(g) = plane_test_ext(&qq, &pp, g0, g1, S, &fan, tilts, 8, true, Some(ulim), false) { return Some((3, Some(g))); }
            None
        });
    }
    ok
}

pub fn run_c18proof(n_threads: usize) -> bool {
    run_c18proof_mode("all", n_threads, None)
}

pub fn run_a17joint(n_threads: usize) -> bool {
    let fan = Fan::new(24, 40);
    let tilts: &[(i128, i128)] = &[(18, 100), (24, 100), (12, 100), (32, 100), (7, 100), (42, 100), (55, 100)];
    let kap_e = rat_hi(49, 48);
    let c96_lo = rat_lo(96, 100);
    let c96_hi = rat_hi(96, 100);
    let s96_hi = rat_hi(28, 100); // exact: 0.96^2 + 0.28^2 = 1.00
    let ulim = rat_hi(10, 100);
    let min_w = box_rat_hi(1, 10_000_000);
    let cap_h = box_rat_hi(833334, 1_000_000);
    let lu = (0i128, box_rat_hi(10, 100));
    let hu = (box_rat_lo(10, 100), box_rat_hi(96, 100));
    let mut ok = true;

    for &(name, r1, r2, p_r, q_r, d1, d2) in &[
        ("a17joint_EE", (-BSCALE, BSCALE), (-BSCALE, BSCALE), (0, BSCALE), (0, BSCALE), 3u32, 3u32),
        ("a17joint_EL", (-BSCALE, BSCALE), lu, (0, BSCALE), (0, BSCALE), 3, 2),
        ("a17joint_LE", lu, (-BSCALE, BSCALE), (0, BSCALE), (0, BSCALE), 2, 3),
        ("a17joint_EH", (-BSCALE, BSCALE), hu, (0, BSCALE), (0, cap_h), 3, 2),
        ("a17joint_HE", hu, (-BSCALE, BSCALE), (0, cap_h), (0, BSCALE), 2, 3),
    ] {
        ok &= run_5d(name, [r1, r2, p_r, q_r, (-BSCALE, BSCALE)], [3, 3, 4, 4, 1], 512, 1_500_000, min_w, n_threads, true, |b| {
            let pp = if d1 == 2 { make_pivot(b_lo(b[0].0), b_hi(b[0].1), b_lo(b[2].0), b_hi(b[2].1), 2) }
                     else {
                         let u1 = b_hi(b[0].1); let p0 = b_lo(b[2].0);
                         let pv = make_pivot_actual(b_lo(b[0].0), u1, p0, b_hi(b[2].1), 3);
                         if u1 < c96_lo && p0 > mulu(c96_hi, u1) + mulu(s96_hi, pv.arc.shi) { return Some((0, None)); }
                         pv
                     };
            let qq = if d2 == 2 { make_pivot(b_lo(b[1].0), b_hi(b[1].1), b_lo(b[3].0), b_hi(b[3].1), 2) }
                     else {
                         let v1 = b_hi(b[1].1); let q0 = b_lo(b[3].0);
                         let pv = make_pivot_actual(b_lo(b[1].0), v1, q0, b_hi(b[3].1), 3);
                         if v1 < c96_lo && q0 > mulu(c96_hi, v1) + mulu(s96_hi, pv.arc.shi) { return Some((0, None)); }
                         pv
                     };
            let (g0, g1) = (b_lo(b[4].0).max(-S), b_hi(b[4].1).min(S));
            if 3 * pp.sup(pp.arc.up(-S, 0), S) < S { return Some((1, None)); }
            let cut1 = if d1 == 2 { Some(ulim) } else { None };
            let cut2 = if d2 == 2 { Some(ulim) } else { None };
            if let Some(g) = plane_test_ext(&pp, &qq, g0, g1, kap_e, &fan, tilts, 8, true, cut1, false) { return Some((2, Some(g))); }
            if let Some(g) = plane_test_ext(&qq, &pp, g0, g1, kap_e, &fan, tilts, 8, true, cut2, false) { return Some((3, Some(g))); }
            None
        });
    }
    // Negative control: H cap relaxed to 1.0 (must fail)
    ok &= run_5d("a17joint_ctl", [hu, (-BSCALE, BSCALE), (0, BSCALE), (0, BSCALE), (-BSCALE, BSCALE)], [3, 3, 4, 4, 1], 1, 100_000, min_w, 1, false, |b| {
        let pp = make_pivot(b_lo(b[0].0), b_hi(b[0].1), b_lo(b[2].0), b_hi(b[2].1), 2);
        let qq = make_pivot_actual(b_lo(b[1].0), b_hi(b[1].1), b_lo(b[3].0), b_hi(b[3].1), 3);
        let (g0, g1) = (b_lo(b[4].0).max(-S), b_hi(b[4].1).min(S));
        if 3 * pp.sup(pp.arc.up(-S, 0), S) < S { return Some((1, None)); }
        if let Some(g) = plane_test_ext(&pp, &qq, g0, g1, kap_e, &fan, tilts, 8, true, Some(ulim), false) { return Some((2, Some(g))); }
        if let Some(g) = plane_test_ext(&qq, &pp, g0, g1, kap_e, &fan, tilts, 8, true, None, false) { return Some((3, Some(g))); }
        None
    });
    ok
}

pub fn run_l22quarter_mode(mode: &str, n_threads: usize, shard_range: Option<(usize, usize)>) -> bool {
    let fan = Fan::new(24, 40);
    let cube = Cube::new(2);
    let tilts: &[(i128, i128)] = &[(18, 100), (24, 100), (12, 100), (32, 100), (7, 100), (42, 100), (55, 100)];
    let rots: [i128; 2] = [rat_lo(95, 100), rat_lo(85, 100)];
    let alphas: [i128; 2] = [rat_lo(28, 100), rat_lo(42, 100)];
    let w90 = rat_lo(90, 100);
    let b25 = rat_lo(25, 100);
    let kap_3 = rat_hi(1056, 1000);
    let r_lo_pref = box_rat_lo(701754, 1_000_000);
    let ulim = rat_hi(85, 100);
    let min_w = box_rat_hi(1, 10_000_000);
    let r2u = (0i128, box_rat_hi(90, 100));
    let mut ok = true;

    for &(tag, name, d1, d2, kap) in &[
        ("22", "l22quarter_22", 2u32, 2u32, S),
        ("32", "l22quarter_32", 3, 2, kap_3),
        ("33", "l22quarter_33", 3, 3, kap_3),
    ] {
        if mode != "all" && mode != tag {
            continue;
        }
        let u_r = if d1 == 2 { r2u } else { (-BSCALE, BSCALE) };
        let v_r = if d2 == 2 { r2u } else { (-BSCALE, BSCALE) };
        let p_r = if d1 == 2 { (r_lo_pref, BSCALE) } else { (0, BSCALE) };
        let q_r = if d2 == 2 { (r_lo_pref, BSCALE) } else { (0, BSCALE) };
        let g_r = if d1 == 2 && d2 == 2 { (box_rat_lo(25, 100), BSCALE) } else { (-BSCALE, BSCALE) };
        let k_cnt = (if d1 == 3 { 1 } else { 0 }) + (if d2 == 3 { 1 } else { 0 });

        ok &= run_5d_range(name, [u_r, v_r, p_r, q_r, g_r], [3, 3, 4, 4, 2], 1024, 2_000_000, min_w, n_threads, true, shard_range, |b| {
            let (g0, g1) = (b_lo(b[4].0).max(-S), b_hi(b[4].1).min(S));
            if d1 == 3 && d2 == 3 && b_lo(b[0].0) > b_hi(b[1].1) { return Some((0, None)); }
            let pp = if d1 == 2 {
                make_pivot(b_lo(b[0].0), b_hi(b[0].1), b_lo(b[2].0), b_hi(b[2].1), 2)
            } else {
                let u0 = b_lo(b[0].0); let p1 = b_hi(b[2].1);
                if 57 * p1 < 20 * (S + u0) { return Some((0, None)); }
                let pv = make_pivot_actual(u0, b_hi(b[0].1), b_lo(b[2].0), p1, 3);
                if turn_exceeds(pv.rlo, w90, pv.arc.c1, pv.arc.shi, S) { return Some((0, None)); }
                pv
            };
            let qq = if d2 == 2 {
                make_pivot(b_lo(b[1].0), b_hi(b[1].1), b_lo(b[3].0), b_hi(b[3].1), 2)
            } else {
                let v0 = b_lo(b[1].0); let q1 = b_hi(b[3].1);
                if 57 * q1 < 20 * (S + v0) { return Some((0, None)); }
                let pv = make_pivot_actual(v0, b_hi(b[1].1), b_lo(b[3].0), q1, 3);
                if turn_exceeds(pv.rlo, w90, pv.arc.c1, pv.arc.shi, S) { return Some((0, None)); }
                pv
            };
            if k_cnt >= 1 && g1 < b25 {
                let cd_hi = cos_delta_hi(g1, b25);
                if k_cnt == 1 {
                    let t = if d1 == 3 { &pp } else { &qq };
                    if turn_exceeds(t.rlo, w90, t.arc.c1, t.arc.shi, cd_hi.max(0)) {
                        return Some((0, None));
                    }
                } else {
                    let c_half = sep_cos_hi(g1, b25, 2);
                    if turn_exceeds(pp.rlo, w90, pp.arc.c1, pp.arc.shi, c_half)
                        && turn_exceeds(qq.rlo, w90, qq.arc.c1, qq.arc.shi, c_half)
                    {
                        return Some((0, None));
                    }
                    if let (Some(c1), Some(c2)) = (
                        find_turn_c_lo(pp.rlo, w90, pp.arc.c1, pp.arc.shi),
                        find_turn_c_lo(qq.rlo, w90, qq.arc.c1, qq.arc.shi),
                    ) {
                        let s1_hi = squ((S - muld(c1, c1)).max(0));
                        let s2_hi = squ((S - muld(c2, c2)).max(0));
                        let cos_sum_lo = muld(c1, c2) - mulu(s1_hi, s2_hi);
                        if cos_sum_lo > cd_hi {
                            return Some((0, None));
                        }
                    }
                }
            }
            if 3 * pp.sup(pp.arc.up(-S, 0), S) < S && 3 * qq.sup(qq.arc.up(-S, 0), S) < S { return Some((1, None)); }
            if volume_test(&pp, &qq, g0, g1, kap, &cube, 8) { return Some((2, None)); }
            if let Some(g) = inclined_plane_test(&pp, &qq, g0, g1, kap, &alphas, &fan, 8) { return Some((3, Some(g))); }
            let cut1 = if d1 == 2 { Some(ulim) } else { None };
            let cut2 = if d2 == 2 { Some(ulim) } else { None };
            if let Some(g) = plane_test_ext(&pp, &qq, g0, g1, kap, &fan, tilts, 8, true, cut1, false) { return Some((4, Some(g))); }
            if let Some(g) = plane_test_ext(&qq, &pp, g0, g1, kap, &fan, tilts, 8, true, cut2, false) { return Some((4, Some(g))); }
            for &cr in &rots {
                if let Some(g) = plane_test_rotated(&pp, &qq, g0, g1, kap, cr, &fan, tilts, 8) { return Some((5, Some(g))); }
                if let Some(g) = plane_test_rotated(&qq, &pp, g0, g1, kap, cr, &fan, tilts, 8) { return Some((5, Some(g))); }
            }
            None
        });
    }
    if mode == "all" || mode == "ctl" {
        // Negative control 1: gamma from -1.0 (antipodal transverse directions -> MUST fail)
        // Includes rotated and inclined tests so regressions in plane_test_rotated are tested too.
        ok &= run_5d("l22quarter_ctl", [r2u, r2u, (r_lo_pref, BSCALE), (r_lo_pref, BSCALE), (-BSCALE, BSCALE)], [3, 3, 4, 4, 2], 1, 50_000, min_w, 1, false, |b| {
            let pp = make_pivot(b_lo(b[0].0), b_hi(b[0].1), b_lo(b[2].0), b_hi(b[2].1), 2);
            let qq = make_pivot(b_lo(b[1].0), b_hi(b[1].1), b_lo(b[3].0), b_hi(b[3].1), 2);
            let (g0, g1) = (b_lo(b[4].0).max(-S), b_hi(b[4].1).min(S));
            if volume_test(&pp, &qq, g0, g1, S, &cube, 8) { return Some((2, None)); }
            if let Some(g) = inclined_plane_test(&pp, &qq, g0, g1, S, &alphas, &fan, 8) { return Some((3, Some(g))); }
            if let Some(g) = plane_test_ext(&pp, &qq, g0, g1, S, &fan, tilts, 8, true, Some(ulim), false) { return Some((4, Some(g))); }
            for &cr in &rots {
                if let Some(g) = plane_test_rotated(&pp, &qq, g0, g1, S, cr, &fan, tilts, 8) { return Some((5, Some(g))); }
                if let Some(g) = plane_test_rotated(&qq, &pp, g0, g1, S, cr, &fan, tilts, 8) { return Some((5, Some(g))); }
            }
            None
        });
        // Negative control 2 (regression check for missing td factor in plane_test_rotated):
        // Unresolved box from l22quarter_ctl (gamma in [-0.9375, -0.875] < 0.25) where fixed
        // plane_test_rotated returns None (cannot close), whereas missing-td (td * m_lo -> 100x
        // too small M) falsely closes.
        let td_ctl_box: Box5 = [
            (box_rat_lo(421875, 1_000_000), box_rat_hi(450000, 1_000_000)),
            (box_rat_lo(590625, 1_000_000), box_rat_hi(618750, 1_000_000)),
            (box_rat_lo(832236, 1_000_000), box_rat_hi(841557, 1_000_000)),
            (box_rat_lo(794955, 1_000_000), box_rat_hi(804277, 1_000_000)),
            (box_rat_lo(-9375, 10_000), box_rat_hi(-8750, 10_000)),
        ];
        ok &= run_5d("l22quarter_ctl_td", td_ctl_box, [3, 3, 4, 4, 2], 1, 1, BSCALE, 1, false, |b| {
            let pp = make_pivot(b_lo(b[0].0), b_hi(b[0].1), b_lo(b[2].0), b_hi(b[2].1), 2);
            let qq = make_pivot(b_lo(b[1].0), b_hi(b[1].1), b_lo(b[3].0), b_hi(b[3].1), 2);
            let (g0, g1) = (b_lo(b[4].0).max(-S), b_hi(b[4].1).min(S));
            for &cr in &rots {
                if let Some(g) = plane_test_rotated(&pp, &qq, g0, g1, S, cr, &fan, tilts, 8) { return Some((5, Some(g))); }
                if let Some(g) = plane_test_rotated(&qq, &pp, g0, g1, S, cr, &fan, tilts, 8) { return Some((5, Some(g))); }
            }
            None
        });
    }
    ok
}

pub fn run_l22quarter(n_threads: usize) -> bool {
    run_l22quarter_mode("all", n_threads, None)
}
