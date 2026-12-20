//! Clean-room exact i128/U256 joint penultimate-turn interval engine for:
//!   - `c28four`: `4+2` and `4+3` (first & second drivers)
//!   - `c28extra`: `4+3` (first & second drivers)
//!
//! Includes:
//!   - Exact `G_k` penultimate-turn interval support (`k in {1, 2}`, `j in {3, 4}`) with
//!     12 / 16 `a`-knot partitions and `a_* = cos(arccos(z) / (k + 2))` handling.
//!   - Predecessor radius bound `max_{y in [v, 1]} ((d+y)/(d+1))(u y + sqrt(1-u^2)sqrt(1-y^2))_+`.
//!   - Actual L4 radius and normalised S2 radius on all boxes.
//!   - Inclined plane, 2D meridian (`N > 8M`), and 3D tetrahedral volume first-moment tests.
//!   - `std::thread::scope` parallelism, strict outward rounding at `S = 2^40`,
//!     and exact tree invariant `nodes + 1 == 2 * leaves`.

use crate::tpk::{
    b_hi, b_lo, box_rat_hi, box_rat_lo, cheb_t_s_enc, cut_lower, divd, divu, g_up, muld, mulu,
    rat_hi, rat_lo, run_5d, sqd, squ, Arc, Cube, Fan, Pivot, S, S2,
};
use crate::u256::{
    div_ceil_i128, div_floor_i128, mul_div_ceil_i128, mul_div_floor_i128, BSCALE, U256,
};

#[derive(Clone, Copy, Debug)]
pub struct C28Config {
    pub name: &'static str,
    pub short_depth: u32, // 2 for 4+2, 3 for 4+3 and c28extra
    pub v_long_lo: i128,  // 0.86 (4+2), 0.7926 (4+3, c28extra)
    pub v_long_hi: i128,
    pub u_s_lo: i128,         // -1.0 (4+2), 0.7926 (4+3), 0.75 (c28extra)
    pub u_s_hi: i128,         // 0.7926 (4+2), 1.0 (4+3, c28extra)
    pub k_val_lo: i128,       // K = G_3(v_long) lower bound
    pub k_val_hi: i128,       // K = G_3(v_long) upper bound
    pub w_val_lo: i128,       // w = sqrt(1 - v_long^2) lower bound
    pub w_val_hi: i128,       // w = sqrt(1 - v_long^2) upper bound
    pub kap_hi: i128,         // 1.131 (4+2), 1.175 (4+3, c28extra)
    pub b_pred_lo: i128,      // predecessor slope lower bound (for S_3 in 4+3/extra, L_4 in 4+2)
    pub b_pred_long_lo: i128, // predecessor slope lower bound for L_4
    pub a_pred_lo: i128,      // predecessor transverse bound
    pub n_knots: usize,       // 12 (first driver) or 16 (second driver)
    pub planes_only: bool,    // mutation control, drop volume and inclined tests
}

pub fn cfg_c28four_42(second: bool) -> C28Config {
    C28Config {
        name: if second {
            "c28four_42_drv2"
        } else {
            "c28four_42_drv1"
        },
        short_depth: 2,
        v_long_lo: rat_lo(86, 100),
        v_long_hi: rat_hi(86, 100),
        u_s_lo: -BSCALE,
        u_s_hi: box_rat_hi(7926, 10_000),
        k_val_lo: rat_lo(953083, 1_000_000),
        k_val_hi: rat_hi(953084, 1_000_000),
        w_val_lo: rat_lo(510294, 1_000_000),
        w_val_hi: rat_hi(510295, 1_000_000),
        kap_hi: rat_hi(1131, 1000),
        b_pred_lo: rat_lo(1685, 1000),
        b_pred_long_lo: rat_lo(1685, 1000),
        a_pred_lo: rat_lo(61, 100),
        n_knots: if second { 16 } else { 12 },
        planes_only: false,
    }
}

pub fn cfg_c28four_43(second: bool) -> C28Config {
    C28Config {
        name: if second {
            "c28four_43_drv2"
        } else {
            "c28four_43_drv1"
        },
        short_depth: 3,
        v_long_lo: rat_lo(7926, 10_000),
        v_long_hi: rat_hi(7926, 10_000),
        u_s_lo: box_rat_lo(7926, 10_000),
        u_s_hi: BSCALE,
        k_val_lo: rat_lo(930309, 1_000_000),
        k_val_hi: rat_hi(930310, 1_000_000),
        w_val_lo: rat_lo(609741, 1_000_000),
        w_val_hi: rat_hi(609742, 1_000_000),
        kap_hi: rat_hi(1175, 1000),
        b_pred_lo: rat_lo(12997, 10_000),
        b_pred_long_lo: rat_lo(12997, 10_000),
        a_pred_lo: rat_lo(61, 100),
        n_knots: if second { 16 } else { 12 },
        planes_only: false,
    }
}

pub fn cfg_c28extra(second: bool) -> C28Config {
    C28Config {
        name: if second {
            "c28extra_drv2"
        } else {
            "c28extra_drv1"
        },
        short_depth: 3,
        v_long_lo: rat_lo(7926, 10_000),
        v_long_hi: rat_hi(7926, 10_000),
        u_s_lo: box_rat_lo(75, 100),
        u_s_hi: BSCALE,
        k_val_lo: rat_lo(930309, 1_000_000),
        k_val_hi: rat_hi(930310, 1_000_000),
        w_val_lo: rat_lo(609741, 1_000_000),
        w_val_hi: rat_hi(609742, 1_000_000),
        kap_hi: rat_hi(1175, 1000),
        b_pred_lo: rat_lo(11338, 10_000),
        b_pred_long_lo: rat_lo(12997, 10_000),
        a_pred_lo: rat_lo(61, 100),
        n_knots: if second { 16 } else { 12 },
        planes_only: false,
    }
}

/// Evaluate `f_k(a, z) = (1/2) a^k (1 + C z + sqrt((1-C^2)(1-z^2)))_+` upper bound
/// for a fixed `a in [0.5, 1]` and `z in [z_lo, z_hi]`, where `C = T_k(a)`, `k in {1, 2}`.
#[inline]
fn pen_f_at_a_up(k: u32, a: i128, z_lo: i128, z_hi: i128) -> i128 {
    let ac = a.max(S / 2).min(S);
    let (c_lo, c_hi) = cheb_t_s_enc(k, ac);
    let c_arc = Arc::new(c_lo, c_hi);
    let s_hi = c_arc.shi;
    let z_arc = Arc::new(z_lo.max(-S), z_hi.min(S));
    let dot_hi = z_arc.up(c_lo, s_hi).max(z_arc.up(c_hi, s_hi));
    let a_pow_hi = if k == 1 { ac } else { mulu(ac, ac) };
    mul_div_ceil_i128(a_pow_hi, (S + dot_hi).max(0), 2 * S).min(S)
}

/// Exact joint penultimate-turn interval upper bound on suffix support / pivot radius
/// for suffix order `j in {3, 4}` (`k = j - 2 in {1, 2}`), `a in [a0, a1]`, `z in [z_lo, z_hi]`.
/// Uses `a_* = cos(arccos(z) / (k + 2))` unimodality and `-1` for `T_4(0.5)` on the first
/// `k = 2` interval (`a <= 1/sqrt(2)`).
#[inline]
pub fn pen_turn_sup_up(j: u32, a0: i128, a1: i128, z_lo: i128, z_hi: i128) -> i128 {
    assert!(j == 3 || j == 4);
    let k = j - 2; // 1 or 2
    let zl = z_lo.max(-S);
    let zh = z_hi.min(S);
    let gk = g_up(k, zh);

    // Raise any a < 0.5 to 0.5; for k == 2, any a0 <= 1/sqrt(2) uses -1 in place of T_4(0.5).
    let inv_rt2_hi = rat_hi(707107, 1_000_000);
    let a0c = a0.max(S / 2).min(S);
    let a1c = a1.max(a0c).min(S);
    let t0_lo = if k == 2 && a0c <= inv_rt2_hi {
        -S
    } else {
        cheb_t_s_enc(k + 2, a0c).0
    };
    let t1_hi = cheb_t_s_enc(k + 2, a1c).1;

    let pen_hi = if zh < t0_lo {
        // a_* < a0 everywhere in [z_lo, z_hi] -> decreasing on [a0, a1], max at a0
        pen_f_at_a_up(k, a0c, zl, zh)
    } else if zl > t1_hi {
        // a_* > a1 everywhere in [z_lo, z_hi] -> increasing on [a0, a1], max at a1
        pen_f_at_a_up(k, a1c, zl, zh)
    } else {
        // [a0, a1] may contain a_* -> global peak G_{k+2}(z)
        g_up(k + 2, zh)
    };
    gk.max(pen_hi)
}

#[inline]
fn pivot_sup_pen(
    piv: &Pivot,
    a0: i128,
    a1: i128,
    x_lo: i128,
    x_hi: i128,
    e_lo: i128,
    e_hi: i128,
) -> i128 {
    let xl = x_lo.min(e_hi);
    let xh = x_hi.min(e_hi);
    let z_lo = if xl >= 0 {
        divd(xl, e_hi.max(1)).max(-S)
    } else {
        divd(xl, e_lo.max(1)).max(-S)
    };
    let z_hi = if xh >= 0 {
        divu(xh, e_lo.max(1)).min(S)
    } else {
        divu(xh, e_hi.max(1)).min(S)
    };
    if a0 == S / 2 && a1 == S {
        return mulu(mulu(piv.rhi, e_hi), g_up(piv.j, z_hi));
    }
    let g = pen_turn_sup_up(piv.j, a0, a1, z_lo, z_hi);
    mulu(mulu(piv.rhi, e_hi), g)
}

/// Early support of both arms: `max(G_3(z), kap * (1 + z) / 2)`.
#[inline]
fn early_c28_up(kap: i128, px: i128, e_lo: i128, e_hi: i128) -> i128 {
    let z_hi = if px >= 0 {
        divu(px, e_lo.max(1)).min(S)
    } else {
        divu(px, e_hi.max(1)).max(-S)
    };
    let g3 = mulu(e_hi, g_up(3, z_hi));
    let ball = mul_div_ceil_i128(kap, (px + e_hi).max(0), 2 * S);
    g3.max(ball)
}

/// Predecessor radius upper bound (`spec_s57k.md:169`):
/// `max_{y in [v, 1]} ((d + y) / (d + 1)) * (u y + sqrt(1 - u^2) sqrt(1 - y^2))_+`.
pub fn pred_radius_up(d: u32, v_lo: i128, u_lo: i128, u_hi: i128, w_hi: i128) -> i128 {
    // The derivative is negative throughout [v_lo,1] if negative at v_lo.
    let dd = d as i128;
    let v = Arc::new(v_lo, v_lo);
    let coeff = muld(dd * S + 2 * v_lo, v_lo) - S;
    let w_lo = Arc::new(u_lo, u_hi).slo;
    if coeff > 0 && mulu(dd * S + 2 * v_lo, mulu(u_hi.max(0), v.shi)) < muld(coeff, w_lo) {
        return mulu(
            div_ceil_i128(dd * S + v_lo, dd + 1),
            Arc::new(u_lo, u_hi).up(v_lo, v.shi).max(0),
        )
        .min(S);
    }
    let steps = 32i128;
    let dv = S - v_lo;
    let dd = d as i128;
    let mut best = 0i128;
    for i in 0..steps {
        let y0 = v_lo + (dv * i) / steps;
        let y1 = v_lo + (dv * (i + 1)) / steps;
        let y_arc = Arc::new(y0.max(-S), y1.min(S));
        let dot_hi = y_arc.up(u_hi, w_hi).max(y_arc.up(u_lo, w_hi)).max(0);
        let fac_hi = divu(dd * S + y1, (dd + 1) * S);
        let val = mulu(fac_hi, dot_hi);
        if val > best {
            best = val;
        }
    }
    best.min(S)
}

/// Long-arm (k=2) v1 grid. The second driver initially bisects
/// four broad bins. Additional cuts are local to unresolved intervals.
fn make_a_knots(n: usize) -> Vec<(i128, i128)> {
    let grid = [
        500, 705, 780, 810, 830, 850, 867, 883, 900, 920, 945, 970, 1000,
    ];
    let mut out = Vec::with_capacity(n);
    for (i, w) in grid.windows(2).enumerate() {
        let a = rat_lo(w[0], 1000);
        let b = rat_lo(w[1], 1000);
        if n == 16 && matches!(i, 0 | 1 | 2 | 11) {
            let m = div_floor_i128(a + b, 2);
            out.push((a, m));
            out.push((m, b));
        } else {
            out.push((a, b));
        }
    }
    assert_eq!(out.len(), n);
    assert_eq!(out[0].0, S / 2);
    assert_eq!(out[n - 1].1, S);
    assert!(out.windows(2).all(|w| w[0].1 == w[1].0));
    out
}

/// Exact predecessor triangle cut for `own` in `c28four`/`c28extra` meridian test.
/// Uses `b_cot_lo <= cot(arccos(u_pred_min))` when `depth >= 3`, or first-pole cut when `depth == 2`.
#[inline]
fn c28_pred_cut_lo(
    own: &Pivot,
    depth: u32,
    b_cot_lo: i128,
    a_pred_lo: i128,
    tn: i128,
    td: i128,
) -> i128 {
    let arc = &own.arc;
    let u_lo = arc.c0;
    let u_hi = arc.c1;
    let w_lo = arc.slo;
    let w_hi = arc.shi;
    let r_lo = own.rlo;
    let r_hi = own.rhi;
    if r_lo <= u_hi || r_lo <= 0 || w_lo <= 0 {
        return 0;
    }
    let y_hi = if depth == 2 {
        let z_lo = 2 * r_lo - u_hi;
        let z_hi = 2 * r_hi - u_lo;
        let z_abs_lo = if z_lo <= 0 && z_hi >= 0 {
            0
        } else {
            z_lo.abs().min(z_hi.abs())
        };
        if z_abs_lo > S {
            return 0;
        }
        let d_hi = squ((S - muld(z_abs_lo, z_abs_lo)).max(0));
        if w_lo <= d_hi {
            return 0;
        }
        divu(w_hi + d_hi, 2 * r_lo)
    } else {
        if muld(b_cot_lo, w_lo) <= u_hi || b_cot_lo <= 0 {
            return 0;
        }
        let u_div_r_hi = if u_hi >= 0 {
            divu(u_hi, r_lo)
        } else {
            divu(u_hi, r_hi)
        };
        let one_minus_lo = (S - u_div_r_hi).max(0);
        let slope = divu(w_hi, r_lo) - muld(one_minus_lo, b_cot_lo);
        // In the own meridian the predecessor (P,Q) has Q>0,
        // r <= uP+wQ and Q<=A. At x=1 its height Y=(1-P)/Q
        // obeys uY <= w-(r-u)/A. Round A upwards before use.
        if u_lo > 0 {
            let a_hi = a_pred_lo + 1;
            slope.min(divu((w_hi - divd(r_lo - u_hi, a_hi)).max(0), u_lo))
        } else {
            slope
        }
    };

    if y_hi < 0 {
        return 0;
    }
    let h1_lo = divd(divd(S, r_hi) - u_hi, w_hi);
    if h1_lo <= y_hi {
        return 0;
    }
    let x0_hi = if u_hi <= 0 { 0 } else { divu(u_hi, r_lo) };
    if x0_hi >= S {
        return 0;
    }
    let hx0_lo = divd((divd(S, r_hi) - mulu(u_hi, x0_hi)).max(0), w_hi);
    let a = x0_hi + mul_div_floor_i128(tn, hx0_lo, td);
    let b = S + mul_div_floor_i128(tn, h1_lo, td);
    let c = S + mul_div_floor_i128(tn, y_hi, td);
    if a < 0 || b < 0 || c < 0 {
        return 0;
    }
    let sum_sq = muld(a, a) + muld(b, b) + muld(c, c) + muld(a, b) + muld(b, c) + muld(c, a);
    muld(muld(S - x0_hi, h1_lo - y_hi), sum_sq)
}

/// Meridian test `N > 8M` using joint penultimate-turn interval `[a0, a1]` and predecessor cut.
#[allow(clippy::too_many_arguments)]
fn meridian_c28(
    own: &Pivot,
    own_depth: u32,
    own_b_cot_lo: i128,
    a_pred_lo: i128,
    oth: &Pivot,
    own_a: (i128, i128),
    oth_a: (i128, i128),
    g0: i128,
    g1: i128,
    kap: i128,
    fan: &Fan,
    tilts: &[(i128, i128)],
) -> Option<i128> {
    let arc = &own.arc;
    let w_lo = arc.slo;
    if w_lo <= 0 || own.rlo <= 0 {
        return None;
    }
    let mut lams_buf = [0i128; 256];
    let nr = fan.rays.len();
    let lams = &mut lams_buf[..nr];
    let cap_lam = 8 * S;
    for (i, &(px, py, e, _, _)) in fan.rays.iter().enumerate() {
        let own_x_lo = arc.low(px, py);
        let own_x_hi = arc.up(px, py);
        let oth_py_lo = muld(if py >= 0 { g0 } else { g1 }, py);
        let oth_py_hi = mulu(if py >= 0 { g1 } else { g0 }, py);
        let oth_x_lo = oth.arc.low(px, oth_py_lo).min(oth.arc.low(px, oth_py_hi));
        let oth_x_hi = oth.arc.up(px, oth_py_lo).max(oth.arc.up(px, oth_py_hi));
        let h = early_c28_up(kap, px, e, e)
            .max(pivot_sup_pen(
                own, own_a.0, own_a.1, own_x_lo, own_x_hi, e, e,
            ))
            .max(pivot_sup_pen(
                oth, oth_a.0, oth_a.1, oth_x_lo, oth_x_hi, e, e,
            ))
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
        if h > 128 * S || big_t > 4096 * S {
            continue;
        }
        let one_th = S + mul_div_ceil_i128(tn, h, td);
        let h_t = h + div_ceil_i128(td * S, tn);
        let mut big_m = mulu(mulu(S + big_t, h_t), mulu(one_th, one_th));
        big_m -= cut_lower(oth, g1, tn, td);
        big_m -= c28_pred_cut_lo(own, own_depth, own_b_cot_lo, a_pred_lo, tn, td);
        if big_m < 1 {
            big_m = 1;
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
        if strict_moment(big_n, big_m) {
            return Some(big_n - 8 * big_m);
        }
    }
    None
}

/// 3D tetrahedral volume moment test using joint penultimate-turn interval support.
#[allow(clippy::too_many_arguments)]
fn volume_c28(
    a: &Pivot,
    b: &Pivot,
    a_int: (i128, i128),
    b_int: (i128, i128),
    g0: i128,
    g1: i128,
    kap: i128,
    cube: &Cube,
) -> bool {
    let garc = Arc::new(g0, g1);
    let dl = muld(
        muld(muld(a.rlo, b.rlo), muld(a.arc.slo, b.arc.slo)),
        garc.slo,
    );
    if dl <= 0 {
        return false;
    }
    let cap_lam = 8 * S;
    let mut lam = [0i128; 512];
    let mut mm = [0i128; 512];
    for (i, &(vx, vy, vz)) in cube.pts.iter().enumerate() {
        let px = vx * S;
        let py = vy * S;
        let pz = vz * S;
        let ehi = cube.norms[i];
        let ua_lo = a.arc.low(px, py);
        let ua_hi = a.arc.up(px, py);
        let gp_lo = garc.low(py, pz);
        let gp_hi = garc.up(py, pz);
        let ub_lo = b.arc.low(px, gp_lo).min(b.arc.low(px, gp_hi));
        let ub_hi = b.arc.up(px, gp_lo).max(b.arc.up(px, gp_hi));
        let h = early_c28_up(kap, px, ehi - 1, ehi)
            .max(pivot_sup_pen(
                a,
                a_int.0,
                a_int.1,
                ua_lo,
                ua_hi,
                ehi - 1,
                ehi,
            ))
            .max(pivot_sup_pen(
                b,
                b_int.0,
                b_int.1,
                ub_lo,
                ub_hi,
                ehi - 1,
                ehi,
            ))
            .max(1);
        let l = (S2 / h).min(cap_lam);
        let tup = px + a.dot_up(ua_hi) + b.dot_up(ub_hi);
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

/// For predecessor (P,Q_D,Q_E), P >= B |Q|. Put h=wc', d=ws'.
/// r > u_+ + d/B forces Q_D>0 since P<=1 and |Q|<=1/B.
/// The predecessor line at X is then bounded by
/// (h - sqrt(B²(rX-u)² - (alpha*rX-d)²))/r.
/// At x0 put D=rX-u, E=alpha*rX-d and choose |E| < (Bc'-u_+/w)D.
/// Cauchy then puts this line below the pivot line, since
/// u(rX-u)+d(alpha*rX-d) <= h sqrt(B²(rX-u)²-(alpha*rX-d)²)
/// by the triangle inequality below, replacing u by u_+ on the left.
fn prune(p: &Pivot, b: i128, al: i128, s0: i128, s1: i128, c0: i128, c1: i128, end: i128) -> i128 {
    let w = p.arc.slo;
    let u = p.arc.c1;
    let d0 = muld(w, s0);
    let d1 = mulu(p.arc.shi, s1);
    if w <= 0 || p.rlo <= u.max(0) + divu(d1, b) {
        return 0;
    }
    // Sufficient condition by triangle inequality:
    // norm((u*D+d*E)/h,E) <= (u_+*D/w+|E|)/c'.
    let f = muld(b, c0) - divu(u.max(0), w);
    if f <= al {
        return 0;
    }
    let err = (d1 - muld(al, p.arc.c0)).max(mulu(al, u) - d0);
    let x = divu((u + divu(err, f - al) + 1).max(0), p.rlo);
    if x >= S {
        return 0;
    }
    let e = (d1 - muld(al, p.rlo)).max(mulu(al, p.rhi) - d0);
    let t = muld(b, p.rlo - u);
    let rad = muld(t, t) - mulu(e, e);
    if rad <= 0 {
        return 0;
    }
    let y = divu((mulu(p.arc.shi, c1) - sqd(rad)).max(0), p.rlo);
    let height = divd(end, c1) - y;
    if height <= 0 {
        return 0;
    }
    muld(muld(S - x, height), muld(x, x) + 2 * x + 3 * S)
}

/// First-pole disk for S2. 2q1=e+p, |p|<=1 and p.n>=z=2r-u.
/// At V=X(e+alpha E)+YD with n.V=L>0 and z>0,
/// 2 q1.V >= X + zL - sqrt(1-z²) sqrt(|V|²-L²).
/// Certify two points above the first-pole line independently. The
/// intervening triangle is outside by linearity. All trial coordinates
/// are dyadic and only a strictly verified point can move an upper bound.
fn captrim(p: &Pivot, al: i128, s0: i128, s1: i128, c0: i128, c1: i128, end: i128) -> i128 {
    let z = 2 * p.rlo - p.arc.c1;
    if z <= 0 || z > S {
        return 0;
    }
    let delta = squ(S - muld(z, z));
    let h = muld(p.arc.slo, c0);
    if h <= delta {
        return 0;
    }
    let d = p.arc.c0 + muld(al, muld(p.arc.slo, s0));
    let d_hi = p.arc.c1 + mulu(al, mulu(p.arc.shi, s1));
    let width = mulu(p.arc.shi, c1);
    let top = divd(end, c1);
    let outside = |x: i128, y: i128| {
        let l = muld(d, x) + muld(h, y);
        if l <= 0 {
            return false;
        }
        let vv = mulu(S + mulu(al, al), mulu(x, x)) + mulu(y, y);
        x + muld(z, l) > 2 * S + mulu(delta, squ((vv - muld(l, l)).max(0)))
    };
    if !outside(S, top) {
        return 0;
    }
    let search = |mut hi: i128, pred: &dyn Fn(i128) -> bool| {
        let mut lo = 0;
        for _ in 0..9 {
            let mid = div_floor_i128(lo + hi, 2);
            if pred(mid) {
                hi = mid;
            } else {
                lo = mid;
            }
        }
        hi
    };
    let y = search(top, &|v| outside(S, v));
    let x = search(S, &|v| {
        outside(v, divd(divd(S, p.rhi) - mulu(d_hi, v), width))
    });
    muld(muld(S - x, top - y), muld(x, x) + 2 * x + 3 * S)
}

/// Inclined plane test using both pivots and joint penultimate-turn interval support.
#[allow(clippy::too_many_arguments)]
fn inclined_c28(
    a: &Pivot,
    b: &Pivot,
    a_int: (i128, i128),
    b_int: (i128, i128),
    g0: i128,
    g1: i128,
    kap: i128,
    cfg: &C28Config,
    alphas: &[i128],
    fan: &Fan,
) -> Option<i128> {
    let w_lo = a.arc.slo;
    let z_lo = b.arc.slo;
    if w_lo <= 0 || z_lo <= 0 || a.rlo <= 0 || b.rlo <= 0 || g1 >= S {
        return None;
    }
    let sp_lo = sqd(div_floor_i128(S + g0, 2).max(0));
    let sp_hi = squ(div_ceil_i128(S + g1, 2).max(0));
    let cp_lo = sqd(div_floor_i128(S - g1, 2).max(0));
    let cp_hi = squ(div_ceil_i128(S - g0, 2).max(0));
    if cp_lo <= 0 {
        return None;
    }
    let ra = muld(a.rlo, w_lo);
    let rb = muld(b.rlo, z_lo);
    if ra <= 0 || rb <= 0 {
        return None;
    }
    let j_hi = divu(S, ra) + divu(S, rb);
    let h1 = divu((divu(S, a.rlo) - a.arc.c0).max(0), w_lo);
    let h2 = divu((divu(S, b.rlo) - b.arc.c0).max(0), z_lo);
    let cap_lam = 8 * S;
    let mut lams = [0i128; 256];
    for &al in alphas {
        let k_hi = (h1 + h2 - 2 * muld(al, sp_lo)).max(0);
        let mut big_m = divu(j_hi + 3 * k_hi, cp_lo);
        let a_end = divd(divd(S, a.rhi) - a.arc.c1, a.arc.shi) - mulu(al, sp_hi);
        let b_end = divd(divd(S, b.rhi) - b.arc.c1, b.arc.shi) - mulu(al, sp_hi);
        if a_end > 0 && b_end > 0 {
            big_m -= prune(a, cfg.b_pred_long_lo, al, sp_lo, sp_hi, cp_lo, cp_hi, a_end);
            if cfg.short_depth == 3 {
                big_m -= prune(b, cfg.b_pred_lo, al, sp_lo, sp_hi, cp_lo, cp_hi, b_end);
            } else {
                big_m -= captrim(b, al, sp_lo, sp_hi, cp_lo, cp_hi, b_end);
            }
        }
        let norm_lo = sqd(S + muld(al, al));
        let norm_fac = squ(S + mulu(al, al));
        let al_s_lo = muld(al, sp_lo);
        let al_s_hi = mulu(al, sp_hi);
        for (i, &(px, py, _e_old, _x, _y)) in fan.rays.iter().enumerate() {
            let x_sc = mulu(px.abs(), norm_fac);
            let e_hi = crate::tpk::norm2_hi(x_sc, py);
            let e_lo = crate::tpk::norm2_hi(muld(px.abs(), norm_lo), py) - 1;
            let ua_y_lo = (if px >= 0 {
                muld(px, al_s_lo)
            } else {
                muld(px, al_s_hi)
            }) + (if py >= 0 {
                muld(py, cp_lo)
            } else {
                muld(py, cp_hi)
            });
            let ua_y_hi = (if px >= 0 {
                mulu(px, al_s_hi)
            } else {
                mulu(px, al_s_lo)
            }) + (if py >= 0 {
                mulu(py, cp_hi)
            } else {
                mulu(py, cp_lo)
            });
            let ub_y_lo = (if px >= 0 {
                muld(px, al_s_lo)
            } else {
                muld(px, al_s_hi)
            }) + (if -py >= 0 {
                muld(-py, cp_lo)
            } else {
                muld(-py, cp_hi)
            });
            let ub_y_hi = (if px >= 0 {
                mulu(px, al_s_hi)
            } else {
                mulu(px, al_s_lo)
            }) + (if -py >= 0 {
                mulu(-py, cp_hi)
            } else {
                mulu(-py, cp_lo)
            });
            let ua_lo = a.arc.low(px, ua_y_lo).min(a.arc.low(px, ua_y_hi));
            let ua_hi = a.arc.up(px, ua_y_lo).max(a.arc.up(px, ua_y_hi));
            let ub_lo = b.arc.low(px, ub_y_lo).min(b.arc.low(px, ub_y_hi));
            let ub_hi = b.arc.up(px, ub_y_lo).max(b.arc.up(px, ub_y_hi));
            let h = early_c28_up(kap, px, e_lo, e_hi)
                .max(pivot_sup_pen(a, a_int.0, a_int.1, ua_lo, ua_hi, e_lo, e_hi))
                .max(pivot_sup_pen(b, b_int.0, b_int.1, ub_lo, ub_hi, e_lo, e_hi))
                .max(1);
            lams[i] = (S2 / h).min(cap_lam);
        }
        let mut big_n: i128 = 0;
        let mut prev: Option<(i128, i128)> = None;
        for (i, (&(_, _, _, x, _), &lam)) in fan.rays.iter().zip(lams.iter()).enumerate() {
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
        if strict_moment(big_n, big_m) {
            return Some(big_n - 8 * big_m);
        }
    }
    None
}

fn valid_chart(c: C28Config, hi: i128) -> bool {
    let reference = if c.short_depth == 2 {
        cfg_c28four_42(false)
    } else if c.name.starts_with("c28extra") {
        cfg_c28extra(false)
    } else {
        cfg_c28four_43(false)
    };
    hi <= BSCALE
        && c.u_s_lo == reference.u_s_lo
        && c.v_long_lo == reference.v_long_lo
        && c.kap_hi >= reference.kap_hi
        && c.b_pred_long_lo == reference.b_pred_long_lo
}

pub fn run_c28_cfg(
    cfg: &C28Config,
    n_threads: usize,
    max_nodes_per_shard: u64,
    expect_pass: bool,
) -> bool {
    if expect_pass {
        assert!(valid_chart(*cfg, BSCALE));
    }
    // A is stored as floor(0.61 S); verify the exact bound independently.
    // L3 transverse norm <= sqrt(1-v²). S2 norm <= (1+t)sqrt(1-t²)/2,
    // decreasing for t>1/2. These checks include the mutated cutoffs.
    let a_hi = cfg.a_pred_lo + 1;
    assert!(Arc::new(cfg.v_long_lo, S).shi < a_hi);
    if cfg.short_depth == 3 {
        let t = b_lo(cfg.u_s_lo);
        assert!(t > S / 2 && mulu(div_ceil_i128(S + t, 2), Arc::new(t, S).shi) < a_hi);
    }
    let fan = Fan::new(if cfg.n_knots == 12 { 24 } else { 30 }, 16);
    let cube = Cube::new(3);
    let tilts: &[(i128, i128)] = &[
        (3, 100),
        (5, 100),
        (8, 100),
        (11, 100),
        (14, 100),
        (18, 100),
        (22, 100),
        (28, 100),
        (35, 100),
        (44, 100),
        (55, 100),
        (70, 100),
        (90, 100),
        (115, 100),
        (150, 100),
        (200, 100),
        (270, 100),
        (360, 100),
        (480, 100),
        (650, 100),
        (900, 100),
        (12, 1),
        (16, 1),
        (24, 1),
        (32, 1),
        (48, 1),
        (64, 1),
    ];
    let min_w = box_rat_hi(1, 10_000_000);
    let knots = make_a_knots(cfg.n_knots);
    let full_a = (S / 2, S);
    let root = [
        (-BSCALE, BSCALE),
        (-BSCALE, cfg.u_s_hi),
        (0, BSCALE),
        (0, BSCALE),
        (-BSCALE, BSCALE),
    ];

    run_5d(
        cfg.name,
        root,
        [3, 3, 5, 4, 1],
        512,
        max_nodes_per_shard,
        min_w,
        n_threads,
        expect_pass,
        |b| {
            let ul0 = b_lo(b[0].0).max(-S);
            let ul1 = b_hi(b[0].1).min(S);
            let us0 = b_lo(b[1].0).max(-S);
            let us1 = b_hi(b[1].1).min(S);
            let rl_p0 = b_lo(b[2].0).max(0);
            let rl_p1 = b_hi(b[2].1).min(S);
            let rs_p0 = b_lo(b[3].0).max(0);
            let rs_p1 = b_hi(b[3].1).min(S);
            let g0 = b_lo(b[4].0).max(-S);
            let g1 = b_hi(b[4].1).min(S);

            let arc_l = Arc::new(ul0, ul1);
            let arc_s = Arc::new(us0, us1);

            // Long pivot L_4 (suffix order j = 4) with sound signed endpoints for negative u_4^L
            // A single parametrisation on the entire closed tree.
            let (rl0, rl1) = (rl_p0, rl_p1);
            let rl_cap = pred_radius_up(2, cfg.v_long_lo, ul0, ul1, arc_l.shi).min(g_up(4, ul1));
            if rl0 > rl_cap {
                return Some((0, None));
            }
            let pl = Pivot {
                arc: arc_l,
                rlo: rl0,
                rhi: rl1.min(rl_cap),
                j: 4,
            };

            // Short pivot S_2 (j = 4) or S_3 (j = 3)
            let (rs0, rs1, js) = if cfg.short_depth == 2 {
                let r0 = muld(rs_p0, div_floor_i128((S + us0).max(0), 2));
                let r1 = mulu(rs_p1, div_ceil_i128((S + us1).max(0), 2)).min(S);
                (r0, r1, 4u32)
            } else {
                let rs_cap = pred_radius_up(1, b_lo(cfg.u_s_lo), us0, us1, arc_s.shi);
                if rs_p0 > rs_cap {
                    return Some((0, None));
                }
                (rs_p0, rs_p1.min(rs_cap), 3u32)
            };
            let ps = Pivot {
                arc: arc_s,
                rlo: rs0,
                rhi: rs1,
                j: js,
            };

            // Only axial support cut: at least one pivot satisfies 3 r G_j(-u) >= 1
            if 3 * pl.sup(pl.arc.up(-S, 0), S) < S && 3 * ps.sup(ps.arc.up(-S, 0), S) < S {
                return Some((0, None));
            }

            // Adaptive alphas per c28four.md: (1+g0)*5/11 + 0.083, 0.26, plus [0.28, 0.42, 0.56]
            let al_adapt = mul_div_floor_i128(S + g0, 5, 11) + rat_lo(83, 1000);
            let alphas = [
                al_adapt.max(rat_lo(5, 100)),
                rat_lo(26, 100),
                rat_lo(28, 100),
                rat_lo(42, 100),
                rat_lo(56, 100),
                0,
                rat_lo(7, 100),
                rat_lo(15, 100),
                rat_lo(35, 100),
                rat_lo(70, 100),
                rat_lo(90, 100),
                S,
                rat_lo(125, 100),
            ];

            if !cfg.planes_only {
                // Fast check on full a = [0.5, 1] first
                if let Some(g) = inclined_c28(
                    &pl, &ps, full_a, full_a, g0, g1, cfg.kap_hi, cfg, &alphas, &fan,
                ) {
                    return Some((1, Some(g)));
                }
                if volume_c28(&pl, &ps, full_a, full_a, g0, g1, cfg.kap_hi, &cube) {
                    return Some((2, None));
                }
            }
            if let Some(g) = meridian_c28(
                &pl,
                4,
                cfg.b_pred_long_lo,
                cfg.a_pred_lo,
                &ps,
                full_a,
                full_a,
                g0,
                g1,
                cfg.kap_hi,
                &fan,
                tilts,
            ) {
                return Some((3, Some(g)));
            }
            if let Some(g) = meridian_c28(
                &ps,
                cfg.short_depth,
                cfg.b_pred_lo,
                cfg.a_pred_lo,
                &pl,
                full_a,
                full_a,
                g0,
                g1,
                cfg.kap_hi,
                &fan,
                tilts,
            ) {
                return Some((3, Some(g)));
            }

            // Full joint penultimate-turn interval partition on L_4's a-knot (with full a on S)
            let mut best_gap: Option<i128> = None;
            let mut used_lab = 1usize;
            // Near a difficult leaf, refine only bins that actually failed.
            // Every successful parent requires both closed children.
            let levels = if ul1 - ul0 < S / 256 && us1 - us0 < S / 256 {
                3
            } else {
                0
            };
            let mut pending = [((0i128, 0i128), 0usize); 20];
            let mut count = knots.len();
            for (slot, &ak) in pending.iter_mut().zip(&knots) {
                *slot = (ak, 0);
            }
            while count > 0 {
                count -= 1;
                let (ak, depth) = pending[count];
                let mut closed = false;
                if !cfg.planes_only {
                    if let Some(g) =
                        inclined_c28(&pl, &ps, ak, full_a, g0, g1, cfg.kap_hi, cfg, &alphas, &fan)
                    {
                        best_gap = Some(match best_gap {
                            None => g,
                            Some(p) => p.min(g),
                        });
                        used_lab = 1;
                        continue;
                    } else if volume_c28(&pl, &ps, ak, full_a, g0, g1, cfg.kap_hi, &cube) {
                        used_lab = 2;
                        continue;
                    }
                }
                if let Some(g) = meridian_c28(
                    &pl,
                    4,
                    cfg.b_pred_long_lo,
                    cfg.a_pred_lo,
                    &ps,
                    ak,
                    full_a,
                    g0,
                    g1,
                    cfg.kap_hi,
                    &fan,
                    tilts,
                ) {
                    best_gap = Some(match best_gap {
                        None => g,
                        Some(p) => p.min(g),
                    });
                    used_lab = 3;
                    closed = true;
                } else if let Some(g) = meridian_c28(
                    &ps,
                    cfg.short_depth,
                    cfg.b_pred_lo,
                    cfg.a_pred_lo,
                    &pl,
                    full_a,
                    ak,
                    g0,
                    g1,
                    cfg.kap_hi,
                    &fan,
                    tilts,
                ) {
                    best_gap = Some(match best_gap {
                        None => g,
                        Some(p) => p.min(g),
                    });
                    used_lab = 3;
                    closed = true;
                }
                if !closed {
                    if depth >= levels {
                        return None;
                    }
                    let mid = div_floor_i128(ak.0 + ak.1, 2);
                    assert!(ak.0 < mid && mid < ak.1);
                    pending[count] = ((ak.0, mid), depth + 1);
                    pending[count + 1] = ((mid, ak.1), depth + 1);
                    count += 2;
                }
            }
            Some((used_lab, best_gap))
        },
    )
}

pub fn run_c28four_all(n_threads: usize) -> bool {
    let mut ok = true;
    ok &= run_c28_cfg(&cfg_c28four_42(false), n_threads, 500_000, true);
    ok &= run_c28_cfg(&cfg_c28four_42(true), n_threads, 1_000_000, true);
    ok &= run_c28_cfg(&cfg_c28four_43(false), n_threads, 500_000, true);
    ok &= run_c28_cfg(&cfg_c28four_43(true), n_threads, 500_000, true);
    ok
}

pub fn run_c28extra_all(n_threads: usize) -> bool {
    let mut ok = true;
    ok &= run_c28_cfg(&cfg_c28extra(false), n_threads, 2_000_000, true);
    ok &= run_c28_cfg(&cfg_c28extra(true), n_threads, 2_000_000, true);
    ok
}

pub fn run_c28_ctl() -> bool {
    let mut ok = true;
    // Pinned chart and comparison controls. These reject invalid inputs
    // before any numerical search, separately from the three search controls.
    let mut bad = cfg_c28four_43(false);
    assert!(valid_chart(bad, BSCALE));
    bad.u_s_lo = box_rat_lo(90, 100);
    assert!(!valid_chart(bad, BSCALE));
    bad = cfg_c28four_43(false);
    bad.kap_hi = S;
    assert!(!valid_chart(bad, BSCALE));
    bad = cfg_c28four_42(false);
    bad.v_long_lo = rat_lo(80, 100);
    assert!(!valid_chart(bad, BSCALE));
    bad = cfg_c28four_42(false);
    bad.b_pred_long_lo = div_floor_i128(bad.b_pred_long_lo, 2);
    assert!(!valid_chart(bad, BSCALE));
    assert!(!valid_chart(cfg_c28four_42(false), box_rat_hi(12, 10)));
    assert!(!strict_moment(8 * S, S));
    println!("c28 chart controls W90 kappa1 CUT80 half-B domain and equality rejected");
    let mut dropped = cfg_c28four_42(false);
    dropped.name = "c28four_ctl_plain_only";
    dropped.planes_only = true;
    ok &= run_c28_cfg(&dropped, 1, 50_000, false);
    // Control 1: tighten u_3^L cutoff from 0.86 -> 0.84 (must fail)
    let mut c1 = cfg_c28four_42(false);
    c1.name = "c28four_ctl_v84";
    c1.b_pred_long_lo = rat_lo(1548, 1000);
    c1.v_long_lo = rat_lo(84, 100);
    c1.v_long_hi = rat_hi(84, 100);
    ok &= run_c28_cfg(&c1, 1, 50_000, false);

    // Control 2: tighten W from 0.7926 -> 0.78 in 4+3 (must fail)
    let mut c2 = cfg_c28four_43(false);
    c2.name = "c28four_ctl_W78";
    c2.b_pred_lo = rat_lo(1246, 1000);
    c2.u_s_lo = box_rat_lo(78, 100);
    ok &= run_c28_cfg(&c2, 1, 50_000, false);
    ok
}

fn strict_moment(n: i128, m: i128) -> bool {
    n > 8 * m
}

pub fn selftest_c28() -> bool {
    for j in [3, 4] {
        for (a, b) in make_a_knots(16) {
            assert_eq!(pen_turn_sup_up(j, a, b, S, S), S);
            for i in -16..16 {
                let z = i * (S / 16);
                let hi = pen_turn_sup_up(j, a, b, z, z + S / 16);
                assert!(hi >= g_up(j - 2, z + S / 16));
            }
        }
    }
    assert_eq!(div_ceil_i128(S + 1, 2), S / 2 + 1);
    assert_eq!(div_floor_i128(S - 1, 2), S / 2 - 1);
    true
}
