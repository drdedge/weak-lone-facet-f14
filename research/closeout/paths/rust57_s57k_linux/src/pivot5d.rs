//! Clean-room exact i128/U256 5D two-pivot cover engine for:
//!   - `e28high` Sub-part B (all 10 pivot/failure boxes + `e28low` case 1 `A2 L, B2 L`)
//!   - `l26azwide` (`L_2` and `L_3` pivots, `s >= 0.5`)
//!   - `l26short` Sub-part A (`caps85`: `d_3^S >= 0.85`; `less`: `s >= 0.5`)
//!
//! Strict outward rounding at `S = 2^40`, box endpoints at `BSCALE = 2^48`,
//! zero floating point in any deciding comparison, exact tree invariant asserted.

use crate::tpk::{
    b_hi, b_lo, box_rat_hi, box_rat_lo, cut_lower, divd, divu, early_up, gam_dot_up, make_pivot_j,
    muld, mulu, rat_hi, rat_lo, run_5d, squ, volume_test, Cube, Fan, Pivot, S, S2,
};
use crate::u256::{div_ceil_i128, isqrt_u128, mul_div_ceil_i128, mul_div_floor_i128, BSCALE, U256};

/// Exact predecessor triangle cut in `own`'s meridian plane for depth 2 (`u` may be negative!)
/// or depth >= 3 (`b_cot_lo` = lower bound of `cot(alpha_pred)`, e.g. `1.333333` for `u_pred >= 0.8`).
#[inline]
fn own_pred_cut_lo(own: &Pivot, depth: u32, b_cot_lo: i128, tn: i128, td: i128) -> i128 {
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
        divu(w_hi + d_hi, 2 * r_lo)
    } else {
        let u_div_r_hi = if u_hi >= 0 {
            divu(u_hi, r_lo)
        } else {
            divu(u_hi, r_hi)
        };
        let one_minus_lo = (S - u_div_r_hi).max(0);
        divu(w_hi, r_lo) - muld(one_minus_lo, b_cot_lo)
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

/// Exact `c22low.md` two-sided opposite-side first-pole cut for `depth == 2`, `g1 < 0`, `u >= 0`.
fn c22_opp_cut_lo(oth: &Pivot, g_lo: i128, g_hi: i128, tn: i128, td: i128) -> i128 {
    let arc = &oth.arc;
    if g_lo <= 0 || g_hi < g_lo || arc.c0 < 0 || oth.rlo <= arc.c1 || arc.slo <= 0 {
        return 0;
    }
    let u_lo = arc.c0;
    let u_hi = arc.c1;
    let w_lo = arc.slo;
    let w_hi = arc.shi;
    let r_lo = oth.rlo;
    let r_hi = oth.rhi;
    let t_lo = (2 * r_lo - u_hi).max(0);
    let delta_hi = squ((S - muld(t_lo, t_lo)).max(0));
    let gw_lo = muld(g_lo, w_lo);
    let den_y = gw_lo - delta_hi;
    if den_y <= 0 {
        return 0;
    }
    let y_hi = divu(2 * (r_hi - u_lo), den_y);
    let h2_lo = divd(divd(S, r_hi) - u_hi, mulu(g_hi, w_hi).max(1));
    if y_hi >= h2_lo {
        return 0;
    }
    let w2_d2_lo = 4 * muld(r_lo, r_lo - u_hi);
    if w2_d2_lo <= 0 {
        return 0;
    }
    let num = mulu(delta_hi, squ((S - muld(g_lo, g_lo)).max(0)));
    let den = muld(g_lo, crate::tpk::sqd(w2_d2_lo));
    if den <= 0 {
        return 0;
    }
    let eta_hi = divu(num, den);
    if eta_hi >= S {
        return 0;
    }
    let mut x0_hi = divu(u_hi + eta_hi, muld(r_lo, S + muld(u_lo, eta_hi)).max(1));
    let den_x = muld(r_lo, gw_lo + mul_div_floor_i128(tn, u_lo, td));
    if den_x <= 0 {
        return 0;
    }
    let x_opp = mul_div_ceil_i128(tn, S2, td * den_x);
    if x_opp > x0_hi {
        x0_hi = x_opp;
    }
    if x0_hi >= S {
        return 0;
    }
    let h2_x0_hi = divu((divu(S, r_lo) - muld(u_lo, x0_hi)).max(0), gw_lo);
    let h2_hi = divu((divu(S, r_lo) - u_lo).max(0), gw_lo);
    let a_v = x0_hi - mul_div_ceil_i128(tn, h2_x0_hi, td);
    let b_v = S - mul_div_ceil_i128(tn, h2_hi, td);
    let c_v = S - mul_div_ceil_i128(tn, y_hi, td);
    if a_v < 0 || b_v < 0 || c_v < 0 {
        return 0;
    }
    let sum_sq = muld(a_v, a_v)
        + muld(b_v, b_v)
        + muld(c_v, c_v)
        + muld(a_v, b_v)
        + muld(b_v, c_v)
        + muld(c_v, a_v);
    muld(muld(S - x0_hi, h2_lo - y_hi), sum_sq)
}

/// Meridian test `N > 8M` with optional own predecessor cut and opposite-side cut.
#[allow(clippy::too_many_arguments)]
fn meridian_test_s57(
    own: &Pivot,
    own_depth: u32,
    oth: &Pivot,
    oth_depth: u32,
    g0: i128,
    g1: i128,
    kap: i128,
    fan: &Fan,
    tilts: &[(i128, i128)],
    lam_cap: i128,
    use_pred: bool,
    b_cot_lo: i128,
    use_opp_cut: bool,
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
        if h > 128 * S {
            continue;
        }
        let t_num = U256::from_u128(tn as u128).shl(3 * 40);
        let t_den = U256::mul_u128_u128(own.rlo as u128, den as u128);
        if t_num.gt(t_den.mul(U256::from_u128((4096 * S) as u128))) {
            continue;
        }
        let big_t = t_num.div_ceil(t_den).to_u128_checked() as i128;
        let one_th = S + mul_div_ceil_i128(tn, h, td);
        let h_t = h + div_ceil_i128(td * S, tn);
        let mut big_m = mulu(mulu(S + big_t, h_t), mulu(one_th, one_th));
        if use_opp_cut {
            let mut oc = cut_lower(oth, g1, tn, td);
            if oth_depth == 2 && g1 < 0 {
                oc = oc.max(c22_opp_cut_lo(oth, -g1, -g0, tn, td));
            }
            big_m -= oc;
        }
        if use_pred {
            big_m -= own_pred_cut_lo(own, own_depth, b_cot_lo, tn, td);
        }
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
        if excludes(big_n, big_m) {
            return Some(big_n - 8 * big_m);
        }
    }
    None
}

/// Exact upper bound on `L_3` radius for `d <= 0.21` (`l26azwide.md` / `l26short`):
/// `r_3 <= ((1 + u_*)/2) * (u_* d + v_* sqrt(1 - d^2))_+`, `u_* = 4/sqrt(41)`, `v_* = 5/sqrt(41)`.
#[inline]
pub fn l3_turn_r_hi(u_lo: i128, u_hi: i128, w_hi: i128) -> i128 {
    let rt41_lo = isqrt_u128(41u128 * (S2 as u128)) as i128;
    let rt41_hi = rt41_lo + 1;
    let u_s_lo = divd(4 * S, rt41_hi);
    let u_s_hi = divu(4 * S, rt41_lo);
    let v_s_hi = divu(5 * S, rt41_lo);
    let pre_hi = div_ceil_i128(S + u_s_hi, 2);
    let dot_hi = (if u_hi >= 0 {
        mulu(u_s_hi, u_hi)
    } else {
        mulu(u_s_lo, u_hi)
    }) + mulu(v_s_hi, w_hi);
    let _ = u_lo;
    mulu(pre_hi, dot_hi.max(0))
}

/// Predecessor bound for pivot `>= 3` with `u < 0.8` (`e28high`): `r <= 0.8 u + 0.6 sqrt(1 - u^2)`.
#[inline]
fn pred80_r_hi(u_hi: i128, w_hi: i128) -> i128 {
    let c80_lo = rat_lo(8, 10);
    let c80_hi = rat_hi(8, 10);
    let s80_hi = rat_hi(6, 10);
    let du = if u_hi >= 0 {
        mulu(c80_hi, u_hi)
    } else {
        mulu(c80_lo, u_hi)
    };
    (du + mulu(s80_hi, w_hi)).max(0)
}

/// Run a single `e28high` 5D pivot/failure case.
#[allow(clippy::too_many_arguments)]
fn run_e28high_case(
    name: &str,
    d_a: u32,
    d_b: u32,
    u_a_range: (i128, i128),
    a_a_range: (i128, i128),
    u_b_range: (i128, i128),
    a_b_range: (i128, i128),
    kap_hi: i128,
    min_shards: usize,
    max_nodes_per_shard: u64,
    n_threads: usize,
    expect_pass: bool,
) -> bool {
    let fan = Fan::new(24, 40);
    let tilts: &[(i128, i128)] = &[
        // v1 meridian slopes first, then interleaved boundary candidates.
        (25, 100),
        (19, 100),
        (31, 100),
        (12, 100),
        (37, 100),
        (6, 100),
        (44, 100),
        (53, 100),
        (65, 100),
        (3, 100),
        (15, 1000),
        (4, 100),
        (5, 100),
        (7, 100),
        (8, 100),
        (11, 100),
        (14, 100),
        (18, 100),
        (22, 100),
        (28, 100),
        (35, 100),
        (40, 100),
        (55, 100),
        (70, 100),
        (90, 100),
        (115, 100),
        (150, 100),
        (200, 100),
        (270, 100),
        (360, 100),
        (480, 100),
        (620, 100),
        (850, 100),
        (9, 100),
        (10, 100),
        (13, 100),
        (15, 100),
        (16, 100),
        (17, 100),
        (20, 100),
        (21, 100),
        (23, 100),
        (24, 100),
        (26, 100),
        (27, 100),
        (29, 100),
        (30, 100),
        (32, 100),
        (33, 100),
        (34, 100),
        (36, 100),
        (38, 100),
        (39, 100),
        (42, 100),
        (47, 100),
        (50, 100),
        (60, 100),
    ];
    let b_cot_lo = rat_lo(1333333, 1_000_000);
    let c80_lo = rat_lo(8, 10);
    let min_w = box_rat_hi(1, 10_000_000);
    let root = [
        u_a_range,
        a_a_range,
        u_b_range,
        a_b_range,
        (-BSCALE, BSCALE),
    ];
    run_5d(
        name,
        root,
        [4, 5, 4, 5, 2],
        min_shards,
        max_nodes_per_shard,
        min_w,
        n_threads,
        expect_pass,
        |b| {
            let ua0 = b_lo(b[0].0).max(-S);
            let ua1 = b_hi(b[0].1).min(S);
            let aa0 = b_lo(b[1].0).max(0);
            let aa1 = b_hi(b[1].1).min(S);
            let ub0 = b_lo(b[2].0).max(-S);
            let ub1 = b_hi(b[2].1).min(S);
            let ab0 = b_lo(b[3].0).max(0);
            let ab1 = b_hi(b[3].1).min(S);
            let g0 = b_lo(b[4].0).max(-S);
            let g1 = b_hi(b[4].1).min(S);

            let pa = make_pivot_j(ua0, ua1, aa0, aa1, d_a, 7);
            let pb = make_pivot_j(ub0, ub1, ab0, ab1, d_b, 5);

            // Non-moment cut 1: Long axial support `3 * r_{Ai} * G_{8-i}(-u_{Ai}) >= 1`
            if 3 * pa.sup(pa.arc.up(-S, 0), S) < S {
                return Some((0, None));
            }
            // Non-moment cut 2: Predecessor bound for pivot >= 3 with u < 0.8
            if d_a >= 3 && ua1 < c80_lo && pa.rlo > pred80_r_hi(ua1, pa.arc.shi) {
                return Some((0, None));
            }
            if d_b >= 3 && ub1 < c80_lo && pb.rlo > pred80_r_hi(ub1, pb.arc.shi) {
                return Some((0, None));
            }
            // Fourth-pivot analytic cut (when a_A4 <= 0.78 and u_A4 >= 0.8)
            if d_a == 4 && aa1 < rat_lo(78, 100) && ua0 > rat_hi(8, 10) {
                return Some((0, None));
            }
            // Meridian test on A
            if let Some(g) = meridian_test_s57(
                &pa, d_a, &pb, d_b, g0, g1, kap_hi, &fan, tilts, 8, true, b_cot_lo, true,
            ) {
                return Some((1, Some(g)));
            }
            // Meridian test on B
            if let Some(g) = meridian_test_s57(
                &pb, d_b, &pa, d_a, g0, g1, kap_hi, &fan, tilts, 8, true, b_cot_lo, true,
            ) {
                return Some((2, Some(g)));
            }
            None
        },
    )
}

/// All `e28high` Sub-part B cases (10 pivot/failure boxes + `e28low` case 1 `A2 L, B2 L`).
pub fn run_e28high_all(n_threads: usize) -> bool {
    let mut ok = true;
    // Sub-part A (first crossings when u_A2, u_A3 >= 0.8)
    ok &= crate::meridian::run_first_cross_angle(&crate::meridian::spec_e28high_short_cos(), true);
    ok &= crate::meridian::run_first_cross_circle(&crate::meridian::spec_e28high_short_cos(), true);
    ok &=
        crate::meridian::run_first_cross_angle(&crate::meridian::spec_e28high_short_ratio(), true);
    ok &=
        crate::meridian::run_first_cross_circle(&crate::meridian::spec_e28high_short_ratio(), true);

    let kap_1 = S;
    let kap_2 = rat_hi(1125, 1000);
    let kap_3 = rat_hi(117, 100);

    let ua_good = (box_rat_lo(1, 10), box_rat_hi(8, 10));
    let aa_good = (box_rat_lo(78, 100), BSCALE);
    let ub_good = (box_rat_lo(8, 100), box_rat_hi(8, 10));
    let ua_low = (box_rat_lo(-334, 1000), box_rat_hi(80, 100));
    let ua_cos = (box_rat_lo(-334, 1000), box_rat_hi(10, 100));
    let ub_all = (box_rat_lo(-20, 1000), BSCALE);
    let ub_low = (box_rat_lo(-20, 1000), box_rat_hi(80, 100));
    let ub_cos = (box_rat_lo(-20, 1000), box_rat_hi(8, 100));
    let u_full = (-BSCALE, BSCALE);
    let u_lt80 = (-BSCALE, box_rat_hi(80, 100));

    let aa_all = (box_rat_lo(67, 100), BSCALE);
    let aa_fail = (box_rat_lo(67, 100), box_rat_hi(78, 100));
    let ab_all = (box_rat_lo(77, 100), BSCALE);
    let ab_fail = (box_rat_lo(77, 100), box_rat_hi(78, 100));

    // Case 1: e28low (A2 L, B2 L)
    ok &= run_e28high_case(
        "e28low_A2B2_acos",
        2,
        2,
        ua_cos,
        aa_all,
        ub_low,
        ab_all,
        kap_1,
        128,
        1_500_000,
        n_threads,
        true,
    );
    ok &= run_e28high_case(
        "e28low_A2B2_bcos",
        2,
        2,
        ua_good,
        aa_all,
        ub_cos,
        ab_all,
        kap_1,
        1024,
        20_000_000,
        n_threads,
        true,
    );
    ok &= run_e28high_case(
        "e28low_A2B2_arat",
        2,
        2,
        ua_good,
        aa_fail,
        ub_good,
        ab_all,
        kap_1,
        128,
        2_000_000,
        n_threads,
        true,
    );
    ok &= run_e28high_case(
        "e28low_A2B2_brat",
        2,
        2,
        ua_good,
        aa_good,
        ub_good,
        ab_fail,
        kap_1,
        1024,
        20_000_000,
        n_threads,
        true,
    );

    // Case 2: (A2, B3)
    ok &= run_e28high_case(
        "e28high_A2B3_acos",
        2,
        3,
        ua_cos,
        aa_all,
        u_full,
        ab_all,
        kap_2,
        64,
        500_000,
        n_threads,
        true,
    );
    ok &= run_e28high_case(
        "e28high_A2B3_arat",
        2,
        3,
        ua_low,
        aa_fail,
        u_full,
        ab_all,
        kap_2,
        64,
        500_000,
        n_threads,
        true,
    );
    ok &= run_e28high_case(
        "e28high_A2B3_brat",
        2,
        3,
        ua_good,
        aa_good,
        u_full,
        ab_fail,
        kap_2,
        2048,
        24_000_000,
        n_threads,
        true,
    );

    // Case 3a: (A3, B2)
    ok &= run_e28high_case(
        "e28high_A3B2_bcos",
        3,
        2,
        u_lt80,
        aa_all,
        ub_cos,
        ab_all,
        kap_2,
        64,
        500_000,
        n_threads,
        true,
    );
    ok &= run_e28high_case(
        "e28high_A3B2_brat",
        3,
        2,
        u_lt80,
        aa_all,
        ub_all,
        ab_fail,
        kap_2,
        128,
        1_000_000,
        n_threads,
        true,
    );
    ok &= run_e28high_case(
        "e28high_A3B2_arat",
        3,
        2,
        u_lt80,
        aa_fail,
        ub_low,
        ab_all,
        kap_2,
        256,
        2_000_000,
        n_threads,
        true,
    );

    // Case 3b: (A3, B3)
    ok &= run_e28high_case(
        "e28high_A3B3_arat",
        3,
        3,
        u_lt80,
        aa_fail,
        u_full,
        ab_all,
        kap_2,
        64,
        500_000,
        n_threads,
        true,
    );
    ok &= run_e28high_case(
        "e28high_A3B3_brat",
        3,
        3,
        u_lt80,
        aa_good,
        u_full,
        ab_fail,
        kap_2,
        64,
        500_000,
        n_threads,
        true,
    );

    // For u >= .8 the product G4(u) G4(-u) decreases:
    // both sqrt(1-u^2) and sqrt(1+sqrt(1-u^2)) decrease.
    let g4_product = mulu(
        crate::tpk::g_hi_box(4, rat_hi(8, 10)),
        crate::tpk::g_hi_box(4, rat_hi(-8, 10)),
    );
    assert!(3 * mulu(rat_hi(78, 100), g4_product) < S);
    // Case 4: (A4, B3) and (A4, B2)
    ok &= run_e28high_case(
        "e28high_A4B3_arat",
        4,
        3,
        u_lt80,
        aa_fail,
        u_full,
        ab_all,
        kap_3,
        64,
        500_000,
        n_threads,
        true,
    );
    ok &= run_e28high_case(
        "e28high_A4B2_arat",
        4,
        2,
        u_lt80,
        aa_fail,
        ub_low,
        ab_all,
        kap_3,
        128,
        1_000_000,
        n_threads,
        true,
    );

    ok
}

pub fn run_e28high_ctl() -> bool {
    let mut ok = true;
    let kap_2 = rat_hi(1125, 1000);
    assert!(!excludes(8 * S, S) && excludes(8 * S + 1, S));
    let ua_push = (box_rat_lo(-334, 1000), box_rat_hi(15, 100)); // push u_A2 0.10 -> 0.15
    let ub_push = (box_rat_lo(-20, 1000), box_rat_hi(12, 100)); // push u_B2 0.08 -> 0.12
    let aa_all = (box_rat_lo(67, 100), BSCALE);
    let ab_all = (box_rat_lo(77, 100), BSCALE);
    let aa_push = (box_rat_lo(67, 100), box_rat_hi(85, 100)); // push a 0.78 -> 0.85
    let u_lt80 = (-BSCALE, box_rat_hi(80, 100));
    ok &= run_e28high_case(
        "e28high_ctl_uA2",
        2,
        3,
        ua_push,
        aa_all,
        (-BSCALE, BSCALE),
        ab_all,
        kap_2,
        1,
        50_000,
        1,
        false,
    );
    ok &= run_e28high_case(
        "e28high_ctl_uB2",
        3,
        2,
        u_lt80,
        aa_all,
        ub_push,
        ab_all,
        kap_2,
        1,
        50_000,
        1,
        false,
    );
    ok &= run_e28high_case(
        "e28high_ctl_a85",
        3,
        3,
        u_lt80,
        aa_push,
        (-BSCALE, BSCALE),
        ab_all,
        kap_2,
        1,
        50_000,
        1,
        false,
    );
    ok
}

/// Shared 5D runner for `l26azwide` and `l26short` Sub-part A (`caps85` + `less`).
#[allow(clippy::too_many_arguments)]
fn run_align5d_case(
    name: &str,
    d_s: u32,
    d_l: u32,
    u_s_range: (i128, i128),
    u_l_range: (i128, i128),
    g_range: (i128, i128),
    kap_hi: i128,
    use_l3_turn: bool,
    min_shards: usize,
    max_nodes_per_shard: u64,
    n_threads: usize,
    expect_pass: bool,
) -> bool {
    if d_l == 3 && kap_hi < rat_hi(1301, 1000) {
        return false;
    }
    let fan = Fan::new(24, 40);
    let cube = Cube::new(3);
    let b_s3_cot_lo = rat_lo(1333333, 1_000_000);
    let b_l3_cot_lo = rat_lo(8, 10);
    let tilts: &[(i128, i128)] = &[
        (15, 1000),
        (3, 100),
        (5, 100),
        (6, 100),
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
        (620, 100),
        (850, 100),
    ];
    let a_s_range = (box_rat_lo(77, 100), BSCALE);
    let a_l_range = (box_rat_lo(67, 100), BSCALE);
    let c21_hi = rat_lo(21, 100);
    let min_w = box_rat_hi(1, 10_000_000);
    let root = [u_s_range, a_s_range, u_l_range, a_l_range, g_range];
    run_5d(
        name,
        root,
        [3, 3, 3, 3, 2],
        min_shards,
        max_nodes_per_shard,
        min_w,
        n_threads,
        expect_pass,
        |b| {
            let us0 = b_lo(b[0].0).max(-S);
            let us1 = b_hi(b[0].1).min(S);
            let as0 = b_lo(b[1].0).max(0);
            let as1 = b_hi(b[1].1).min(S);
            let ul0 = b_lo(b[2].0).max(-S);
            let ul1 = b_hi(b[2].1).min(S);
            let al0 = b_lo(b[3].0).max(0);
            let al1 = b_hi(b[3].1).min(S);
            let g0 = b_lo(b[4].0).max(-S);
            let g1 = b_hi(b[4].1).min(S);

            let ps = make_pivot_j(us0, us1, as0, as1, d_s, 5);
            let pl = make_pivot_j(ul0, ul1, al0, al1, d_l, 7);

            // Optional L_3 turn radius cut for d <= 0.21
            if use_l3_turn
                && d_l == 3
                && ul1 <= c21_hi
                && pl.rlo > l3_turn_r_hi(ul0, ul1, pl.arc.shi)
            {
                return Some((0, None));
            }
            // Optional axial support cut: max support toward -e >= 1/3
            if 3 * ps.sup(ps.arc.up(-S, 0), S) < S && 3 * pl.sup(pl.arc.up(-S, 0), S) < S {
                return Some((0, None));
            }
            // 3D volume moment test
            if volume_test(&ps, &pl, g0, g1, kap_hi, &cube, 8) {
                return Some((1, None));
            }
            // Two 2D meridian section families (enable predecessor cut only for d_s==3 / d_l==3 where preconditions hold)
            let use_pred_s = d_s == 3;
            let use_pred_l = d_l == 3 && use_l3_turn;
            if let Some(g) = meridian_test_s57(
                &ps,
                d_s,
                &pl,
                d_l,
                g0,
                g1,
                kap_hi,
                &fan,
                tilts,
                8,
                use_pred_s,
                b_s3_cot_lo,
                true,
            ) {
                return Some((2, Some(g)));
            }
            if let Some(g) = meridian_test_s57(
                &pl,
                d_l,
                &ps,
                d_s,
                g0,
                g1,
                kap_hi,
                &fan,
                tilts,
                8,
                use_pred_l,
                b_l3_cot_lo,
                true,
            ) {
                return Some((3, Some(g)));
            }
            None
        },
    )
}

pub fn run_l26azwide_all(n_threads: usize) -> bool {
    let mut ok = true;
    let u_s = (box_rat_lo(-20, 1000), box_rat_hi(802, 1000));
    let u_l2 = (box_rat_lo(79, 1000), box_rat_hi(625, 1000));
    let u_l3 = (box_rat_lo(-400, 1000), box_rat_hi(863, 1000));
    let g_r = (box_rat_lo(-5, 10), BSCALE);
    let kap_l2 = S;
    let kap_l3 = rat_hi(1301, 1000);
    ok &= run_align5d_case(
        "l26azwide_L2",
        2,
        2,
        u_s,
        u_l2,
        g_r,
        kap_l2,
        false,
        64,
        500_000,
        n_threads,
        true,
    );
    ok &= run_align5d_case(
        "l26azwide_L3",
        2,
        3,
        u_s,
        u_l3,
        g_r,
        kap_l3,
        true,
        64,
        500_000,
        n_threads,
        true,
    );
    ok
}

pub fn run_l26azwide_ctl() -> bool {
    let mut ok = true;
    let u_s = (box_rat_lo(-20, 1000), box_rat_hi(802, 1000));
    let u_l2 = (box_rat_lo(79, 1000), box_rat_hi(625, 1000));
    assert!(!run_align5d_case(
        "invalid_kappa",
        2,
        3,
        u_s,
        u_l2,
        (-BSCALE, BSCALE),
        S,
        true,
        1,
        1,
        1,
        true
    ));
    // Lower gamma from -0.5 -> -0.85 (must fail!)
    ok &= run_align5d_case(
        "l26azwide_ctl_gam",
        2,
        2,
        u_s,
        u_l2,
        (box_rat_lo(-85, 100), BSCALE),
        S,
        false,
        1,
        50_000,
        1,
        false,
    );
    ok
}

pub fn run_l26short_a_all(n_threads: usize) -> bool {
    let mut ok = true;
    let kap_s3 = rat_hi(1125, 1000);
    let kap_s3_l3 = rat_hi(1301, 1000);

    // Upper cutoff: d_3^S in [0.85, 1], gamma in [-1, 1]
    let u_s_cap = (box_rat_lo(85, 100), BSCALE);
    let u_l2_cap = (box_rat_lo(79, 1000), box_rat_hi(80, 100));
    let u_l3_cap = (box_rat_lo(-400, 1000), box_rat_hi(793, 1000));
    ok &= run_align5d_case(
        "l26short_caps85_L2",
        3,
        2,
        u_s_cap,
        u_l2_cap,
        (-BSCALE, BSCALE),
        kap_s3,
        false,
        128,
        1_000_000,
        n_threads,
        true,
    );
    ok &= run_align5d_case(
        "l26short_caps85_L3",
        3,
        3,
        u_s_cap,
        u_l3_cap,
        (-BSCALE, BSCALE),
        kap_s3_l3,
        true,
        128,
        1_000_000,
        n_threads,
        true,
    );

    // Large alignment: d_3^S in [-0.09, 0.85], gamma in [-0.5, 1]
    let u_s_less = (box_rat_lo(-90, 1000), box_rat_hi(85, 100));
    let u_l2_less = (box_rat_lo(79, 1000), box_rat_hi(625, 1000));
    let u_l3_less = (box_rat_lo(-400, 1000), box_rat_hi(793, 1000));
    let g_less = (box_rat_lo(-5, 10), BSCALE);
    ok &= run_align5d_case(
        "l26short_less_L2",
        3,
        2,
        u_s_less,
        u_l2_less,
        g_less,
        kap_s3,
        false,
        64,
        500_000,
        n_threads,
        true,
    );
    ok &= run_align5d_case(
        "l26short_less_L3",
        3,
        3,
        u_s_less,
        u_l3_less,
        g_less,
        kap_s3_l3,
        true,
        64,
        500_000,
        n_threads,
        true,
    );
    ok
}

pub fn run_l26short_a_ctl() -> bool {
    let mut ok = true;
    let kap_s3 = rat_hi(1125, 1000);
    // Push d_3^S upper cutoff from 0.85 -> 0.80 (must fail!)
    let u_s_bad = (box_rat_lo(80, 100), BSCALE);
    let u_l2_cap = (box_rat_lo(79, 1000), box_rat_hi(80, 100));
    ok &= run_align5d_case(
        "l26short_ctl_cap80",
        3,
        2,
        u_s_bad,
        u_l2_cap,
        (-BSCALE, BSCALE),
        kap_s3,
        false,
        1,
        50_000,
        1,
        false,
    );
    ok
}

/// Expose a quick exact unit check for `own_pred_cut_lo` and `l3_turn_r_hi`.
pub fn selftest_pivot5d() -> bool {
    let r_hi = l3_turn_r_hi(rat_lo(20, 100), rat_hi(21, 100), rat_hi(99, 100));
    assert!(r_hi > 0 && r_hi < S);
    let p = make_pivot_j(rat_lo(50, 100), rat_hi(51, 100), rat_lo(77, 100), S, 2, 5);
    let c = own_pred_cut_lo(&p, 2, 0, 20, 100);
    assert!(c >= 0);
    true
}

fn excludes(n: i128, m: i128) -> bool {
    n > 8 * m
}
