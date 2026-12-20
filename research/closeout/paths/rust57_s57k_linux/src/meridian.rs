//! Clean-room exact i128/U256 2D first-crossing meridian prover for:
//!   - `e28angle`: Tests 1, 2, 3 (angle + circle modes, predecessor triangle cut, T_8 branch)
//!   - `e28high` Sub-part A: short cosine (`u_B2 <= 0.08`) & short ratio (`a_Bj <= 0.78`)
//!
//! Strict outward rounding at `S = 2^40`, zero floats in any deciding comparison,
//! exact binary tree invariant `nodes + 1 == 2 * leaves` on every completed cover.

use crate::tpk::{
    acos_enc, c_n_angle_up, divd, divu, g_hi_box, g_up, muld, mulu, pi_enc, rat_hi, rat_lo,
    sin_cos_enc, squ, Arc, Fan, S, S2,
};
use crate::u256::{div_ceil_i128, mul_div_ceil_i128, mul_div_floor_i128, U256};
use std::time::Instant;

#[derive(Clone, Copy, Debug)]
pub enum BEnvelope {
    /// Test 1 / e28high short ratio: max(C_3(phi), rho_hi * C_6(phi))
    ShortRatio(i128),
    /// Test 2 / e28high short cosine: C_2(theta_0) * C_4((phi - theta_0)_+)
    ShortCos {
        theta0_lo: i128,
        theta0_hi: i128,
        c2_hi: i128,
        cos_t0_hi: i128,
    },
    /// Test 3: max(C_4(phi), rho_hi * C_8(phi))
    LongRatio(i128),
}

impl BEnvelope {
    pub fn eval_angle_up(&self, phi_lo: i128) -> i128 {
        match *self {
            BEnvelope::ShortRatio(rho_hi) => {
                c_n_angle_up(3, phi_lo).max(mulu(rho_hi, c_n_angle_up(6, phi_lo)))
            }
            BEnvelope::ShortCos {
                theta0_hi, c2_hi, ..
            } => {
                let d = (phi_lo - theta0_hi).max(0);
                mulu(c2_hi, c_n_angle_up(4, d))
            }
            BEnvelope::LongRatio(rho_hi) => {
                c_n_angle_up(4, phi_lo).max(mulu(rho_hi, c_n_angle_up(8, phi_lo)))
            }
        }
    }

    pub fn eval_cos_up(&self, cos_phi_hi: i128) -> i128 {
        match *self {
            BEnvelope::ShortRatio(rho_hi) => {
                g_up(3, cos_phi_hi).max(mulu(rho_hi, g_up(6, cos_phi_hi)))
            }
            BEnvelope::ShortCos {
                theta0_hi,
                c2_hi,
                cos_t0_hi,
                ..
            } => {
                if cos_phi_hi >= cos_t0_hi {
                    c2_hi
                } else {
                    let (phi_lo, _) = acos_enc(cos_phi_hi);
                    let d = (phi_lo - theta0_hi).max(0);
                    mulu(c2_hi, c_n_angle_up(4, d))
                }
            }
            BEnvelope::LongRatio(rho_hi) => {
                g_up(4, cos_phi_hi).max(mulu(rho_hi, g_up(8, cos_phi_hi)))
            }
        }
    }
}

#[derive(Clone, Copy, Debug)]
pub struct FirstCrossSpec {
    pub name: &'static str,
    pub arm_n: u32,         // length of crossing arm A (5 or 7)
    pub i_min: u32, // first allowed crossing step (2 for e28angle, 4 for e28high Sub-part A)
    pub i_max: u32, // last allowed crossing step (n - 2)
    pub alpha_lo: i128, // exact dyadic crossing angle, rounded down once at construction
    pub cos_alpha_hi: i128, // upper bound of cos(alpha)
    pub delta_hi: i128, // upper bound of tilt delta (0 for Tests 1/2, ~0.20 for Test 3)
    pub cos_delta_lo: i128, // lower bound of cos(delta)
    pub b_env: BEnvelope,
    pub drop_pred_cut: bool,
    pub perturb_rel_bps: i128, // 0 normally; >0 applies N*(1 - bps/10000), M*(1 + bps/10000)
}

/// Predecessor triangle subtraction lower bound for `12 int_T F_+^2`.
/// Strictly sound over `[u_lo, u_hi] x [r_lo, r_hi]` (including `u < 0` for `i == 2`!).
#[allow(clippy::too_many_arguments)]
pub fn pred_triangle_cut_lo(
    step: u32,
    u_lo: i128,
    u_hi: i128,
    w_lo: i128,
    w_hi: i128,
    r_lo: i128,
    r_hi: i128,
    alpha_lo: i128,
    tn: i128,
    td: i128,
) -> i128 {
    // Require r > u strictly everywhere on the closed box.
    if r_lo <= u_hi || r_lo <= 0 || w_lo <= 0 {
        return 0;
    }
    let y_hi = if step == 2 {
        // Y = (w + sqrt(1 - (2r - u)^2)) / (2r), valid also for u < 0!
        let two_r_minus_u_lo = 2 * r_lo - u_hi;
        let two_r_minus_u_hi = 2 * r_hi - u_lo;
        // Max of sqrt(1 - z^2) on [z_lo, z_hi]: 1 if straddles 0, else at min |z|
        let z_abs_lo = if two_r_minus_u_lo <= 0 && two_r_minus_u_hi >= 0 {
            0
        } else {
            two_r_minus_u_lo.abs().min(two_r_minus_u_hi.abs())
        };
        if z_abs_lo > S {
            return 0;
        }
        let d_hi = squ((S - muld(z_abs_lo, z_abs_lo)).max(0));
        divu(w_hi + d_hi, 2 * r_lo)
    } else {
        // step >= 3: Y = (w - cot(alpha) * (r - u)) / r = w/r - (1 - u/r) * cot(alpha)
        let (sa_lo, sa_hi, ca_lo, _ca_hi) = sin_cos_enc(alpha_lo);
        if sa_lo <= 0 || sa_hi <= 0 || ca_lo <= 0 {
            return 0;
        }
        let cot_a_lo = divd(ca_lo, sa_hi);
        let u_div_r_hi = if u_hi >= 0 {
            divu(u_hi, r_lo)
        } else {
            divu(u_hi, r_hi)
        };
        let one_minus_lo = (S - u_div_r_hi).max(0);
        divu(w_hi, r_lo) - muld(one_minus_lo, cot_a_lo)
    };

    if y_hi < 0 {
        return 0;
    }
    let h1_lo = divd(divd(S, r_hi) - u_hi, w_hi);
    if h1_lo <= y_hi {
        return 0;
    }
    // x_0 >= max(0, u/r)
    let x0_hi = if u_hi <= 0 { 0 } else { divu(u_hi, r_lo) };
    if x0_hi >= S {
        return 0;
    }
    // Lower bound of F = x + k y at the 3 vertices (x0, H(x0)), (1, H(1)), (1, Y).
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

/// Evaluate meridian positive upper bound `M_hi` and negative lower bound `N_lo` over a box.
/// Returns `Some(best_ratio_1e8)` (`floor(1e8 * N_lo / M_hi)`) and `best_gap` (`N_lo - 8*M_hi`).
#[allow(clippy::too_many_arguments)]
fn test_meridian_box(
    spec: &FirstCrossSpec,
    step: u32,
    u_lo: i128,
    u_hi: i128,
    w_lo: i128,
    w_hi: i128,
    r_lo: i128,
    r_hi: i128,
    fan: &Fan,
    tilts: &[(i128, i128)],
) -> Option<(i128, i128, i128, i128)> {
    if w_lo <= 0 || r_lo <= 0 {
        return None;
    }
    let arc_a_early = Arc::new(sin_cos_enc(spec.alpha_lo).2, S);
    let j_suf = spec.arm_n + 1 - step;
    let nr = fan.rays.len();
    let mut lams_buf = [0i128; 256];
    assert!(nr <= lams_buf.len());
    let lams = &mut lams_buf[..nr];
    let cap_lam = 8 * S;
    for (idx, &(px, py, e, _, _)) in fan.rays.iter().enumerate() {
        // Root + first poles: (1 + v . e) / 2
        let h_root = div_ceil_i128(px + e, 2);
        // Poles 2..i-1 on A (only if step >= 3)
        let h_pre = if step >= 3 {
            arc_a_early.up(px, py.abs()).max(0)
        } else {
            0
        };
        // A suffix: r * G_{n+1-i}(n_i . v)
        let u_dot_hi = mulu(if px >= 0 { u_hi } else { u_lo }, px)
            + mulu(if py >= 0 { w_hi } else { w_lo }, py);
        // Actually use Arc(u_lo, u_hi).up(px, py) for tight joint cos/sin bound!
        let u_arc_hi = Arc::new(u_lo.max(-S), u_hi.min(S)).up(px, py).min(e);
        let _ = u_dot_hi;
        let cos_a_hi = divu(u_arc_hi, e).min(S);
        let h_a_suf = mulu(mulu(r_hi, e), g_up(j_suf, cos_a_hi));
        // B envelope toward ray v = (px, py) / e
        let cos_phi_hi = divu(px, e).min(S).max(-S);
        let h_b = mulu(e, spec.b_env.eval_cos_up(cos_phi_hi));
        let h = h_root.max(h_pre).max(h_a_suf).max(h_b).max(1);
        lams[idx] = (S2 / h).min(cap_lam);
    }

    let hnum = divu(S, r_lo) - u_lo;
    if hnum <= 0 {
        return None;
    }
    let h = divu(hnum, w_lo);
    for &(tn, td) in tilts {
        let den = w_lo * td - tn * u_hi;
        if den <= 0 {
            continue;
        }
        let t_num = U256::from_u128(tn as u128).shl(3 * 40);
        let t_den = U256::mul_u128_u128(r_lo as u128, den as u128);
        let big_t = t_num.div_ceil(t_den).to_u128_checked() as i128;
        let one_th = S + mul_div_ceil_i128(tn, h, td);
        let h_t = h + div_ceil_i128(td * S, tn);
        let mut big_m = mulu(mulu(S + big_t, h_t), mulu(one_th, one_th));
        if !spec.drop_pred_cut {
            let cut = pred_triangle_cut_lo(
                step,
                u_lo,
                u_hi,
                w_lo,
                w_hi,
                r_lo,
                r_hi,
                spec.alpha_lo,
                tn,
                td,
            );
            big_m = (big_m - cut).max(1);
        }
        let mut big_n: i128 = 0;
        let mut prev: Option<(i128, i128)> = None;
        for (idx, (&(_, _, _, x, y), &lam)) in fan.rays.iter().zip(lams.iter()).enumerate() {
            let v = x * td - tn * y;
            if v < 0 {
                prev = None;
                continue;
            }
            let m = mul_div_floor_i128(lam, v, td);
            if let Some((lp, mp)) = prev {
                let d_l = mul_div_floor_i128(fan.dets[idx - 1] * lp, lam, S);
                let quad = mp * mp + mp * m + m * m;
                let term = U256::mul_u128_u128(d_l as u128, quad as u128)
                    .div_floor(U256::from_u128(S2 as u128))
                    .to_u128_checked() as i128;
                big_n += term;
            }
            prev = Some((lam, m));
        }
        if big_n > 8 * big_m {
            let ratio = mul_div_floor_i128(big_n, 100_000_000, big_m);
            let gap = big_n - 8 * big_m;
            return Some((ratio, gap, big_n, big_m));
        }
    }
    None
}

/// Exact radius/domain rejection check shared by angle and circle modes.
fn rejected_by_radius(
    spec: &FirstCrossSpec,
    step: u32,
    th0: i128,
    th1: i128,
    u_lo: i128,
    u_hi: i128,
    r_lo: i128,
    r_hi: i128,
) -> bool {
    let (pi_lo, _) = pi_enc();
    // 1. Axial support: 3 * r_hi * C_{n+1-i}((pi - delta - theta)_+) >= cos(delta)
    //    Wait: use theta_lo (smallest angle) -> largest angle (pi - delta - theta_lo) -> upper bound!
    //    Actually for cos(delta) check, (pi - delta - theta_lo) gives max C_{n+1-i}.
    //    Remember: delta_hi is safe if we use pi - 0? NO!
    //    Wait: for Test 3, v_0 = -e cos(delta) - w_j sin(delta), so ∠(n_i, v_0) >= pi - delta - theta_i.
    //    To get an UPPER bound on C(pi - delta - theta_i), we need a LOWER bound on (pi - delta - theta_i):
    //    which is (pi_lo - delta_hi - th1)_+!
    //    Wait: what if theta_i > pi - delta? Then the angle could be smaller (|pi - delta - theta_i|),
    //    Wait: `th1 <= 1.97 < pi - 0.20 = 2.94` for i = 2, and `th1 <= alpha + pi/2 = 2.00 < 2.94` for i >= 3!
    //    So `pi - delta - theta_i > 0` ALWAYS!
    let ang_rem_lo = (pi_lo - spec.delta_hi - th1).max(0);
    let suf_up = c_n_angle_up(spec.arm_n + 1 - step, ang_rem_lo);
    if 3 * mulu(r_hi, suf_up) < spec.cos_delta_lo {
        return true;
    }
    // 2. r <= G_i(u) <= G_i(u_hi)
    if r_lo > g_hi_box(step, u_hi) {
        return true;
    }
    // 3. For i = 2: 2 r <= 1 + u
    if step == 2 && 2 * r_lo > S + u_hi {
        return true;
    }
    // 4. For i >= 3: r <= cos(theta_i - alpha), sharpened by C_{i-1}(alpha) when (i-1)*theta >= i*alpha
    if step >= 3 {
        let diff_lo = (th0 - spec.alpha_lo).max(0);
        let (_, _, _, c_diff_hi) = sin_cos_enc(diff_lo);
        let mut r_cap = c_diff_hi.max(0);
        if (step - 1) as i128 * th0 >= step as i128 * spec.alpha_lo {
            r_cap = mulu(r_cap, c_n_angle_up(step - 1, spec.alpha_lo));
        }
        if r_lo > r_cap {
            return true;
        }
    }
    let _ = u_lo;
    false
}

/// Run a single `FirstCrossSpec` in angle mode (`(theta, r)` boxes).
pub fn run_first_cross_angle(spec: &FirstCrossSpec, expect_pass: bool) -> bool {
    let t0 = Instant::now();
    let fan = Fan::new(24, 40);
    let tilts: &[(i128, i128)] = &[
        (1, 10),
        (15, 100),
        (2, 10),
        (26, 100),
        (34, 100),
        (45, 100),
        (60, 100),
        (80, 100),
        (105, 100),
        (140, 100),
        (190, 100),
        (260, 100),
        (360, 100),
        (500, 100),
    ];
    let (pi_lo, pi_hi) = pi_enc();
    if !scalar_checks(spec) {
        println!("{} | FAIL | scalar side conditions", spec.name);
        return !expect_pass;
    }
    let r_min_root = divd(spec.cos_delta_lo, 3 * S);
    let mut total_nodes = (spec.i_max - spec.i_min) as u64;
    let mut rad_leaves = 0u64;
    let mut mom_leaves = 0u64;
    let mut weakest: Option<(i128, i128, u32, i128, i128, i128, i128)> = None;
    let mut min_ratio = i128::MAX;
    let mut min_gap = i128::MAX;
    let mut ok = true;

    for step in spec.i_min..=spec.i_max {
        let th_max = if step == 2 {
            rat_hi(197, 100)
        } else {
            (spec.alpha_lo + div_ceil_i128(pi_hi, 2)).min(pi_lo)
        };
        let root = (spec.alpha_lo, th_max, r_min_root, S);
        let mut stack = vec![root];
        let mut nodes = 0u64;
        let mut s_rad = 0u64;
        let mut s_mom = 0u64;
        let mut step_ok = true;
        while let Some((th0, th1, r0, r1)) = stack.pop() {
            nodes += 1;
            if nodes > 80_000 {
                ok = false;
                step_ok = false;
                break;
            }
            let (s0_lo, s0_hi, c0_lo, c0_hi) = sin_cos_enc(th0);
            let (s1_lo, s1_hi, c1_lo, c1_hi) = sin_cos_enc(th1);
            let u_lo = c1_lo.min(c0_lo);
            let u_hi = c0_hi.max(c1_hi);
            let w_lo = s0_lo.min(s1_lo);
            let w_hi = if 2 * th0 <= pi_hi && 2 * th1 >= pi_lo {
                S
            } else {
                s0_hi.max(s1_hi)
            };
            if rejected_by_radius(spec, step, th0, th1, u_lo, u_hi, r0, r1) {
                s_rad += 1;
                continue;
            }
            if let Some((ratio, gap, n, m)) =
                test_meridian_box(spec, step, u_lo, u_hi, w_lo, w_hi, r0, r1, &fan, tilts)
            {
                if spec.perturb_rel_bps != 0 {
                    assert!(m > 0 && n > 8 * m);
                    if weakest.map_or(true, |(a, b, ..)| {
                        U256::mul_u128_u128(n as u128, b as u128)
                            .cmp_u(U256::mul_u128_u128(a as u128, m as u128))
                            .is_lt()
                    }) {
                        weakest = Some((n, m, step, th0, th1, r0, r1));
                    }
                }
                if ratio < min_ratio {
                    min_ratio = ratio;
                }
                if gap < min_gap {
                    min_gap = gap;
                }
                s_mom += 1;
                continue;
            }
            if th1 - th0 <= rat_hi(1, 200_000) && r1 - r0 <= rat_hi(1, 200_000) {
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
            assert_eq!(
                nodes + 1,
                2 * (s_rad + s_mom),
                "{} angle step {} tree invariant",
                spec.name,
                step
            );
        }
        total_nodes += nodes;
        rad_leaves += s_rad;
        mom_leaves += s_mom;
    }
    if ok {
        assert_eq!(
            total_nodes + 1,
            2 * (rad_leaves + mom_leaves),
            "{} angle total tree invariant",
            spec.name
        );
    }
    println!(
        "{}_angle | {} | nodes {} | rad {} mom {} | min_N/M {:.8} | min_gap {:.3e} | {:.3}s",
        spec.name,
        if ok { "PASS" } else { "FAIL" },
        total_nodes,
        rad_leaves,
        mom_leaves,
        if min_ratio == i128::MAX {
            0.0
        } else {
            min_ratio as f64 / 1e8
        },
        if min_gap == i128::MAX {
            0.0
        } else {
            min_gap as f64 / S as f64
        },
        t0.elapsed().as_secs_f64()
    );
    if spec.perturb_rel_bps != 0 {
        // Freeze both the terminal partition and the selected tilt at each leaf.
        // Failure of the unmodified cover cannot count as catching a mutation.
        if !ok {
            return false;
        }
        assert_eq!(spec.perturb_rel_bps, 1);
        let Some((n, m, step, t0, t1, r0, r1)) = weakest else {
            return false;
        };
        let survives = 9999 * n > 8 * 10001 * m;
        println!("{} frozen cover | {} | step {} theta [{},{}] r [{},{}] scale {} N {} M {} 9999*N {} 8*10001*M {}",
            spec.name,if survives {"PASS"} else {"FAIL"},step,t0,t1,r0,r1,S,n,m,9999*n,8*10001*m);
        return survives == expect_pass;
    }
    ok == expect_pass
}

/// Run a single `FirstCrossSpec` in circle/cosine mode (`(u, r)` boxes).
pub fn run_first_cross_circle(spec: &FirstCrossSpec, expect_pass: bool) -> bool {
    let t0 = Instant::now();
    let fan = Fan::new(24, 40);
    let tilts: &[(i128, i128)] = &[
        (1, 10),
        (15, 100),
        (2, 10),
        (26, 100),
        (34, 100),
        (45, 100),
        (60, 100),
        (80, 100),
        (105, 100),
        (140, 100),
        (190, 100),
        (260, 100),
        (360, 100),
        (500, 100),
    ];
    let (pi_lo, pi_hi) = pi_enc();
    if !scalar_checks(spec) {
        println!("{} | FAIL | scalar side conditions", spec.name);
        return !expect_pass;
    }
    let r_min_root = divd(spec.cos_delta_lo, 3 * S);
    let mut total_nodes = (spec.i_max - spec.i_min) as u64;
    let mut rad_leaves = 0u64;
    let mut mom_leaves = 0u64;
    let mut min_ratio = i128::MAX;
    let mut min_gap = i128::MAX;
    let mut ok = true;

    for step in spec.i_min..=spec.i_max {
        let th_max = if step == 2 {
            rat_hi(197, 100)
        } else {
            (spec.alpha_lo + div_ceil_i128(pi_hi, 2)).min(pi_lo)
        };
        let (_, _, u_min_raw, _) = sin_cos_enc(th_max);
        let root = (u_min_raw.max(-S), spec.cos_alpha_hi.min(S), r_min_root, S);
        let mut stack = vec![root];
        let mut nodes = 0u64;
        let mut s_rad = 0u64;
        let mut s_mom = 0u64;
        let mut step_ok = true;
        while let Some((u0, u1, r0, r1)) = stack.pop() {
            nodes += 1;
            if nodes > 80_000 {
                ok = false;
                step_ok = false;
                break;
            }
            let (th0, _) = acos_enc(u1);
            let (_, th1) = acos_enc(u0);
            let arc = Arc::new(u0, u1);
            if rejected_by_radius(spec, step, th0, th1, u0, u1, r0, r1) {
                s_rad += 1;
                continue;
            }
            if let Some((ratio, gap, _, _)) =
                test_meridian_box(spec, step, u0, u1, arc.slo, arc.shi, r0, r1, &fan, tilts)
            {
                if ratio < min_ratio {
                    min_ratio = ratio;
                }
                if gap < min_gap {
                    min_gap = gap;
                }
                s_mom += 1;
                continue;
            }
            if u1 - u0 <= rat_hi(1, 200_000) && r1 - r0 <= rat_hi(1, 200_000) {
                ok = false;
                step_ok = false;
                break;
            }
            if u1 - u0 >= r1 - r0 {
                let m = u0 + (u1 - u0) / 2;
                stack.push((m, u1, r0, r1));
                stack.push((u0, m, r0, r1));
            } else {
                let m = r0 + (r1 - r0) / 2;
                stack.push((u0, u1, m, r1));
                stack.push((u0, u1, r0, m));
            }
        }
        if step_ok {
            assert_eq!(
                nodes + 1,
                2 * (s_rad + s_mom),
                "{} circle step {} tree invariant",
                spec.name,
                step
            );
        }
        total_nodes += nodes;
        rad_leaves += s_rad;
        mom_leaves += s_mom;
    }
    if ok {
        assert_eq!(
            total_nodes + 1,
            2 * (rad_leaves + mom_leaves),
            "{} circle total tree invariant",
            spec.name
        );
    }
    println!(
        "{}_circle | {} | nodes {} | rad {} mom {} | min_N/M {:.8} | min_gap {:.3e} | {:.3}s",
        spec.name,
        if ok { "PASS" } else { "FAIL" },
        total_nodes,
        rad_leaves,
        mom_leaves,
        if min_ratio == i128::MAX {
            0.0
        } else {
            min_ratio as f64 / 1e8
        },
        if min_gap == i128::MAX {
            0.0
        } else {
            min_gap as f64 / S as f64
        },
        t0.elapsed().as_secs_f64()
    );
    ok == expect_pass
}

pub fn spec_e28angle_t1(rho_num: i128) -> FirstCrossSpec {
    let alpha_lo = rat_lo(615, 1000);
    let (_, _, _, cos_a_hi) = sin_cos_enc(alpha_lo);
    FirstCrossSpec {
        name: "e28angle_t1",
        arm_n: 7,
        i_min: 2,
        i_max: 5,
        alpha_lo,
        cos_alpha_hi: cos_a_hi,
        delta_hi: 0,
        cos_delta_lo: S,
        b_env: BEnvelope::ShortRatio(rat_hi(rho_num, 100)),
        drop_pred_cut: false,
        perturb_rel_bps: 0,
    }
}

pub fn spec_e28angle_t2(theta0_num: i128) -> FirstCrossSpec {
    let alpha_lo = rat_lo(635, 1000);
    let (_, _, _, cos_a_hi) = sin_cos_enc(alpha_lo);
    let t0_lo = rat_lo(theta0_num, 1000);
    let t0_hi = rat_hi(theta0_num, 1000);
    let (_, _, _, cos_t0_hi) = sin_cos_enc(t0_lo);
    let c2_hi = c_n_angle_up(2, t0_lo);
    FirstCrossSpec {
        name: "e28angle_t2",
        arm_n: 7,
        i_min: 2,
        i_max: 5,
        alpha_lo,
        cos_alpha_hi: cos_a_hi,
        delta_hi: 0,
        cos_delta_lo: S,
        b_env: BEnvelope::ShortCos {
            theta0_lo: t0_lo,
            theta0_hi: t0_hi,
            c2_hi,
            cos_t0_hi,
        },
        drop_pred_cut: false,
        perturb_rel_bps: 0,
    }
}

pub fn spec_e28angle_t3(rho_num: i128, use_delta: bool) -> FirstCrossSpec {
    let alpha_lo = rat_lo(430, 1000);
    let (_, _, _, cos_a_hi) = sin_cos_enc(alpha_lo);
    let (delta_hi, cos_delta_lo) = if use_delta {
        let (_, dh) = acos_enc(rat_lo(99, 101));
        (dh, rat_lo(99, 101))
    } else {
        (0, S)
    };
    FirstCrossSpec {
        name: "e28angle_t3",
        arm_n: 5,
        i_min: 2,
        i_max: 3,
        alpha_lo,
        cos_alpha_hi: cos_a_hi,
        delta_hi,
        cos_delta_lo,
        b_env: BEnvelope::LongRatio(rat_hi(rho_num, 100)),
        drop_pred_cut: false,
        perturb_rel_bps: 0,
    }
}

pub fn spec_e28high_short_cos() -> FirstCrossSpec {
    let alpha_lo = rat_lo(644, 1000);
    let (_, _, _, cos_a_hi) = sin_cos_enc(alpha_lo);
    let t0_lo = rat_lo(149, 100);
    let t0_hi = rat_hi(149, 100);
    let (_, _, _, cos_t0_hi) = sin_cos_enc(t0_lo);
    let c2_hi = c_n_angle_up(2, t0_lo);
    FirstCrossSpec {
        name: "e28high_scos",
        arm_n: 7,
        i_min: 4,
        i_max: 5,
        alpha_lo,
        cos_alpha_hi: cos_a_hi,
        delta_hi: 0,
        cos_delta_lo: S,
        b_env: BEnvelope::ShortCos {
            theta0_lo: t0_lo,
            theta0_hi: t0_hi,
            c2_hi,
            cos_t0_hi,
        },
        drop_pred_cut: false,
        perturb_rel_bps: 0,
    }
}

pub fn spec_e28high_short_ratio() -> FirstCrossSpec {
    let alpha_lo = rat_lo(644, 1000);
    let (_, _, _, cos_a_hi) = sin_cos_enc(alpha_lo);
    FirstCrossSpec {
        name: "e28high_srat",
        arm_n: 7,
        i_min: 4,
        i_max: 5,
        alpha_lo,
        cos_alpha_hi: cos_a_hi,
        delta_hi: 0,
        cos_delta_lo: S,
        b_env: BEnvelope::ShortRatio(rat_hi(78, 100)),
        drop_pred_cut: false,
        perturb_rel_bps: 0,
    }
}

pub fn run_e28angle_all() -> bool {
    let mut ok = true;
    let s1 = spec_e28angle_t1(77);
    let s2 = spec_e28angle_t2(1590);
    let s3 = spec_e28angle_t3(67, true);
    ok &= run_first_cross_angle(&s1, true);
    ok &= run_first_cross_circle(&s1, true);
    ok &= run_first_cross_angle(&s2, true);
    ok &= run_first_cross_circle(&s2, true);
    ok &= run_first_cross_angle(&s3, true);
    ok &= run_first_cross_circle(&s3, true);
    ok
}

pub fn run_e28angle_ctl() -> bool {
    let mut ok = true;
    // Control 1: relax 0.77 -> 0.80 (must fail)
    ok &= run_first_cross_angle(&spec_e28angle_t1(80), false);
    // Control 2: raise theta_0 from 1.590 -> 1.570 (u_2 <= 0.0) (must fail)
    ok &= run_first_cross_angle(&spec_e28angle_t2(1570), false);
    // Control 3: relax 0.67 -> 0.72 (must fail)
    ok &= run_first_cross_angle(&spec_e28angle_t3(72, true), false);
    // Control 4: multiplicative perturbation N * 0.9999, M * 1.0001 on tightest Test 1 (must fail!)
    let mut s1p = spec_e28angle_t1(77);
    s1p.name = "e28angle_t1_pert";
    s1p.perturb_rel_bps = 1;
    ok &= run_first_cross_angle(&s1p, false);
    ok
}

// The chosen crossing angle is the fixed-point number itself. S1--S4
// therefore apply to exactly the same angle used for the predecessor cap.
fn scalar_checks(spec: &FirstCrossSpec) -> bool {
    let pi = pi_enc().0;
    let a = pi - spec.delta_hi;
    let c = spec.cos_delta_lo;
    if 3 * c_n_angle_up(3, a - spec.alpha_lo) >= c
        || 3 * (S + sin_cos_enc(rat_lo(197, 100)).3) >= 2 * c
        || (spec.i_min == 4 && spec.cos_alpha_hi >= rat_lo(8, 10))
    {
        return false;
    }
    match spec.b_env {
        BEnvelope::ShortRatio(rho) => {
            3 * c_n_angle_up(3, a) < c && 3 * mulu(rho, c_n_angle_up(6, pi)) < c
        }
        BEnvelope::ShortCos {
            theta0_lo,
            theta0_hi,
            ..
        } => {
            3 * c_n_angle_up(2, a) < c
                && 3 * theta0_lo > pi_enc().1
                && sin_cos_enc(theta0_hi).2
                    > if spec.i_min == 4 {
                        rat_hi(8, 100)
                    } else {
                        rat_hi(-199, 10000)
                    }
        }
        BEnvelope::LongRatio(rho) => {
            // C8(pi+delta) is outside the ordinary [0,pi] table.
            let delta_lo = acos_enc(rat_hi(99, 101)).0;
            let v = sin_cos_enc((pi + delta_lo).div_euclid(8)).3;
            let mut p = S;
            for _ in 0..8 {
                p = mulu(p, v);
            }
            spec.delta_hi >= delta_lo
                && 3 * c_n_angle_up(4, a) < c
                && 3 * mulu(rho, p.max(c_n_angle_up(6, a))) < c
        }
    }
}
