//! Clean-room exact `i128`/`U256` implementations of all `z41*` and `h42radius` exclusions:
//!   1. `z41prefix` (`r_i^S <= 0.78 G_i`, `r_i^L <= 0.616 G_i`, `u_2^S <= 0` when long supports `-e/3`)
//!      with shared `L_8` endpoint projection `phi` bisection over `[-pi, pi]`
//!   2. `z41short` (`u_3^S >= 0.8` unconditional)
//!   3. `z41meridian` (`z41C/D`), `z41long` (`z41G/H`), `z41wide` (`z41I/J`), `z41L`,
//!      `h42radius`, `z41lower`, `z41MN`
//!   4. `z41ko` (two-scaling 3D volume moment + `AzArc` + `J'` arc bound for `m=0` +
//!      local meridian fallback with explicit H_i guard) and `z41extension`.
//!
//! Zero floating point is used in any deciding comparison (`f64` appears only as an
//! unverified search hint inside exact outward-rounded AM-GM evaluation).

use crate::gm::{
    a_enc, b_hi, b_lo, b_z_up, box_rat_hi, box_rat_lo, c_theta_up, c_up, divd, divu,
    g_tangent_params, h_depth_enc, hint_pk_for_quad, muld, mulu, norm2_hi, pi_enc,
    quad_div_ceil_rat, rat_hi, rat_lo, scaled_ratio_floor, sin_cos_enc, slab_j_up, sqd, squ,
    AzArc, Mesh, S, S2, S_BITS,
};
use crate::tpk::{
    cover_box5, make_pivot_a, make_pivot_r, plane_test_s48, pred_clip_empty,
    support_neg_third_empty, volume_test_mesh, Box5, CoverStats, Fan,
};
use crate::u256::{div_floor_i128, div_ceil_i128, mul_div_ceil_i128, mul_div_floor_i128, U256};

// ---------------------------------------------------------------- shared stats

#[derive(Clone, Debug, Default)]
pub struct CaseReport {
    pub name: &'static str,
    pub ok: bool,
    pub nodes: u64,
    pub leaves: u64,
    pub leaves_infeas: u64,
    pub leaves_sec: u64,
    pub leaves_vol: u64,
    pub min_margin: Option<i128>,
    pub detail: String,
}

impl CaseReport {
    pub fn from_cover(name: &'static str, st: CoverStats, detail: String) -> Self {
        st.assert_tree_invariant();
        CaseReport {
            name,
            ok: st.ok,
            nodes: st.nodes,
            leaves: st.total_leaves(),
            leaves_infeas: st.leaves_infeas,
            leaves_sec: st.leaves_sec,
            leaves_vol: st.leaves_vol,
            min_margin: st.min_gap,
            detail,
        }
    }
}

// ---------------------------------------------------------------- 1. z41prefix & 2. z41short

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum PrefixCase {
    ShortRadius { cap_num: i128, cap_den: i128 }, // e.g. 78/100 (normal) or 80/100 (neg ctl)
    ShortNegU2,                                   // u_2^S <= 0 when long supports -e/3
    LongRadius { cap_num: i128, cap_den: i128 },  // e.g. 616/1000
    ShortU3Ge08,                                  // z41short: u_3^S >= 0.8 unconditional
}

/// Evaluate exact opposite-chain support cap in direction `v` with `e . v = cos(psi)`.
pub fn opposite_cap_up(case: PrefixCase, psi_lo: i128, psi_hi: i128) -> i128 {
    let (_, cv) = sin_cos_enc(psi_lo.max(0), psi_hi.max(0));
    let ev_hi = cv.1;
    match case {
        PrefixCase::ShortRadius { cap_num, cap_den } => {
            let g3 = c_up(3, ev_hi);
            let g5 = mul_div_ceil_i128(cap_num, c_up(5, ev_hi), cap_den);
            g3.max(g5)
        }
        PrefixCase::ShortNegU2 => {
            // theta_0 = pi/2: max(G_2(e.v), C_2(pi/2) * C_3(|psi - pi/2|))
            let g2 = c_up(2, ev_hi);
            let (pi_lo, pi_hi) = pi_enc();
            let h_lo = div_floor_i128(pi_lo, 2);
            let h_hi = div_ceil_i128(pi_hi, 2);
            let d_lo = if psi_hi < h_lo {
                h_lo - psi_hi
            } else if psi_lo > h_hi {
                psi_lo - h_hi
            } else {
                0
            };
            let c2_h = c_theta_up(2, h_lo); // 1/2
            let c3_d = c_theta_up(3, d_lo);
            g2.max(mulu(c2_h, c3_d))
        }
        PrefixCase::LongRadius { cap_num, cap_den } => {
            // Circle kernel: cos(delta) = 99/101, sin(delta) = 20/101 -> delta ≈ 0.199337
            let delta_hi = rat_hi(201, 1000);
            let c4 = c_theta_up(4, (psi_lo - delta_hi).max(0));
            let c9 = mul_div_ceil_i128(cap_num, c_theta_up(9, (psi_lo + 0).max(0)), cap_den);
            let c7 = mul_div_ceil_i128(cap_num, c_theta_up(7, (psi_lo - delta_hi).max(0)), cap_den);
            c4.max(c9).max(c7)
        }
        PrefixCase::ShortU3Ge08 => {
            // u_3^S >= 0.8 => theta_3^S <= b = arccos(0.8) ≈ 0.643501
            // For psi >= 1.4: max(C_3(psi), C_3(b) * C_2(psi - b)).
            let b_lo = rat_lo(643, 1000);
            let b_hi = rat_hi(645, 1000);
            let c3 = c_theta_up(3, psi_lo.max(0));
            if psi_lo >= rat_lo(14, 10) {
                let c3_b = c_theta_up(3, b_lo);
                let c2_d = c_theta_up(2, (psi_lo - b_hi).max(0));
                c3.max(mulu(c3_b, c2_d))
            } else {
                // Conservative fallback for small psi
                S
            }
        }
    }
}

/// Evaluate exact rational circle-ray section test for `z41prefix` / `z41short`.
/// When `use_phi_bisection` is true and `(chain_n == 8 && pivot_i == 2)`, bisects closed
/// `phi` intervals in `[-pi, pi]` for the shared `L_8` endpoint projection `B(z)`.
#[allow(clippy::too_many_arguments)]
fn prefix_section_pass(
    case: PrefixCase,
    chain_n: u32,
    pivot_i: u32,
    theta0: i128,
    theta1: i128,
    r0: i128,
    r1: i128,
    use_phi_bisection: bool,
    flip_h_round_down: bool, // negative control ONLY (must stay false in proof runs)
    k_tilts: &[(i128, i128)],
) -> Option<i128> {
    let (pi_lo, pi_hi) = pi_enc();
    let (alpha_lo, alpha_hi) = if chain_n == 8 {
        (rat_lo(700, 1000), rat_hi(700, 1000))
    } else {
        (rat_lo(350, 1000), rat_hi(350, 1000))
    };
    let (cos_d_lo, _sin_d_hi, delta_hi) = if matches!(case, PrefixCase::LongRadius { .. }) {
        (rat_lo(99, 101), rat_hi(20, 101), rat_hi(201, 1000))
    } else {
        (S, 0, 0)
    };
    // Feasibility check 1: r <= C_i(theta)
    let c_max = c_theta_up(pivot_i, theta0);
    if r0 > c_max {
        return Some(S);
    }
    // Feasibility check 2: 3 * r * C_{n+1-i}((pi - delta - theta)_+) >= cos(delta)
    let rem_lo = (pi_lo - delta_hi - theta1).max(0);
    let c_tail = c_theta_up(chain_n + 1 - pivot_i, rem_lo);
    if 3 * mulu(r1, c_tail) < cos_d_lo {
        return Some(S);
    }
    // Feasibility check 3: first-crossing predecessor clip
    if pivot_i == 2 {
        let u_hi = sin_cos_enc(theta0, theta1).1 .1;
        if 2 * r0 > S + u_hi {
            return Some(S);
        }
    } else {
        let dth_lo = (theta0 - alpha_hi).max(0);
        let c_diff = sin_cos_enc(dth_lo, dth_lo).1 .1;
        let bound = if ((pivot_i - 1) as i128) * theta0 >= (pivot_i as i128) * alpha_hi {
            mulu(c_theta_up(pivot_i - 1, alpha_lo), c_diff)
        } else {
            c_diff
        };
        if r0 > bound {
            return Some(S);
        }
    }

    let (st_enc, ct_enc) = sin_cos_enc(theta0, theta1);
    let u_lo = ct_enc.0;
    let u_hi = ct_enc.1;
    let w_lo = st_enc.0;
    let w_hi = st_enc.1;
    if w_lo <= 0 || r0 <= 0 {
        return None;
    }

    // Rational rays v_t = (-cos t, sin t) using t in [-1.56, 1.16] step 0.04 (69 rays)
    let n_rays: usize = 69;
    let mut ts = [0i128; 69];
    let mut sc_rays = [((0i128, 0i128), (0i128, 0i128)); 69];
    let mut h_opp = [0i128; 69];
    let mut h_mid = [0i128; 69];
    let mut h_full = [0i128; 69];
    let j_tail = chain_n + 1 - pivot_i;
    for i in 0..n_rays {
        let t = rat_lo(-156 + 4 * (i as i128), 100);
        ts[i] = t;
        let (st, ct) = sin_cos_enc(t, t);
        sc_rays[i] = (st, ct);
        // psi = arccos(e . v_t) = arccos(-cos t) = pi - |t|
        let abs_t = t.abs();
        let psi_lo = (pi_lo - abs_t).max(0);
        let psi_hi = (pi_hi - abs_t).min(pi_hi);
        // Before the first crossing, pole angles are at most alpha.
        let pre = if pivot_i == 2 {
            c_theta_up(2, psi_lo)
        } else {
            let dist = (psi_lo - alpha_hi).max(0);
            sin_cos_enc(dist, dist).1.1.max(0)
        };
        let opp = opposite_cap_up(case, psi_lo, psi_hi).max(pre);
        // n_i . v_t = -cos(theta + t)
        let cos_tp_lo = sin_cos_enc(theta0 + t, theta1 + t).1 .0;
        let arg = (-cos_tp_lo).clamp(-S, S);
        let own_full = mulu(r1, c_up(j_tail, arg));
        let own_mid = mulu(r1, c_up(j_tail - 1, arg));
        h_opp[i] = opp;
        h_mid[i] = own_mid;
        h_full[i] = opp.max(own_full);
    }

    // Positive-side upper bound M(k) for F = x + k y, k = kn / kd > 0
    let h1_hi = divu((divu(S, r0) - u_lo).max(0), w_lo);
    let mut det_lo = [0i128; 69];
    for i in 1..n_rays {
        let dt = ts[i] - ts[i-1];
        det_lo[i] = sin_cos_enc(dt, dt).0.0.max(0);
    }
    let eval_with_h = |h_vec: &[i128; 69]| -> Option<i128> {
        let mut lams = [0i128; 69];
        for i in 0..n_rays {
            let h_val = h_vec[i].max(1);
            // Negative control: flip_h_round_down artificially shrinks H_t (unsound!)
            let h_use = if flip_h_round_down { (h_val * 92) / 100 } else { h_val };
            lams[i] = (S2 / h_use.max(1)).min(6 * S);
        }
        for &(kn, kd) in k_tilts {
            // k(1 - k cot theta), with the denominator chosen for the sign.
            let cot_up = divu(u_hi, if u_hi < 0 { w_hi } else { w_lo });
            let w_minus_ku = S * kd - kn * cot_up;
            if w_minus_ku <= 0 {
                continue;
            }
            let one_kh = S + mul_div_ceil_i128(kn, h1_hi, kd);
            let sq_kh = mulu(one_kh, one_kh);
            let num = mulu(sq_kh, sq_kh);
            let den = mul_div_floor_i128(kn, w_minus_ku, kd * kd);
            if den <= 0 {
                continue;
            }
            let mut big_m = divu(num, den);
            // Predecessor subtraction when r0 > u_hi (for i = 2 or i >= 3)
            if r0 > u_hi {
                let x0_hi = divu(u_hi.max(0), r0).min(S);
                if x0_hi < S {
                    let h1_lo = divd((divd(S, r1) - u_hi).max(0), w_hi);
                    let y_cut_hi = if pivot_i == 2 {
                        let d_lo = (2 * r0 - u_hi).max(0);
                        if d_lo <= S {
                            divu(w_hi + squ((S - muld(d_lo, d_lo)).max(0)), 2 * r0)
                        } else {
                            h1_lo
                        }
                    } else {
                        let (sa, ca) = sin_cos_enc(alpha_lo, alpha_hi);
                        let cot_lo = divd(ca.0, sa.1);
                        divu((w_hi - muld(cot_lo, r0 - u_hi)).max(0), r0)
                    };
                    if y_cut_hi < h1_lo {
                        let hx0_lo = divd((divd(S, r1) - mulu(u_hi, x0_hi)).max(0), w_hi);
                        let a = x0_hi + mul_div_floor_i128(kn, hx0_lo, kd);
                        let b = S + mul_div_floor_i128(kn, h1_lo, kd);
                        let c = S + mul_div_floor_i128(kn, y_cut_hi, kd);
                        if a >= 0 && b >= 0 && c >= 0 {
                            let ss = muld(a, a) + muld(b, b) + muld(c, c) + muld(a, b) + muld(b, c) + muld(c, a);
                            big_m -= muld(muld(S - x0_hi, h1_lo - y_cut_hi), ss);
                        }
                    }
                }
            }
            if big_m < 0 {
                big_m = 0;
            }
            // Negative-side sector triangle sum: 12 int F_-^2
            let mut big_n: i128 = 0;
            let mut prev: Option<(i128, i128, i128, i128)> = None; // (px, py, F_neg_lo, lam)
            for i in 0..n_rays {
                let (st, ct) = sc_rays[i];
                let lam = lams[i];
                // v_t = (-cos t, sin t); p = lam * v_t; -F(p) = lam * (cos t - k sin t)
                let f_neg_num_lo = ct.0 * kd - kn * st.1;
                if f_neg_num_lo < 0 {
                    prev = None;
                    continue;
                }
                let vx_lo = -ct.1;
                let vy_hi = st.1;
                let f_neg_lo = mul_div_floor_i128(lam, f_neg_num_lo, kd * S);
                if let Some((pvx, pvy, pf, plam)) = prev {
                    // |det(v_a, v_b)| = sin(t_b - t_a) >= sin(0.04) * S_scale
                    let _ = (pvx, pvy);
                    let sin_dt_lo = det_lo[i];
                    let area_x2 = muld(muld(plam, lam), sin_dt_lo);
                    let quad = muld(pf, pf) + muld(pf, f_neg_lo) + muld(f_neg_lo, f_neg_lo);
                    big_n += muld(area_x2, quad);
                }
                prev = Some((vx_lo, vy_hi, f_neg_lo, lam));
            }
            // Decision 6: STRICT `N_lo > 8 * M_hi`.
            if big_n > 8 * big_m {
                return Some(big_n - 8 * big_m);
            }
        }
        None
    };

    if !(chain_n == 8 && pivot_i == 2 && use_phi_bisection) {
        return eval_with_h(&h_full);
    }

    // Shared L_8 endpoint projection bisection on closed phi in [-pi, pi].
    let mut stack = vec![(-pi_hi, pi_hi, 0u32)];
    let mut min_g: Option<i128> = None;
    let max_depth = if theta1-theta0 < rat_lo(12,10000) && r1-r0 < rat_lo(10,10000) { 13 }
        else if theta1-theta0 < rat_lo(100,10000) && r1-r0 < rat_lo(60,10000) { 10 }
        else if theta1-theta0 < rat_lo(300,10000) && r1-r0 < rat_lo(200,10000) { 7 } else { 0 };
    while let Some((p0, p1, depth)) = stack.pop() {
        let z_hi = -sin_cos_enc(theta0 + p0, theta1 + p1).1 .0;
        let b_up = b_z_up(z_hi);
        let r_b = mulu(r1, b_up);
        let mut h_phi = [0i128; 69];
        for i in 0..n_rays {
            // (cos(t - phi))_+ upper bound over [p0, p1]
            let cos_tp_hi = sin_cos_enc(ts[i] - p1, ts[i] - p0).1 .1.max(0);
            let l8_up = mulu(r_b, cos_tp_hi);
            let cand = h_mid[i].max(l8_up).min(h_full[i]);
            h_phi[i] = h_opp[i].max(cand);
        }
        if let Some(g) = eval_with_h(&h_phi) {
            min_g = Some(match min_g {
                None => g,
                Some(prev) => prev.min(g),
            });
            continue;
        }
        if depth >= max_depth || p1 - p0 <= 1 {
            return None;
        }
        let mid = p0 + (p1 - p0) / 2;
        stack.push((mid, p1, depth + 1));
        stack.push((p0, mid, depth + 1));
    }
    min_g
}

/// Run a `z41prefix` or `z41short` 2D `(theta, r)` closed-box cover.
#[allow(clippy::too_many_arguments)]
pub fn run_prefix_case(
    name: &'static str,
    case: PrefixCase,
    chain_n: u32,
    pivot_i: u32,
    use_phi_bisection: bool,
    flip_h_round_down: bool,
    max_nodes: u64,
    min_width_b: i128,
) -> CaseReport {
    let (_, pi_hi) = pi_enc();
    let alpha_lo = if chain_n == 8 { rat_lo(700, 1000) } else { rat_lo(350, 1000) };
    // Note: in spec48/z41prefix_short.md, angle kernel uses 10^-4 step and circle kernel uses 10^-7.
    let th_max = if pivot_i == 2 {
        rat_hi(197, 100)
    } else {
        (rat_hi(if chain_n == 8 { 700 } else { 350 }, 1000) + div_ceil_i128(pi_hi, 2)).min(pi_hi)
    };
    let root: Box5 = [
        (alpha_lo * (1 << 8), th_max * (1 << 8)),
        (box_rat_lo(1, 4), box_rat_hi(1, 1)),
        (0, 0),
        (0, 0),
        (0, 0),
    ];
    let k_tilts: Vec<_> = (7..=40).map(|k| (k,100)).collect();
    let st = cover_box5(root, [2, 2, 0, 0, 0], max_nodes, min_width_b, |b| {
        let th0 = b_lo(b[0].0);
        let th1 = b_hi(b[0].1);
        let r0 = b_lo(b[1].0);
        let r1 = b_hi(b[1].1);
        prefix_section_pass(
            case,
            chain_n,
            pivot_i,
            th0,
            th1,
            r0,
            r1,
            use_phi_bisection,
            flip_h_round_down,
            &k_tilts,
        )
        .map(|g| (1u8, Some(g)))
    });
    CaseReport::from_cover(name, st, format!("chain={} i={} phi_bisect={}", chain_n, pivot_i, use_phi_bisection))
}

// ---------------------------------------------------------------- 3. z41A-J, h42radius, z41lower, z41MN

#[derive(Clone, Copy, Debug)]
pub struct MeridianSpec {
    pub name: &'static str,
    pub da: u32, // depth of L pivot (2..=6)
    pub db: u32, // depth of S pivot (2..=3)
    pub ua: (i128, i128),
    pub aa: (i128, i128), // normalized a_i (or r_i if a_is_direct_r)
    pub a_is_direct_r: bool,
    pub ub: (i128, i128),
    pub ab: (i128, i128),
    pub gam: (i128, i128),
    pub ball_factor: i128,       // scaled by S: 1.0, 1.125, 1.25, 1.335, 1.374
    pub d_prev_a: Option<(i128, i128, i128, i128)>, // (d_lo, d_hi, s_hi, bc_lo)
    pub d_prev_b: Option<(i128, i128, i128, i128)>,
    pub use_octahedron: bool,
    pub use_volume: bool,
    pub strict_vol: bool, // true in proofs, false ONLY in boundary mutation control
}

pub fn prev_2_3(bc_num: i128, bc_den: i128) -> (i128, i128, i128, i128) {
    (
        rat_lo(666_666, 1_000_000),
        rat_hi(666_666, 1_000_000),
        rat_hi(745_357, 1_000_000),
        rat_lo(bc_num, bc_den),
    )
}

/// Exact square-kernel `2/3, 2.236068/3` outward predecessor constants (`z41J`/`z41Q`).
pub fn prev_2_3_sq(bc_num: i128, bc_den: i128) -> (i128, i128, i128, i128) {
    (
        rat_lo(2, 3),
        rat_hi(2, 3),
        rat_hi(2_236_068, 3_000_000),
        rat_lo(bc_num, bc_den),
    )
}

/// Exact `z41lower` (`z41P`/`z41Q`) negative-`u_3^L` predecessor radius clip:
///   circle: `r_hi <= ceil(5/6 * (0.666666 * u_hi + 0.745357 * w_hi))`
///   square: `r_hi <= ceil(5/18 * (2 * u_hi + 2.236068 * w_hi))`
/// Returns `true` if `r_lo > clip_hi` strictly (box provably empty).
#[inline]
pub fn z41lower_r3_clip_empty(r_lo: i128, u_hi: i128, w_hi: i128, use_square: bool) -> bool {
    let clip_hi = if use_square {
        mul_div_ceil_i128(
            5,
            2 * u_hi + mulu(rat_hi(2_236_068, 1_000_000), w_hi),
            18,
        )
    } else {
        mul_div_ceil_i128(
            5,
            mulu(rat_hi(666_666, 1_000_000), u_hi) + mulu(rat_hi(745_357, 1_000_000), w_hi),
            6,
        )
    };
    r_lo > clip_hi
}

pub fn prev_0_8(bc_num: i128, bc_den: i128) -> (i128, i128, i128, i128) {
    (
        rat_lo(8, 10),
        rat_hi(8, 10),
        rat_hi(6, 10),
        rat_lo(bc_num, bc_den),
    )
}

pub fn run_meridian_spec(spec: &MeridianSpec, max_nodes: u64, min_width_b: i128) -> CaseReport {
    run_meridian_spec_par(spec, max_nodes, min_width_b, 1)
}

/// Parallel closed-box cover for a single `MeridianSpec` using `std::thread::scope`.
/// Splits `root` into 64 disjoint closed halves (sharing cut faces) via the exact same
/// `[4, 5, 4, 5, 2]` weighted midpoint rule as `cover_box5`, preserving `nodes + 1 == 2 * leaves`.
pub fn run_meridian_spec_par(
    spec: &MeridianSpec,
    max_nodes: u64,
    min_width_b: i128,
    n_threads: usize,
) -> CaseReport {
    let fan = Fan::new(32, 16);
    let tilts: &[(i128, i128)] = &[
        (25, 100), (19, 100), (31, 100), (12, 100), (37, 100), (6, 100),
        (44, 100), (53, 100), (65, 100), (3, 100),
    ];
    let mesh = if spec.use_volume {
        Some(if spec.use_octahedron { Mesh::octahedron(5) } else { Mesh::cube(3) })
    } else {
        None
    };
    let root: Box5 = [spec.ua, spec.aa, spec.ub, spec.ab, spec.gam];
    let weights: [i128; 5] = [4, 5, 4, 5, 2];
    let bc_a = spec.d_prev_a.map(|p| p.3).unwrap_or(0);
    let bc_b = spec.d_prev_b.map(|p| p.3).unwrap_or(0);

    let eval_cell = |b: &Box5| -> Option<(u8, Option<i128>)> {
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

        let pa = if spec.a_is_direct_r {
            make_pivot_r(8, spec.da, ua0, ua1, aa0, aa1)
        } else {
            make_pivot_a(8, spec.da, ua0, ua1, aa0, aa1)
        };
        let pb = make_pivot_a(4, spec.db, ub0, ub1, ab0, ab1);

        if support_neg_third_empty(&pa) {
            return Some((0u8, None));
        }
        if let Some((dl, dh, sh, _)) = spec.d_prev_a {
            if spec.name.starts_with("z41low_L3") && ua1 <= 0 {
                if z41lower_r3_clip_empty(pa.rlo, ua1, pa.arc.shi, spec.use_octahedron) {
                    return Some((0u8, None));
                }
            } else if pred_clip_empty(&pa, dl, dh, sh) {
                return Some((0u8, None));
            }
        }
        if let Some((dl, dh, sh, _)) = spec.d_prev_b {
            if pred_clip_empty(&pb, dl, dh, sh) {
                return Some((0u8, None));
            }
        }
        if let Some(gap) = plane_test_s48(&pa, &pb, g0, g1, spec.ball_factor, bc_a, bc_b, &fan, tilts, 12, true) {
            return Some((1u8, Some(gap)));
        }
        if let Some(gap) = plane_test_s48(&pb, &pa, g0, g1, spec.ball_factor, bc_b, bc_a, &fan, tilts, 12, true) {
            return Some((1u8, Some(gap)));
        }
        if let Some(ref m) = mesh {
            if let Some(mg) = volume_test_mesh(&pa, &pb, g0, g1, spec.ball_factor, m, 12, spec.strict_vol) {
                return Some((2u8, Some(mg)));
            }
        }
        None
    };

    if n_threads <= 1 {
        let st = cover_box5(root, weights, max_nodes, min_width_b, eval_cell);
        return CaseReport::from_cover(spec.name, st, format!("L{}xS{} vol={}", spec.da, spec.db, spec.use_volume));
    }

    let width0 = [
        root[0].1 - root[0].0,
        root[1].1 - root[1].0,
        root[2].1 - root[2].0,
        root[3].1 - root[3].0,
        root[4].1 - root[4].0,
    ];
    let mut frontier: std::collections::VecDeque<Box5> = std::collections::VecDeque::new();
    frontier.push_back(root);
    let mut pre = CoverStats { ok: true, ..Default::default() };
    let target_shards = 32usize;
    while !frontier.is_empty() && frontier.len() < target_shards {
        let b = frontier.pop_front().unwrap();
        pre.nodes += 1;
        if pre.nodes > max_nodes {
            pre.ok = false;
            pre.unresolved = Some(b);
            break;
        }
        if let Some((kind, gap)) = eval_cell(&b) {
            match kind {
                0 => pre.leaves_infeas += 1,
                1 => pre.leaves_sec += 1,
                _ => pre.leaves_vol += 1,
            }
            if let Some(g) = gap {
                pre.min_gap = Some(match pre.min_gap {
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
            if w0 == 0 || w <= min_width_b {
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
            pre.ok = false;
            pre.unresolved = Some(b);
            break;
        };
        let (l, h) = b[k];
        let m = l + (h - l) / 2;
        let mut c1 = b;
        c1[k] = (l, m);
        let mut c2 = b;
        c2[k] = (m, h);
        frontier.push_back(c1);
        frontier.push_back(c2);
    }

    if !pre.ok || frontier.is_empty() {
        if pre.ok {
            pre.assert_tree_invariant();
        }
        return CaseReport::from_cover(
            spec.name,
            pre,
            format!("L{}xS{} vol={} shards=0 threads={}", spec.da, spec.db, spec.use_volume, n_threads),
        );
    }

    let shards: Vec<Box5> = frontier.into_iter().collect();
    let n_shards = shards.len();
    let n_workers = n_threads.max(1).min(n_shards);
    let next_idx = std::sync::atomic::AtomicUsize::new(0);
    let mut results: Vec<CoverStats> = Vec::with_capacity(n_shards);
    let res_mutex = std::sync::Mutex::new(&mut results);
    let eval_ref = &eval_cell;
    let per_shard_cap = max_nodes;

    std::thread::scope(|scope| {
        for _ in 0..n_workers {
            let next_ref = &next_idx;
            let shards_ref = &shards;
            let mutex_ref = &res_mutex;
            scope.spawn(move || loop {
                let idx = next_ref.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
                if idx >= shards_ref.len() {
                    break;
                }
                let st = crate::tpk::cover_box5_with_w0(
                    shards_ref[idx],
                    width0,
                    weights,
                    per_shard_cap,
                    min_width_b,
                    |bx| eval_ref(bx),
                );
                mutex_ref.lock().unwrap().push(st);
            });
        }
    });

    let mut agg = pre;
    for st in &results {
        if st.ok {
            st.assert_tree_invariant();
        } else {
            agg.ok = false;
            if agg.unresolved.is_none() {
                agg.unresolved = st.unresolved;
            }
        }
        agg.nodes += st.nodes;
        agg.leaves_infeas += st.leaves_infeas;
        agg.leaves_sec += st.leaves_sec;
        agg.leaves_vol += st.leaves_vol;
        if let Some(g) = st.min_gap {
            agg.min_gap = Some(match agg.min_gap {
                None => g,
                Some(prev) => prev.min(g),
            });
        }
    }
    if agg.ok {
        agg.assert_tree_invariant();
    }
    CaseReport::from_cover(
        spec.name,
        agg,
        format!("L{}xS{} vol={} shards={} threads={}", spec.da, spec.db, spec.use_volume, n_shards, n_workers),
    )
}

pub fn meridian_specs_group(group: &str) -> Vec<MeridianSpec> {
    let br = |n: i128, d: i128| (box_rat_lo(n, d), box_rat_hi(n, d));
    let bi = |n0: i128, n1: i128, d: i128| (box_rat_lo(n0, d), box_rat_hi(n1, d));
    let p23 = Some(prev_2_3(8944, 10000));
    let p08 = Some(prev_0_8(1333, 1000));
    let _ = br;
    match group {
        "z41meridian" => vec![
            MeridianSpec { name: "z41C_d2_S2", da: 2, db: 2, ua: bi(-334, 100, 1000), aa: bi(616, 1000, 1000), a_is_direct_r: false, ub: bi(0, 800, 1000), ab: bi(780, 1000, 1000), gam: bi(-1, 1, 1), ball_factor: S, d_prev_a: None, d_prev_b: None, use_octahedron: false, use_volume: false, strict_vol: true },
            MeridianSpec { name: "z41C_d2_S3", da: 2, db: 3, ua: bi(-334, 100, 1000), aa: bi(616, 1000, 1000), a_is_direct_r: false, ub: bi(-1, 1, 1), ab: bi(780, 1000, 1000), gam: bi(-1, 1, 1), ball_factor: rat_hi(1125, 1000), d_prev_a: None, d_prev_b: p08, use_octahedron: false, use_volume: false, strict_vol: true },
            MeridianSpec { name: "z41C_r2_S2", da: 2, db: 2, ua: bi(100, 800, 1000), aa: bi(616, 780, 1000), a_is_direct_r: false, ub: bi(0, 800, 1000), ab: bi(780, 1000, 1000), gam: bi(-1, 1, 1), ball_factor: S, d_prev_a: None, d_prev_b: None, use_octahedron: false, use_volume: false, strict_vol: true },
            MeridianSpec { name: "z41C_r2_S3", da: 2, db: 3, ua: bi(100, 800, 1000), aa: bi(616, 780, 1000), a_is_direct_r: false, ub: bi(-1, 1, 1), ab: bi(780, 1000, 1000), gam: bi(-1, 1, 1), ball_factor: rat_hi(1125, 1000), d_prev_a: None, d_prev_b: p08, use_octahedron: false, use_volume: false, strict_vol: true },
            MeridianSpec { name: "z41C_r3_S2", da: 3, db: 2, ua: bi(-1000, 800, 1000), aa: bi(616, 780, 1000), a_is_direct_r: false, ub: bi(0, 800, 1000), ab: bi(780, 1000, 1000), gam: bi(-1, 1, 1), ball_factor: rat_hi(1125, 1000), d_prev_a: p08, d_prev_b: None, use_octahedron: false, use_volume: false, strict_vol: true },
            MeridianSpec { name: "z41C_r3_S3", da: 3, db: 3, ua: bi(-1000, 800, 1000), aa: bi(616, 780, 1000), a_is_direct_r: false, ub: bi(-1, 1, 1), ab: bi(780, 1000, 1000), gam: bi(-1, 1, 1), ball_factor: rat_hi(1125, 1000), d_prev_a: p08, d_prev_b: p08, use_octahedron: false, use_volume: false, strict_vol: true },
            MeridianSpec { name: "z41C_r4_S2", da: 4, db: 2, ua: bi(-1, 1, 1), aa: bi(616, 780, 1000), a_is_direct_r: false, ub: bi(0, 800, 1000), ab: bi(780, 1000, 1000), gam: bi(-1, 1, 1), ball_factor: rat_hi(1170, 1000), d_prev_a: p08, d_prev_b: None, use_octahedron: false, use_volume: false, strict_vol: true },
            MeridianSpec { name: "z41C_r4_S3", da: 4, db: 3, ua: bi(-1, 1, 1), aa: bi(616, 780, 1000), a_is_direct_r: false, ub: bi(-1, 1, 1), ab: bi(780, 1000, 1000), gam: bi(-1, 1, 1), ball_factor: rat_hi(1170, 1000), d_prev_a: p08, d_prev_b: p08, use_octahedron: false, use_volume: false, strict_vol: true },
        ],
        "z41long" => vec![
            MeridianSpec { name: "z41G_L5_S2", da: 5, db: 2, ua: bi(-1000, 800, 1000), aa: bi(333333, 1_000_000, 1_000_000), a_is_direct_r: true, ub: bi(0, 800, 1000), ab: bi(780, 1000, 1000), gam: bi(-1, 1, 1), ball_factor: rat_hi(1250, 1000), d_prev_a: p08, d_prev_b: None, use_octahedron: false, use_volume: false, strict_vol: true },
            MeridianSpec { name: "z41G_L5_S3", da: 5, db: 3, ua: bi(-1000, 800, 1000), aa: bi(333333, 1_000_000, 1_000_000), a_is_direct_r: true, ub: bi(-1, 1, 1), ab: bi(780, 1000, 1000), gam: bi(-1, 1, 1), ball_factor: rat_hi(1250, 1000), d_prev_a: p08, d_prev_b: p08, use_octahedron: false, use_volume: false, strict_vol: true },
            MeridianSpec { name: "z41G_L6_S2", da: 6, db: 2, ua: bi(-1000, 800, 1000), aa: bi(333333, 1_000_000, 1_000_000), a_is_direct_r: true, ub: bi(0, 800, 1000), ab: bi(780, 1000, 1000), gam: bi(-1, 1, 1), ball_factor: rat_hi(1250, 1000), d_prev_a: p08, d_prev_b: None, use_octahedron: false, use_volume: false, strict_vol: true },
            MeridianSpec { name: "z41G_L6_S3", da: 6, db: 3, ua: bi(-1000, 800, 1000), aa: bi(333333, 1_000_000, 1_000_000), a_is_direct_r: true, ub: bi(-1, 1, 1), ab: bi(780, 1000, 1000), gam: bi(-1, 1, 1), ball_factor: rat_hi(1250, 1000), d_prev_a: p08, d_prev_b: p08, use_octahedron: false, use_volume: false, strict_vol: true },
        ],
        "z41wide" => vec![
            MeridianSpec { name: "z41I_L2_S2", da: 2, db: 2, ua: bi(100000, 666667, 1_000_000), aa: bi(780, 1000, 1000), a_is_direct_r: false, ub: bi(0, 800, 1000), ab: bi(780, 1000, 1000), gam: bi(-500, 1000, 1000), ball_factor: S, d_prev_a: None, d_prev_b: None, use_octahedron: false, use_volume: true, strict_vol: true },
            MeridianSpec { name: "z41I_L2_S3", da: 2, db: 3, ua: bi(100000, 666667, 1_000_000), aa: bi(780, 1000, 1000), a_is_direct_r: false, ub: bi(-1000, 800, 1000), ab: bi(780, 1000, 1000), gam: bi(-500, 1000, 1000), ball_factor: rat_hi(1125, 1000), d_prev_a: None, d_prev_b: p08, use_octahedron: false, use_volume: true, strict_vol: true },
            MeridianSpec { name: "z41I_L3_S2", da: 3, db: 2, ua: bi(-1000, 800, 1000), aa: bi(616, 1000, 1000), a_is_direct_r: false, ub: bi(0, 800, 1000), ab: bi(780, 1000, 1000), gam: bi(-500, 1000, 1000), ball_factor: rat_hi(1250, 1000), d_prev_a: p23, d_prev_b: None, use_octahedron: false, use_volume: true, strict_vol: true },
            MeridianSpec { name: "z41I_L3_S3", da: 3, db: 3, ua: bi(-1000, 800, 1000), aa: bi(616, 1000, 1000), a_is_direct_r: false, ub: bi(-1000, 800, 1000), ab: bi(780, 1000, 1000), gam: bi(-500, 1000, 1000), ball_factor: rat_hi(1250, 1000), d_prev_a: p23, d_prev_b: p08, use_octahedron: false, use_volume: true, strict_vol: true },
            MeridianSpec { name: "z41I_L4_S2", da: 4, db: 2, ua: bi(-1000, 800, 1000), aa: bi(616, 1000, 1000), a_is_direct_r: false, ub: bi(0, 800, 1000), ab: bi(780, 1000, 1000), gam: bi(-500, 1000, 1000), ball_factor: rat_hi(1250, 1000), d_prev_a: p08, d_prev_b: None, use_octahedron: true, use_volume: true, strict_vol: true },
            MeridianSpec { name: "z41I_L4_S3", da: 4, db: 3, ua: bi(-1000, 800, 1000), aa: bi(616, 1000, 1000), a_is_direct_r: false, ub: bi(-1000, 800, 1000), ab: bi(780, 1000, 1000), gam: bi(-500, 1000, 1000), ball_factor: rat_hi(1250, 1000), d_prev_a: p08, d_prev_b: p08, use_octahedron: true, use_volume: true, strict_vol: true },
        ],
        "z41L" => vec![
            MeridianSpec { name: "z41L_L4_S2", da: 4, db: 2, ua: bi(-1000, 800, 1000), aa: bi(616, 1000, 1000), a_is_direct_r: false, ub: bi(0, 800, 1000), ab: bi(780, 1000, 1000), gam: bi(-840, -500, 1000), ball_factor: rat_hi(1250, 1000), d_prev_a: p08, d_prev_b: None, use_octahedron: true, use_volume: true, strict_vol: true },
            MeridianSpec { name: "z41L_L4_S3", da: 4, db: 3, ua: bi(-1000, 800, 1000), aa: bi(616, 1000, 1000), a_is_direct_r: false, ub: bi(-1000, 800, 1000), ab: bi(780, 1000, 1000), gam: bi(-840, -500, 1000), ball_factor: rat_hi(1250, 1000), d_prev_a: p08, d_prev_b: p08, use_octahedron: true, use_volume: true, strict_vol: true },
        ],
        "h42radius" => vec![
            MeridianSpec { name: "h42rad_L4_S2", da: 4, db: 2, ua: bi(-1, 1, 1), aa: bi(616, 800, 1000), a_is_direct_r: false, ub: bi(0, 800, 1000), ab: bi(780, 1000, 1000), gam: bi(-1, 1, 1), ball_factor: rat_hi(1335, 1000), d_prev_a: p23, d_prev_b: None, use_octahedron: false, use_volume: true, strict_vol: true },
            MeridianSpec { name: "h42rad_L4_S3", da: 4, db: 3, ua: bi(-1, 1, 1), aa: bi(616, 800, 1000), a_is_direct_r: false, ub: bi(-1000, 800, 1000), ab: bi(780, 1000, 1000), gam: bi(-1, 1, 1), ball_factor: rat_hi(1335, 1000), d_prev_a: p23, d_prev_b: p08, use_octahedron: false, use_volume: true, strict_vol: true },
            MeridianSpec { name: "h42rad_L3_S2", da: 3, db: 2, ua: bi(-1_000_000, 666_667, 1_000_000), aa: bi(616, 800, 1000), a_is_direct_r: false, ub: bi(0, 800, 1000), ab: bi(780, 1000, 1000), gam: bi(-1, 1, 1), ball_factor: rat_hi(1250, 1000), d_prev_a: p23, d_prev_b: None, use_octahedron: false, use_volume: true, strict_vol: true },
            MeridianSpec { name: "h42rad_L3_S3", da: 3, db: 3, ua: bi(-1_000_000, 666_667, 1_000_000), aa: bi(616, 800, 1000), a_is_direct_r: false, ub: bi(-1000, 800, 1000), ab: bi(780, 1000, 1000), gam: bi(-1, 1, 1), ball_factor: rat_hi(1250, 1000), d_prev_a: p23, d_prev_b: p08, use_octahedron: false, use_volume: true, strict_vol: true },
            MeridianSpec { name: "h42rad_L5_S2", da: 5, db: 2, ua: bi(-1000, 800, 1000), aa: bi(333333, 1_000_000, 1_000_000), a_is_direct_r: true, ub: bi(0, 800, 1000), ab: bi(780, 1000, 1000), gam: bi(-1, 1, 1), ball_factor: rat_hi(1374, 1000), d_prev_a: p23, d_prev_b: None, use_octahedron: false, use_volume: false, strict_vol: true },
            MeridianSpec { name: "h42rad_L5_S3", da: 5, db: 3, ua: bi(-1000, 800, 1000), aa: bi(333333, 1_000_000, 1_000_000), a_is_direct_r: true, ub: bi(-1000, 800, 1000), ab: bi(780, 1000, 1000), gam: bi(-1, 1, 1), ball_factor: rat_hi(1374, 1000), d_prev_a: p23, d_prev_b: p08, use_octahedron: false, use_volume: false, strict_vol: true },
            MeridianSpec { name: "h42rad_L6_S2", da: 6, db: 2, ua: bi(-1000, 800, 1000), aa: bi(333333, 1_000_000, 1_000_000), a_is_direct_r: true, ub: bi(0, 800, 1000), ab: bi(780, 1000, 1000), gam: bi(-1, 1, 1), ball_factor: rat_hi(1374, 1000), d_prev_a: p08, d_prev_b: None, use_octahedron: false, use_volume: false, strict_vol: true },
            MeridianSpec { name: "h42rad_L6_S3", da: 6, db: 3, ua: bi(-1000, 800, 1000), aa: bi(333333, 1_000_000, 1_000_000), a_is_direct_r: true, ub: bi(-1000, 800, 1000), ab: bi(780, 1000, 1000), gam: bi(-1, 1, 1), ball_factor: rat_hi(1374, 1000), d_prev_a: p08, d_prev_b: p08, use_octahedron: false, use_volume: false, strict_vol: true },
        ],
        "z41lower" => vec![
            MeridianSpec { name: "z41low_L3_S2", da: 3, db: 2, ua: bi(-300, -50, 1000), aa: bi(800, 1000, 1000), a_is_direct_r: false, ub: bi(0, 800, 1000), ab: bi(780, 1000, 1000), gam: bi(-1000, -500, 1000), ball_factor: rat_hi(1250, 1000), d_prev_a: p23, d_prev_b: None, use_octahedron: false, use_volume: true, strict_vol: true },
            MeridianSpec { name: "z41low_L3_S3", da: 3, db: 3, ua: bi(-300, 0, 1000), aa: bi(800, 1000, 1000), a_is_direct_r: false, ub: bi(-76, 800, 1000), ab: bi(780, 1000, 1000), gam: bi(-1000, -500, 1000), ball_factor: rat_hi(1250, 1000), d_prev_a: p23, d_prev_b: p08, use_octahedron: false, use_volume: true, strict_vol: true },
        ],
        "z41MN" => vec![
            MeridianSpec { name: "z41MN_L4_S2", da: 4, db: 2, ua: bi(-1_000_000, 666_667, 1_000_000), aa: bi(800, 1000, 1000), a_is_direct_r: false, ub: bi(0, 800, 1000), ab: bi(780, 1000, 1000), gam: bi(-500, 1000, 1000), ball_factor: rat_hi(1335, 1000), d_prev_a: p23, d_prev_b: None, use_octahedron: false, use_volume: true, strict_vol: true },
            MeridianSpec { name: "z41MN_L4_S3", da: 4, db: 3, ua: bi(-1_000_000, 666_667, 1_000_000), aa: bi(800, 1000, 1000), a_is_direct_r: false, ub: bi(-1000, 800, 1000), ab: bi(780, 1000, 1000), gam: bi(-500, 1000, 1000), ball_factor: rat_hi(1335, 1000), d_prev_a: p23, d_prev_b: p08, use_octahedron: false, use_volume: true, strict_vol: true },
        ],
        _ => panic!("unknown meridian group {}", group),
    }
}

// ---------------------------------------------------------------- 4. K/O Azimuth, z41guard & z41extension

/// Official `spec48/z41mn_azimuth.md` depth schedules `(n, w, b, r, d)`.
#[derive(Clone, Copy, Debug)]
pub struct KoSchedule {
    pub n: i128,
    pub w: i128,
    pub b: i128,
    pub r: i128,
    pub d: usize,
}

pub const KO_SCHED_K_OCT: [KoSchedule; 5] = [
    KoSchedule { n: 7, w: 85, b: 90, r: 74, d: 2 },
    KoSchedule { n: 8, w: 65, b: 60, r: 45, d: 2 },
    KoSchedule { n: 9, w: 50, b: 45, r: 33, d: 3 },
    KoSchedule { n: 10, w: 47, b: 30, r: 23, d: 3 },
    KoSchedule { n: 11, w: 35, b: 25, r: 18, d: 4 },
];

pub const KO_SCHED_O_CUBE: [KoSchedule; 5] = [
    KoSchedule { n: 4, w: 60, b: 90, r: 70, d: 2 },
    KoSchedule { n: 5, w: 45, b: 53, r: 43, d: 2 },
    KoSchedule { n: 5, w: 38, b: 44, r: 36, d: 3 },
    KoSchedule { n: 6, w: 33, b: 34, r: 25, d: 3 },
    KoSchedule { n: 7, w: 26, b: 23, r: 17, d: 4 },
];

/// Exact `R`-knot table from `spec48/z41mn_azimuth.md`:
/// `1.000..1.780` by `step_r` (in thousandths), then `1.780, 1.850, 1.950, 2.070, 2.210, 2.350`.
pub fn ko_r_knots(step_r: i128) -> Vec<i128> {
    assert!(step_r > 0);
    let mut knots = Vec::new();
    let mut r = 1000i128;
    while r < 1780 {
        knots.push(r);
        r += step_r;
    }
    for &tail in &[1780i128, 1850, 1950, 2070, 2210, 2350] {
        if knots.last().copied() != Some(tail) {
            knots.push(tail);
        }
    }
    knots
}

/// Official `z41guard` exact rational domain & `H_i` scale verification (`spec48/z41mn_azimuth.md` Part B).
pub fn run_z41guard() -> (bool, String) {
    let mut ok = true;
    let mut msgs = Vec::new();

    // 1. S_3 at B <= -0.10: 0.9 * (0.6 + 0.8 * B) * H_3^up(B) < 0.78 * (1 + B^2) strictly
    let b_s3 = rat_lo(-10, 100);
    let (_, h3_s3_hi) = h_depth_enc(3, b_s3, b_s3);
    let lhs_s3 = mulu(mulu(rat_hi(9, 10), rat_hi(6, 10) + mulu(rat_lo(8, 10), b_s3)), h3_s3_hi);
    let rhs_s3 = muld(rat_lo(78, 100), S + muld(b_s3, b_s3));
    let s3_ok = lhs_s3 < rhs_s3;
    ok &= s3_ok;
    msgs.push(format!("S3@-0.10:{}", if s3_ok { "PASS" } else { "FAIL" }));

    // 2. S_3 at B = -0.076 (`z41lower.md`): 0.9*(0.6 + 0.8*(-0.076)) * H_3^up(-0.076) < 0.78*(1 + 0.076^2)
    let b_s3l = rat_lo(-76, 1000);
    let (_, h3_s3l_hi) = h_depth_enc(3, b_s3l, b_s3l);
    let lhs_s3l = mulu(mulu(rat_hi(9, 10), rat_hi(6, 10) + mulu(rat_lo(8, 10), b_s3l)), h3_s3l_hi);
    let rhs_s3l = muld(rat_lo(78, 100), S + muld(b_s3l, b_s3l));
    let s3l_ok = lhs_s3l < rhs_s3l;
    ok &= s3l_ok;
    msgs.push(format!("S3@-0.076:{}", if s3l_ok { "PASS" } else { "FAIL" }));

    // 3. L_3 at B = -0.313 (`z41lower.md`): (5/6)*(0.745356 + 2*(-0.313)/3) * H_3^up(-0.313) < 0.80*(1+0.313^2)
    let b_l3l = rat_lo(-313, 1000);
    let (_, h3_l3l_hi) = h_depth_enc(3, b_l3l, b_l3l);
    let fac_l3 = mulu(rat_hi(5, 6), rat_hi(745_357, 1_000_000) + mul_div_ceil_i128(2, b_l3l, 3));
    let lhs_l3l = mulu(fac_l3, h3_l3l_hi);
    let rhs_l3l = muld(rat_lo(80, 100), S + muld(b_l3l, b_l3l));
    let l3l_ok = lhs_l3l < rhs_l3l;
    ok &= l3l_ok;
    msgs.push(format!("L3@-0.313:{}", if l3l_ok { "PASS" } else { "FAIL" }));

    // 4. H_i(B) bounds across all 5 arms + extended L_3 up to 1.101:
    //    Check global Q >= 1.280, and H_3(1.101) / 0.80 < 3.000 strictly.
    let q_min = rat_lo(128, 100);
    let q_max = rat_hi(300, 100);
    let mut h_ok = true;
    for arm in [KoArm::l2(), KoArm::l3(), KoArm::l3_ext(), KoArm::l4(), KoArm::s2(), KoArm::s3()] {
        let mut bi = mul_div_floor_i128(arm.b_lo, 1000, S);
        let bi_end = mul_div_ceil_i128(arm.b_hi, 1000, S);
        while bi <= bi_end {
            let b0 = rat_lo(bi, 1000).max(arm.b_lo);
            let b1 = rat_hi(bi + 10, 1000).min(arm.b_hi);
            if b0 <= b1 {
                let (h_lo, h_hi) = h_depth_enc(arm.depth, b0, b1);
                if h_lo < q_min {
                    h_ok = false;
                }
                if arm.label == "L3ext" && divu(h_hi, arm.a_min) >= q_max {
                    h_ok = false;
                }
            }
            bi += 10;
        }
    }
    ok &= h_ok;
    msgs.push(format!("H_bounds:{}", if h_ok { "PASS" } else { "FAIL" }));

    (ok, msgs.join(","))
}

#[derive(Clone, Copy, Debug)]
pub struct KoArm {
    pub label: &'static str,
    pub chain_len: u32, // 8 (L) or 4 (S)
    pub depth: u32,     // 2, 3, or 4
    pub m_mid: u32,     // 5 (L2), 4 (L3), 3 (L4), 1 (S2), 0 (S3)
    pub b_lo: i128,
    pub b_hi: i128,
    pub a_min: i128,
    pub d_prev_w: Option<(i128, i128, i128)>, // (d_prev, w_pred, s_pred) per COMMON_48_meridian.md §3
    pub ball_factor: i128,
}

impl KoArm {
    pub fn l2() -> Self {
        KoArm { label: "L2", chain_len: 8, depth: 2, m_mid: 5, b_lo: rat_lo(10, 100), b_hi: rat_hi(895, 1000), a_min: rat_lo(78, 100), d_prev_w: None, ball_factor: S }
    }
    pub fn l3() -> Self {
        KoArm { label: "L3", chain_len: 8, depth: 3, m_mid: 4, b_lo: rat_lo(-50, 100), b_hi: rat_hi(895, 1000), a_min: rat_lo(80, 100), d_prev_w: Some((rat_lo(2, 3), rat_hi(5, 6), rat_hi(745_357, 1_000_000))), ball_factor: rat_hi(125, 100) }
    }
    pub fn l3_ext() -> Self {
        KoArm { label: "L3ext", chain_len: 8, depth: 3, m_mid: 4, b_lo: rat_lo(894, 1000), b_hi: rat_hi(1101, 1000), a_min: rat_lo(80, 100), d_prev_w: Some((rat_lo(2, 3), rat_hi(5, 6), rat_hi(745_357, 1_000_000))), ball_factor: rat_hi(125, 100) }
    }
    pub fn l4() -> Self {
        KoArm { label: "L4", chain_len: 8, depth: 4, m_mid: 3, b_lo: rat_lo(-50, 100), b_hi: rat_hi(895, 1000), a_min: rat_lo(80, 100), d_prev_w: Some((rat_lo(2, 3), rat_hi(89, 100), rat_hi(745_357, 1_000_000))), ball_factor: rat_hi(1335, 1000) }
    }
    pub fn s2() -> Self {
        KoArm { label: "S2", chain_len: 4, depth: 2, m_mid: 1, b_lo: 0, b_hi: rat_hi(1334, 1000), a_min: rat_lo(78, 100), d_prev_w: None, ball_factor: S }
    }
    pub fn s3() -> Self {
        KoArm { label: "S3", chain_len: 4, depth: 3, m_mid: 0, b_lo: rat_lo(-10, 100), b_hi: rat_hi(1334, 1000), a_min: rat_lo(78, 100), d_prev_w: Some((rat_lo(4, 5), rat_hi(9, 10), rat_hi(3, 5))), ball_factor: rat_hi(1125, 1000) }
    }
}

/// Recover safe normalized radius interval `a_i in [l/H, h/L] cap [a_min, 1]` from `Q` bounds
/// `[q_lo, q_hi]` WITHOUT ever using predecessor loss as an `H_i` lower bound!
/// Guard assertion panics if `used_pred_loss_in_h` is true (mutation control target).
pub fn recover_a_interval_guarded(
    arm: &KoArm,
    b0: i128,
    b1: i128,
    k_lo: i128,
    k_hi: i128,
    used_pred_loss_in_h: bool,
) -> Option<(i128, i128)> {
    assert!(
        !used_pred_loss_in_h,
        "SAFETY GUARD: predecessor loss must NEVER be used as an H_i lower bound in meridian fallback!"
    );
    let (h_lo, h_hi) = h_depth_enc(arm.depth, b0, b1);
    let a_lo = divd(k_lo, h_hi.max(1)).max(arm.a_min);
    let a_hi = divu(k_hi, h_lo.max(1)).min(S);
    if a_lo > a_hi { None } else { Some((a_lo, a_hi)) }
}

/// Exact two-scaling positive-side 3D simplex upper bound (`z41final.md`):
///   `24 * int_P T_+ <= max_{x in {u0, u1}} (x/Q_0 + p + q R_1)^4 / (48 min(cs) x p q)`.
#[allow(clippy::too_many_arguments)]
pub fn outer_24_up_2scale(
    s0: i128,
    s1: i128,
    bp0: i128,
    bp1: i128,
    bm0: i128,
    bm1: i128,
    q_lo: i128,
    r_hi: i128,
    nu: i128,
    eps: i128,
) -> Option<i128> {
    if q_lo <= 0 || nu <= 0 || eps < 0 || eps >= S {
        return None;
    }
    let p = mul_div_floor_i128(nu, S + eps, 2 * S);
    let q = mul_div_floor_i128(nu, S - eps, 2 * S);
    if p <= 0 || q <= 0 {
        return None;
    }
    let p_hi = mul_div_ceil_i128(nu, S + eps, 2 * S);
    let q_hi = mul_div_ceil_i128(nu, S - eps, 2 * S);
    let u_lo = S - mulu(p_hi, bp1.max(0)) - mulu(p, bp1.min(0)) - mulu(q_hi, bm1.max(0)) - mulu(q, bm1.min(0));
    let u_hi = S - muld(p, bp0.max(0)) - muld(p_hi, bp0.min(0)) - muld(q, bm0.max(0)) - muld(q_hi, bm0.min(0));
    if u_lo <= 0 {
        return None;
    }
    let cs0 = muld(s0, sqd((S - mulu(s0, s0)).max(0)));
    let cs1 = muld(s1, sqd((S - mulu(s1, s1)).max(0)));
    let cs_lo = cs0.min(cs1);
    if cs_lo <= 0 {
        return None;
    }
    let pq_r1_hi = p_hi + mulu(q_hi, r_hi);
    let pq_lo = muld(p, q);
    let eval_x = |x: i128| -> i128 {
        let base = divu(x, q_lo) + pq_r1_hi;
        let b2 = U256::mul_u128_u128(base as u128, base as u128);
        let den_a = U256::mul_u128_u128(cs_lo as u128, x as u128);
        let den_b = U256::mul_u128_u128(2 * (S as u128), pq_lo as u128);
        if b2.bit_len() * 2 + S_BITS <= 255 && den_a.bit_len() + den_b.bit_len() <= 255 {
            // (24 / 48) * base^4 / (cs * x * p * q) = base^4 / (2 * cs * x * p * q)
            let num = b2.mul(b2).shl(S_BITS);
            let den = den_a.mul(den_b);
            num.div_ceil(den).to_u128_checked() as i128
        } else {
            let t1 = b2.mul(U256::from_u128(S as u128)).div_ceil(den_a);
            let t2 = b2.div_ceil(den_b);
            t1.mul(t2).to_u128_checked() as i128
        }
    };
    Some(eval_x(u_lo).max(eval_x(u_hi)))
}

/// Exact K/O per-arm vertex support upper bound for `arm` (`m_mid in {0, 1, 3, 4, 5}`),
/// including the `z41O2` `m = 0` penultimate displacement arc bound `J' = sqrt(x^2 + [C V + S W']_+^2)`.
#[allow(clippy::too_many_arguments)]
pub fn compute_ko_arm_support(
    mesh: &Mesh,
    arm: &KoArm,
    sigma: i128,
    b0: i128,
    b1: i128,
    s0: i128,
    s1: i128,
    arc: &AzArc,
    slab_j: (i128, i128),
    out: &mut [i128],
) {
    let n = mesh.pts.len();
    let d_env = arm.chain_len + 1 - arm.depth; // 7 (L2), 6 (L3), 5 (L4), 3 (S2), 2 (S3)
    let m = arm.m_mid;
    let c_lo = sqd((S - mulu(s1, s1)).max(0));
    let c_hi = squ((S - muld(s0, s0)).max(0));
    let s_f = S as f64;
    let p_step = S >> 8;
    let arc_cm = ((arc.c0_hi + arc.c1_hi) as f64) / (2.0 * s_f);
    let arc_sm = ((arc.s0_hi + arc.s1_hi) as f64) / (2.0 * s_f);

    let mut t0 = vec![0i128; n];
    let mut t1 = vec![0i128; n];
    let b_pts: [i128; 2] = if b0 == b1 { [b0, b0] } else { [b0, b1] };
    let n_b = if b0 == b1 { 1 } else { 2 };

    // Precompute tangent params for m >= 3
    let tangs_3: [(i128, i128, i128); 3] = [
        g_tangent_params(3, 72, 100),
        g_tangent_params(3, 85, 100),
        g_tangent_params(3, 95, 100),
    ];
    let tangs_4: [(i128, i128, i128); 3] = [
        g_tangent_params(4, 80, 100),
        g_tangent_params(4, 89, 100),
        g_tangent_params(4, 96, 100),
    ];
    let tangs_5: [(i128, i128, i128); 3] = [
        g_tangent_params(5, 86, 100),
        g_tangent_params(5, 92, 100),
        g_tangent_params(5, 97, 100),
    ];
    let tangs: &[(i128, i128, i128)] = match m {
        3 => &tangs_3,
        4 => &tangs_4,
        5 => &tangs_5,
        _ => &[],
    };

    for bi in 0..n_b {
        let b = b_pts[bi];
        let (a_lo, a_hi) = a_enc(b, b);
        let buf = if bi == 0 { &mut t0 } else { &mut t1 };
        for (idx, &(vx, vy, vz)) in mesh.pts.iter().enumerate() {
            let px = vx * S;
            let py = vy * S;
            let pz = vz * S;
            let e_lo = mesh.norms_lo[idx];
            let e_hi = mesh.norms_hi[idx];

            let cy_hi = if sigma * py >= 0 { mulu(c_hi, sigma * py) } else { mulu(c_lo, sigma * py) };
            let cy_lo = if sigma * py >= 0 { muld(c_lo, sigma * py) } else { muld(c_hi, sigma * py) };
            let sz_hi = if pz >= 0 { mulu(s1, pz) } else { mulu(s0, pz) };
            let sz_lo = if pz >= 0 { muld(s0, pz) } else { muld(s1, pz) };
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
            let j_hi = slab_j_up(px, py, pz, e_hi, slab_j.0, slab_j.1);

            if m == 0 {
                // z41O2 S_3 arc bound on last displacement:
                // max(0, B x + V, (B x + V + A * min(J, J')) / 2)
                let cv_sw = arc.dot_pos_up(v_lo, v_hi, w_lo, w_hi);
                let j_prime = norm2_hi(px, cv_sw);
                let j_use = j_hi.min(j_prime).min(e_hi);
                let bxv = (dot_hi).max(0);
                let last = ((bxv + mulu(a_hi, j_use) + 1) / 2).max(bxv);
                buf[idx] = last.min(h_all);
                continue;
            }

            let h_mid = mulu(mulu(a_hi, e_hi), c_up(m, cos_hi));
            let mut best_pen = h_all;
            let mut best_last = h_all;
            let a0_f = (arc_cm * (v_hi as f64) + arc_sm * (w_hi as f64)) / s_f;

            if m == 1 {
                let pk = hint_pk_for_quad(j_hi, a_hi, px, b, a0_f, arc_cm, s_f);
                let p = (pk as i128) * p_step;
                let xpb = (px + mulu(p, b)).abs().max((px + muld(p, b)).abs());
                let y0 = arc.dot_pos_up(v_lo + p, v_hi + p, w_lo, w_hi);
                let rad = norm2_hi(xpb, y0);
                let v5 = 2 * quad_div_ceil_rat(rad, 8 * (S as u128), pk);
                let v6 = quad_div_ceil_rat(j_hi + rad, 8 * (S as u128), pk);
                best_pen = best_pen.min(v5);
                best_last = best_last.min(v6);
            } else {
                for &(a_t_hi, _d_lo, d_hi) in tangs {
                    let g_hi = mulu(a_t_hi, a_hi);
                    let pk = hint_pk_for_quad(j_hi, g_hi, px, b, a0_f, arc_cm, s_f);
                    let p = (pk as i128) * p_step;
                    let xpb = (px + mulu(p, b)).abs().max((px + muld(p, b)).abs());
                    let y0 = arc.dot_pos_up(v_lo + p, v_hi + p, w_lo, w_hi);
                    let rad = norm2_hi(xpb, y0);
                    let pg = mulu(p, g_hi);
                    // L_m(J) <= (d_hi / (8 p)) * (J + p * a_t * A + sqrt((x + p B)^2 + [C(V+p)+SW']_+^2))^2
                    let den_u = 8 * (S as u128);
                    let v5 = 2 * mulu(d_hi, quad_div_ceil_rat((pg + rad).max(0), den_u, pk));
                    let v6 = mulu(d_hi, quad_div_ceil_rat((j_hi + pg + rad).max(0), den_u, pk));
                    if v5 < best_pen { best_pen = v5; }
                    if v6 < best_last { best_last = v6; }
                }
            }
            buf[idx] = h_mid.max(best_pen).max(best_last).min(h_all);
        }
    }
    if n_b == 1 {
        out[..n].copy_from_slice(&t0[..n]);
    } else {
        for i in 0..n {
            out[i] = t0[i].max(t1[i]);
        }
    }
}

#[derive(Clone, Copy, Debug)]
pub struct KoPairSpec {
    pub name: &'static str,
    pub arm_p: KoArm,
    pub arm_m: KoArm,
    pub s0: i128,
    pub s1: i128,
    pub q0: i128,
    pub q1: i128,
    pub r0: i128,
    pub r1: i128,
    pub nu: i128,
    pub eps: i128,
    pub cap_ratio: i128, // scaled by 10^9, strict '>'
}

/// Evaluate a single K/O pair box (with `m_hi_scale_pct = 100` for proofs; `< 100` only for mutation test).
pub fn eval_ko_box(
    spec: &KoPairSpec,
    mesh: &Mesh,
    s0: i128,
    s1: i128,
    bp0: i128,
    bp1: i128,
    bm0: i128,
    bm1: i128,
    q0: i128,
    q1: i128,
    r0: i128,
    r1: i128,
    m_hi_scale_pct: i128,
    fan: &Fan,
    tilts: &[(i128, i128)],
) -> Option<i128> {
    let (hp0, hp1) = h_depth_enc(spec.arm_p.depth, bp0, bp1);
    let (hm0, hm1) = h_depth_enc(spec.arm_m.depth, bm0, bm1);
    let qp_lo = muld(hp0, S).max(q0);
    let qp_hi = divu(hp1, spec.arm_p.a_min).min(q1);
    let qm_lo = muld(hm0, S).max(muld(q0, r0));
    let qm_hi = divu(hm1, spec.arm_m.a_min).min(mulu(q1, r1));
    if qp_lo > qp_hi || qm_lo > qm_hi {
        return Some(spec.cap_ratio + 1); // infeasible
    }
    let Some(m_raw) = outer_24_up_2scale(s0, s1, bp0, bp1, bm0, bm1, q0, r1, spec.nu, spec.eps) else {
        return None;
    };
    let m_hi = (m_raw * m_hi_scale_pct) / 100;
    if m_hi <= 0 {
        return None;
    }
    // Check 4 quadrants x 2 J-slabs conservatively
    let nv = mesh.pts.len();
    let mut sp = vec![0i128; nv];
    let mut sm = vec![0i128; nv];
    let inv_r = divu(S, r0.max(1));
    let mut worst_ratio = i128::MAX;
    for &sign_c in &[-1i128, 1] {
        for &(u0, u1) in &[(-S, 0), (0, S)] {
            let arc = AzArc::from_u(sign_c, u0, u1);
            compute_ko_arm_support(mesh, &spec.arm_p, 1, bp0, bp1, s0, s1, &arc, (-S, S), &mut sp);
            compute_ko_arm_support(mesh, &spec.arm_m, -1, bm0, bm1, s0, s1, &arc, (-S, S), &mut sm);
            let mut lam = vec![0i128; nv];
            let mut mm = vec![0i128; nv];
            let kap_p = spec.arm_p.ball_factor;
            let kap_m = spec.arm_m.ball_factor;
            let kap = kap_p.max(kap_m);
            let c_lo = sqd((S - mulu(s1, s1)).max(0));
            let c_hi = squ((S - muld(s0, s0)).max(0));
            for i in 0..nv {
                let (vx, vy, vz) = mesh.pts[i];
                let px = vx * S;
                let py = vy * S;
                let pz = vz * S;
                let e_hi = mesh.norms_hi[i];
                let h_early = mulu(q1, mul_div_ceil_i128(kap, px + e_hi, 2 * S));
                // COMMON_48_meridian.md §3 predecessor bound for x <= 0:
                // Q_* * w_pred * (d * x + sqrt(1 - d^2) * sqrt(y^2 + z^2))_+
                let mut h_pred = 0i128;
                if px <= 0 {
                    let (_, vy_i, vz_i) = mesh.pts[i];
                    let r_yz = norm2_hi(vy_i * S, vz_i * S);
                    if let Some((dp, wp, sp_r)) = spec.arm_p.d_prev_w {
                        let dot_p = (muld(dp, px) + mulu(sp_r, r_yz)).max(0);
                        h_pred = h_pred.max(mulu(q1, mulu(wp, dot_p)));
                    }
                    if let Some((dp, wp, sp_r)) = spec.arm_m.d_prev_w {
                        let dot_m = (muld(dp, px) + mulu(sp_r, r_yz)).max(0);
                        h_pred = h_pred.max(mulu(inv_r, mulu(q1, mulu(wp, dot_m))));
                    }
                }
                let h_m = mulu(inv_r, sm[i]);
                let h_sup = h_early.max(h_pred).max(sp[i]).max(h_m).max(1);
                let l = (S2 / h_sup).min(12 * S);
                let sz_hi = if pz >= 0 { mulu(s1, pz) } else { mulu(s0, pz) };
                let c_py_hi = if py >= 0 { mulu(c_hi, py) } else { mulu(c_lo, py) };
                let c_py_lo = if py >= 0 { muld(c_lo, py) } else { muld(c_hi, py) };
                let eps_c_py_hi = if spec.eps >= 0 {
                    mulu(spec.eps, c_py_hi)
                } else {
                    mulu(spec.eps, c_py_lo)
                };
                let t_up = px + mulu(spec.nu, sz_hi + eps_c_py_hi);
                lam[i] = l;
                mm[i] = mul_div_floor_i128(l, -t_up, S);
            }
            let mut n_lo: i128 = 0;
            for (&(i, j, k), &d) in mesh.tris.iter().zip(mesh.dets.iter()) {
                let smm = mm[i] + mm[j] + mm[k];
                if smm > 0 {
                    let t1 = (d as u128) * (lam[i] as u128);
                    let t2 = (t1 * (lam[j] as u128)) >> S_BITS;
                    let t3 = (t2 * (lam[k] as u128)) >> S_BITS;
                    let t4 = (t3 * (smm as u128)) >> S_BITS;
                    n_lo += t4 as i128;
                }
            }
            let ratio = scaled_ratio_floor(n_lo, m_hi, 1_000_000_000);
            if ratio <= spec.cap_ratio {
                // Local meridian fallback (strictly guarded against pred-loss H_i!)
                if let (Some((ap0, ap1)), Some((am0, am1))) = (
                    recover_a_interval_guarded(&spec.arm_p, bp0, bp1, qp_lo, qp_hi, false),
                    recover_a_interval_guarded(&spec.arm_m, bm0, bm1, qm_lo, qm_hi, false),
                ) {
                    let (ap_lo, ap_hi) = a_enc(bp0, bp1);
                    let (am_lo, am_hi) = a_enc(bm0, bm1);
                    let ua0 = divd(bp0, if bp0 >= 0 { ap_hi } else { ap_lo }).max(-S);
                    let ua1 = divu(bp1, if bp1 >= 0 { ap_lo } else { ap_hi }).min(S);
                    let ub0 = divd(bm0, if bm0 >= 0 { am_hi } else { am_lo }).max(-S);
                    let ub1 = divu(bm1, if bm1 >= 0 { am_lo } else { am_hi }).min(S);
                    let g0 = (2 * muld(s0, s0) - S).max(-S);
                    let g1 = (2 * mulu(s1, s1) - S).min(S);
                    let pa = make_pivot_a(spec.arm_p.chain_len, spec.arm_p.depth, ua0, ua1, ap0, ap1);
                    let pb = make_pivot_a(spec.arm_m.chain_len, spec.arm_m.depth, ub0, ub1, am0, am1);
                    if plane_test_s48(&pa, &pb, g0, g1, kap, 0, 0, fan, tilts, 12, true).is_some()
                        || plane_test_s48(&pb, &pa, g0, g1, kap, 0, 0, fan, tilts, 12, true).is_some()
                    {
                        continue;
                    }
                }
                return None;
            }
            if ratio < worst_ratio {
                worst_ratio = ratio;
            }
        }
    }
    Some(worst_ratio)
}

pub fn ko_extension_specs() -> Vec<KoPairSpec> {
    let bands: [(i128, i128, &'static str); 4] = [
        (316, 330, "316_330"),
        (330, 352, "330_352"),
        (352, 406, "352_406"),
        (406, 500, "406_500"),
    ];
    let mut out = Vec::new();
    for &(s0n, s1n, _tag) in &bands {
        // Mode 41: L_3 is + arm, S_2 is - arm (`spec48/z41extension.md`)
        out.push(KoPairSpec {
            name: match s0n {
                316 => "z41ext_41_316_330",
                330 => "z41ext_41_330_352",
                352 => "z41ext_41_352_406",
                _ => "z41ext_41_406_500",
            },
            arm_p: KoArm::l3_ext(),
            arm_m: KoArm::s2(),
            s0: rat_lo(s0n, 1000),
            s1: rat_hi(s1n, 1000),
            q0: rat_lo(128, 100),
            q1: rat_hi(2565, 1000),
            r0: S,
            r1: rat_hi(235, 100),
            nu: rat_lo(50, 100),
            eps: rat_lo(20, 100),
            cap_ratio: 1_000_000_000,
        });
        // Mode 14: S_2 is + arm, L_3 is - arm (`spec48/z41extension.md`)
        out.push(KoPairSpec {
            name: match s0n {
                316 => "z41ext_14_316_330",
                330 => "z41ext_14_330_352",
                352 => "z41ext_14_352_406",
                _ => "z41ext_14_406_500",
            },
            arm_p: KoArm::s2(),
            arm_m: KoArm::l3_ext(),
            s0: rat_lo(s0n, 1000),
            s1: rat_hi(s1n, 1000),
            q0: rat_lo(128, 100),
            q1: rat_hi(2565, 1000),
            r0: S,
            r1: rat_hi(235, 100),
            nu: rat_lo(50, 100),
            eps: rat_lo(20, 100),
            cap_ratio: 1_000_000_000,
        });
    }
    out
}

pub fn ko_std_specs() -> Vec<KoPairSpec> {
    let pairs: [(KoArm, KoArm, i128, &'static str); 12] = [
        (KoArm::l2(), KoArm::s2(), 316, "ko_L2_S2"),
        (KoArm::s2(), KoArm::l2(), 316, "ko_S2_L2"),
        (KoArm::l2(), KoArm::s3(), 300, "ko_L2_S3"),
        (KoArm::s3(), KoArm::l2(), 300, "ko_S3_L2"),
        (KoArm::l3(), KoArm::s2(), 310, "ko_L3_S2"),
        (KoArm::s2(), KoArm::l3(), 310, "ko_S2_L3"),
        (KoArm::l3(), KoArm::s3(), 282, "ko_L3_S3"),
        (KoArm::s3(), KoArm::l3(), 282, "ko_S3_L3"),
        (KoArm::l4(), KoArm::s2(), 282, "ko_L4_S2"),
        (KoArm::s2(), KoArm::l4(), 282, "ko_S2_L4"),
        (KoArm::l4(), KoArm::s3(), 282, "ko_L4_S3"),
        (KoArm::s3(), KoArm::l4(), 282, "ko_S3_L4"),
    ];
    pairs
        .iter()
        .map(|&(arm_p, arm_m, s_min, name)| KoPairSpec {
            name,
            arm_p,
            arm_m,
            s0: rat_lo(s_min, 1000),
            s1: rat_hi(500, 1000),
            q0: rat_lo(128, 100),
            q1: rat_hi(2565, 1000),
            r0: S,
            r1: rat_hi(235, 100),
            nu: rat_lo(50, 100),
            eps: rat_lo(20, 100),
            cap_ratio: 1_000_000_000,
        })
        .collect()
}

/// Parallel box cover for a single `KoPairSpec` over `(B+, B-, s, Q, R)` using `std::thread::scope`.
/// Splits the initial `R`-interval across `ko_r_knots` (`spec48/z41mn_azimuth.md`) so every worker
/// handles disjoint closed sub-boxes and merges exact `CoverStats` preserving `nodes + 1 == 2 * leaves`.
pub fn run_ko_spec_par(
    spec: &KoPairSpec,
    m_hi_scale_pct: i128,
    max_nodes_per_shard: u64,
    n_threads: usize,
    use_cube: bool,
    sched_depth: usize,
) -> CaseReport {
    let sched = if use_cube {
        KO_SCHED_O_CUBE[sched_depth.min(4)]
    } else {
        KO_SCHED_K_OCT[sched_depth.min(4)]
    };
    let mesh = if use_cube {
        Mesh::cube(sched.n)
    } else {
        Mesh::octahedron(sched.n)
    };
    let fan = Fan::new(24, 6);
    let tilts: &[(i128, i128)] = &[(25, 100), (19, 100), (31, 100), (12, 100)];
    let min_w = box_rat_lo(1, 50_000);

    let r_knots = ko_r_knots(sched.r);
    let mut shards: Vec<Box5> = Vec::with_capacity(r_knots.len().saturating_sub(1));
    for w in r_knots.windows(2) {
        let rl = rat_lo(w[0], 1000).max(spec.r0);
        let rh = rat_hi(w[1], 1000).min(spec.r1);
        if rl <= rh {
            shards.push([
                (spec.arm_p.b_lo * (1 << 8), spec.arm_p.b_hi * (1 << 8)),
                (spec.arm_m.b_lo * (1 << 8), spec.arm_m.b_hi * (1 << 8)),
                (spec.s0 * (1 << 8), spec.s1 * (1 << 8)),
                (spec.q0 * (1 << 8), spec.q1 * (1 << 8)),
                (rl * (1 << 8), rh * (1 << 8)),
            ]);
        }
    }
    if shards.is_empty() {
        return CaseReport {
            name: spec.name,
            ok: false,
            detail: "empty R-shard list".to_string(),
            ..Default::default()
        };
    }

    let n_workers = n_threads.max(1).min(shards.len());
    let next_idx = std::sync::atomic::AtomicUsize::new(0);
    let mut results: Vec<CoverStats> = Vec::with_capacity(shards.len());
    let res_mutex = std::sync::Mutex::new(&mut results);

    std::thread::scope(|scope| {
        for _ in 0..n_workers {
            let next_ref = &next_idx;
            let shards_ref = &shards;
            let mesh_ref = &mesh;
            let fan_ref = &fan;
            let mutex_ref = &res_mutex;
            scope.spawn(move || {
                loop {
                    let idx = next_ref.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
                    if idx >= shards_ref.len() {
                        break;
                    }
                    let root = shards_ref[idx];
                    let st = cover_box5(root, [2, 2, 3, 2, 2], max_nodes_per_shard, min_w, |b| {
                        eval_ko_box(
                            spec,
                            mesh_ref,
                            b_lo(b[2].0),
                            b_hi(b[2].1),
                            b_lo(b[0].0),
                            b_hi(b[0].1),
                            b_lo(b[1].0),
                            b_hi(b[1].1),
                            b_lo(b[3].0),
                            b_hi(b[3].1),
                            b_lo(b[4].0),
                            b_hi(b[4].1),
                            m_hi_scale_pct,
                            fan_ref,
                            tilts,
                        )
                        .map(|r| (2u8, Some(r)))
                    });
                    mutex_ref.lock().unwrap().push(st);
                }
            });
        }
    });

    let mut agg = CoverStats { ok: true, ..Default::default() };
    for st in &results {
        st.assert_tree_invariant();
        agg.ok &= st.ok;
        agg.nodes += st.nodes;
        agg.leaves_infeas += st.leaves_infeas;
        agg.leaves_sec += st.leaves_sec;
        agg.leaves_vol += st.leaves_vol;
        if let Some(g) = st.min_gap {
            agg.min_gap = Some(match agg.min_gap {
                None => g,
                Some(prev) => prev.min(g),
            });
        }
    }
    CaseReport {
        name: spec.name,
        ok: agg.ok,
        nodes: agg.nodes,
        leaves: agg.total_leaves(),
        leaves_infeas: agg.leaves_infeas,
        leaves_sec: agg.leaves_sec,
        leaves_vol: agg.leaves_vol,
        min_margin: agg.min_gap,
        detail: format!(
            "{}x{} m_scale={}% shards={} threads={} {}({})",
            spec.arm_p.label,
            spec.arm_m.label,
            m_hi_scale_pct,
            shards.len(),
            n_workers,
            if use_cube { "cube" } else { "oct" },
            sched.n
        ),
    }
}

/// Depth-first box cover for a single `KoPairSpec` over `(B+, B-, s, Q, R)` (single-threaded wrapper).
pub fn run_ko_spec(spec: &KoPairSpec, m_hi_scale_pct: i128, max_nodes: u64) -> CaseReport {
    run_ko_spec_par(spec, m_hi_scale_pct, max_nodes, 1, false, 0)
}
