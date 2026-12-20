//! Clean-room exact `i128`/`U256` sheared-section provers for `h42chord` (`h42M`/`h42N`)
//! and `h42bridge` (`h42Q`/`h42R`) (`S48k` exclusions 8 & 9).
//!
//! Features:
//!   - Arbitrary `(beta, eps, t_max)` sheared frame `X_sigma(t, h) = (-t - sigma eps h) J + sigma h D`
//!   - Exact prefix-ball verification (`B_L`, `B_S`) and pole support checks `r m G_j(min(1, p/m)) <= 1`
//!   - Weighted secant lower bound lemma:
//!       `N_sec = min(sum omega_i P_i, min_j sum omega_i min(P_i, L_j(t_i)))`
//!     with explicit unit-testable `drop_secant_idx` hook for adversarial mutation testing
//!   - Positive-side predecessor quadratic height `h_* = p d - sqrt(R^2 - z W^2)` (`L_4`, `S_3`)
//!     with mathematically verified conservative constants `(B_lo, B_hi, D_lo, C_lo)`
//!   - Short-2 predecessor row `(tau P - 2 + x)^2 >= (1 - tau^2)(Q - P^2)` (`h42bridge`)
//!   - Exact cubic sub-interval integral `(4/(sigma eps)) * int [(x + sigma eps H(x))_+^3 - x^3] dx`
//!     plus `x < 0` tail `eps^3 / ((r d)^4 (1 - eps v/d))`
//!   - Per-arm budget trees with strict Decision 6 inequality (`N_S - 8 M_S > T`, `N_L - 8 M_L > -T`)
//!     and complete binary tree invariant (`nodes + 1 == 2 * leaves`).
//!
//! Zero floating point is used in any deciding comparison.

use crate::gm::{
    c_up, divd, divu, g3_enc, g4_enc, muld, mulu, norm2_hi, rat_hi, rat_lo, sqd, squ, S,
};
use crate::u256::{div_ceil_i128, div_floor_i128, mul_div_floor_i128};

#[derive(Clone, Copy, Debug)]
pub struct PredConstants {
    pub b_lo: i128,
    pub b_hi: i128,
    pub d_lo: i128,
    pub c_lo: i128,
}

#[derive(Clone, Copy, Debug)]
pub struct ShearedConfig {
    pub name: &'static str,
    pub is_bridge: bool, // false = h42chord (M/N), true = h42bridge (Q/R)
    pub beta: i128,      // 0.85 (chord) or 1.0 (bridge)
    pub eps: i128,       // 0.24 (chord) or 0.25 (bridge)
    pub t_max: i128,     // 2.22 (chord) or 2.28 (bridge)
    pub z_bands: [(i128, i128); 4],
    pub t_budgets: [i128; 4], // scaled by S (e.g. 37.30 * S)
    pub pred_l: PredConstants,
    pub pred_s: Option<PredConstants>,
    pub n_t: usize,         // 37 (M), 38 (Q), 30 (N/R)
    pub weights: [i128; 3], // (4, 5, 14) for M/Q, (4, 6, 12) for N/R
    pub min_step: i128,     // 10^-4 for M/Q, 5*10^-5 for N/R
    pub max_nodes: u64,     // 900_000 for M/Q, 500_000 for N/R
}

pub fn chord_config() -> ShearedConfig {
    chord_config_mode(false)
}

pub fn chord_config_mode(is_n: bool) -> ShearedConfig {
    ShearedConfig {
        name: if is_n { "h42chord_N" } else { "h42chord_M" },
        is_bridge: false,
        beta: rat_lo(85, 100),
        eps: rat_lo(24, 100),
        t_max: rat_lo(222, 100),
        z_bands: [
            (0, rat_hi(2, 100)),
            (rat_lo(2, 100), rat_hi(4, 100)),
            (rat_lo(4, 100), rat_hi(6, 100)),
            (rat_lo(6, 100), rat_hi(8, 100)),
        ],
        t_budgets: [
            rat_lo(3730, 100),
            rat_lo(3815, 100),
            rat_lo(3900, 100),
            rat_lo(3985, 100),
        ],
        // Verified against exact derivative: B_exact=0.894427, D_exact=1.511905, C_max=0.509688
        pred_l: PredConstants {
            b_lo: rat_lo(8944, 10000),
            b_hi: rat_hi(8945, 10000),
            d_lo: rat_lo(15118, 10000),
            c_lo: rat_lo(5093, 10000),
        },
        // Verified: B_exact=1.333333, D_exact=1.851852, C_max=0.666852
        pred_s: Some(PredConstants {
            b_lo: rat_lo(1333, 1000),
            b_hi: rat_hi(1334, 1000),
            d_lo: rat_lo(18516, 10000),
            c_lo: rat_lo(6665, 10000),
        }),
        n_t: if is_n { 30 } else { 37 },
        weights: if is_n { [4, 6, 12] } else { [4, 5, 14] },
        min_step: if is_n {
            rat_lo(5, 100_000)
        } else {
            rat_lo(1, 10_000)
        },
        max_nodes: if is_n { 500_000 } else { 900_000 },
    }
}

pub fn bridge_config(use_r_thresholds: bool) -> ShearedConfig {
    let t_budgets = if use_r_thresholds {
        [
            rat_lo(3600, 100),
            rat_lo(3650, 100),
            rat_lo(3700, 100),
            rat_lo(3750, 100),
        ]
    } else {
        [
            rat_lo(3580, 100),
            rat_lo(3623, 100),
            rat_lo(3666, 100),
            rat_lo(3709, 100),
        ]
    };
    ShearedConfig {
        name: if use_r_thresholds {
            "h42bridge_R"
        } else {
            "h42bridge_Q"
        },
        is_bridge: true,
        beta: S,
        eps: rat_lo(25, 100),
        t_max: rat_lo(228, 100),
        z_bands: [
            (0, rat_hi(2, 100)),
            (rat_lo(2, 100), rat_hi(4, 100)),
            (rat_lo(4, 100), rat_hi(6, 100)),
            (rat_lo(6, 100), rat_hi(8, 100)),
        ],
        t_budgets,
        // Verified: B_exact=1.100197, D_exact=1.629430, C_max=0.626199
        pred_l: PredConstants {
            b_lo: rat_lo(1100195, 1_000_000),
            b_hi: rat_hi(1100198, 1_000_000),
            d_lo: rat_lo(1629419, 1_000_000),
            c_lo: rat_lo(625987, 1_000_000),
        },
        pred_s: None,
        n_t: if use_r_thresholds { 30 } else { 38 },
        weights: if use_r_thresholds {
            [4, 6, 12]
        } else {
            [4, 5, 14]
        },
        min_step: if use_r_thresholds {
            rat_lo(5, 100_000)
        } else {
            rat_lo(1, 10_000)
        },
        max_nodes: if use_r_thresholds { 500_000 } else { 900_000 },
    }
}

fn ball(x: i128, y: i128, scale: i128) -> bool {
    let gap = rat_lo(400, 267) - x;
    gap > 0 && muld(gap, gap) > mulu(y, y) + mulu(scale, mulu(x, x))
}

pub fn verify_prefix_ball_corners(cfg: &ShearedConfig) -> bool {
    if mulu(cfg.eps, rat_hi(182, 100)) >= S {
        return false;
    }
    let scale = S + mulu(rat_hi(8, 100), mulu(cfg.beta, cfg.beta));
    // Enlarge the piecewise-linear strip by rounding both caps up.
    let cap = rat_hi(182, 100);
    let intercept = rat_hi(114, 100);
    for t in [0, 2 * (cap - intercept), cfg.t_max] {
        for y in [-cap.min(intercept + div_ceil_i128(t, 2)), rat_hi(175, 100)] {
            for x in [-t - muld(cfg.eps, y), -t - mulu(cfg.eps, y)] {
                if !ball(x, y, scale) {
                    return false;
                }
            }
        }
    }
    true
}

pub fn margin_ok(s: i128, l: i128) -> bool {
    s + l > 0
}

fn short_guard(t: i128, d: i128, unit: i128) -> bool {
    t > 0 && t <= unit && t * t + d * d > unit * unit
}

pub fn controls() -> bool {
    let m1 = !margin_ok(S, -S);
    let m2 = !ball(rat_hi(400, 267), 0, S);
    let m3 = !short_guard(3, 4, 5) && short_guard(4, 4, 5);
    let signed =
        weighted_secant_lower(&[0, S, 2 * S], &[S, S, S], &[S; 3], &[0, -S, 0], None) == -3 * S;
    println!("h42 M1={m1} M2={m2} M3={m3} signed_secant={signed}");
    m1 && m2 && m3 && signed
}

pub fn weighted_secant_lower(
    t: &[i128],
    w: &[i128],
    p: &[i128],
    h: &[i128],
    drop_j: Option<usize>,
) -> i128 {
    let mut best = w.iter().zip(p).map(|(&a, &b)| muld(a, b)).sum::<i128>();
    for j in 0..t.len() - 1 {
        if Some(j) == drop_j {
            continue;
        }
        let mut sum = 0;
        for i in 0..t.len() {
            let line = h[j] + mul_div_floor_i128(h[j + 1] - h[j], t[i] - t[j], t[j + 1] - t[j]);
            sum += muld(w[i], p[i].min(line));
        }
        best = best.min(sum);
    }
    best
}

/// Predecessor positive-side quadratic height upper bound:
///   `h_* = p d - sqrt(R^2 - z W^2)` when `X <= C delta` and `R > s |W|`.
#[allow(clippy::too_many_arguments)]
fn pred_height_upper(
    pc: &PredConstants,
    r_lo: i128,
    r_hi: i128,
    _b_lo: i128,
    b_hi: i128,
    w_lo: i128,
    w_hi: i128,
    d_hi: i128,
    z_hi: i128,
    s_hi: i128,
    beta: i128,
    xa: i128,
    xb: i128,
    delta: i128,
) -> Option<i128> {
    if delta < 0 || r_lo <= 0 || r_hi <= 0 {
        return None;
    }
    let p_lo = divd(S + delta, r_hi);
    let p_hi = divu(S + delta, r_lo);
    let pb_hi = if b_hi >= 0 {
        mulu(p_hi, b_hi)
    } else {
        mulu(p_lo, b_hi)
    };
    let x_cap_hi = pb_hi - xa;
    if x_cap_hi > muld(pc.c_lo, delta) {
        return None;
    }
    let bx_hi = if x_cap_hi >= 0 {
        mulu(pc.b_hi, x_cap_hi)
    } else {
        mulu(pc.b_lo, x_cap_hi)
    };
    let r_val = muld(delta, pc.d_lo) - bx_hi;
    if r_val <= 0 {
        return None;
    }
    let w_a = muld(p_lo, w_lo) - mulu(beta, xb);
    let w_b = mulu(p_hi, w_hi) - muld(beta, xa);
    let w_abs = w_a.abs().max(w_b.abs());
    if r_val <= mulu(s_hi, w_abs) {
        return None;
    }
    let rad_lo = muld(r_val, r_val) - mulu(z_hi, mulu(w_abs, w_abs));
    if rad_lo <= 0 {
        return None;
    }
    let h_star = mulu(p_hi, d_hi) - sqd(rad_lo);
    Some(h_star.max(0))
}

/// Short-2 predecessor row upper bound (`h42bridge` §2.9):
///   `tau = a_0 + (a_0 - 1) b_1`. If `tau > 0`, `tau P >= 2 - x`, and
///   `(tau P - 2 + x)^2 >= (1 - tau^2)(Q - P^2)`, then `h` is a valid positive-height upper bound.
#[allow(clippy::too_many_arguments)]
pub fn short2_pred_row_ok(
    a0: i128,
    b1: i128,
    x: i128,
    h: i128,
    _b_lo: i128,
    b_hi: i128,
    w_lo: i128,
    w_hi: i128,
    v_lo: i128,
    d_lo: i128,
    beta: i128,
    z_hi: i128,
) -> bool {
    let tau_lo = a0 + muld(a0 - S, b1);
    if !short_guard(tau_lo, d_lo, S) {
        return false;
    }
    // Lower bound P <= n . Y = x * v + h * d
    let p_lo = muld(x, v_lo) + muld(h, d_lo);
    let rhs_lin = 2 * S - x;
    let diff = muld(tau_lo, p_lo) - rhs_lin;
    if diff < 0 {
        return false;
    }
    // Upper bound Q >= |Y|^2 = x^2 (1 + beta^2 z) + h^2
    let x2 = mulu(x + 1, x + 1); // x is the rounded-down grid point
    let h2 = mulu(h, h);
    let q_hi = mulu(x2, S + mulu(mulu(beta, beta), z_hi)) + h2;
    let p2_lo = if p_lo >= 0 { muld(p_lo, p_lo) } else { 0 };
    let q_minus_p2 = (q_hi - p2_lo).max(0);
    let lhs = muld(diff, diff);
    let rhs = mulu((S - muld(tau_lo, tau_lo)).max(0), q_minus_p2);
    let _ = (_b_lo, b_hi, w_lo, w_hi);
    lhs >= rhs
}

/// Evaluate strict per-arm margin `N_arm - 8 * M_arm` (scaled by `S`) on a single 3D box
/// `(b0..b1, a0..a1, z0..z1)` for arm `is_long` (`L_4` or `S_3`/`S_2`).
#[allow(clippy::too_many_arguments)]
pub fn eval_sheared_arm_box(
    cfg: &ShearedConfig,
    is_long: bool,
    b0: i128,
    b1: i128,
    a0: i128,
    a1: i128,
    z0: i128,
    z1: i128,
    drop_secant_j: Option<usize>,
) -> Option<i128> {
    // Check predecessor clip feasibility (returns large positive margin if box is empty)
    let w_lo = sqd((S - mulu(b0.abs().max(b1.abs()), b0.abs().max(b1.abs()))).max(0));
    let b_min_abs = if b0 <= 0 && b1 >= 0 {
        0
    } else {
        b0.abs().min(b1.abs())
    };
    let w_hi = squ((S - muld(b_min_abs, b_min_abs)).max(0));
    let (r_lo, mut r_hi) = if is_long {
        let g0 = g4_enc(b0).0;
        let g1 = g4_enc(b1).1;
        (muld(a0, g0).max(0), mulu(a1, g1).min(S))
    } else if cfg.is_bridge {
        // S_2
        (
            muld(a0, div_floor_i128(S + b0, 2).max(0)).max(0),
            mulu(a1, div_ceil_i128(S + b1, 2).min(S)).min(S),
        )
    } else {
        // S_3
        let g0 = g3_enc(b0).0;
        let g1 = g3_enc(b1).1;
        (muld(a0, g0).max(0), mulu(a1, g1).min(S))
    };

    // Exact predecessor clips (return empty = excluded!)
    if is_long && cfg.is_bridge && b1 <= rat_lo(554, 1000) {
        let clip_hi = mulu(
            rat_hi(912438, 1_000_000),
            mulu(
                if b1 < 0 {
                    rat_lo(74, 100)
                } else {
                    rat_hi(74, 100)
                },
                b1,
            ) + mulu(rat_hi(672607, 1_000_000), w_hi),
        );
        r_hi = r_hi.min(clip_hi);
        if r_lo > clip_hi {
            return Some(1000 * S);
        }
    } else if is_long && !cfg.is_bridge && b1 <= rat_lo(43, 100) {
        // spec48/COMMON_chord48.md §1: r <= 0.88751 * (2b + sqrt(5) w) / 3
        let inner_hi = divu(2 * b1 + mulu(rat_hi(2236068, 1_000_000), w_hi), 3 * S);
        let clip_hi = mulu(rat_hi(88751, 100_000), inner_hi);
        r_hi = r_hi.min(clip_hi);
        if r_lo > clip_hi {
            return Some(1000 * S);
        }
    } else if !is_long && !cfg.is_bridge && b1 <= rat_lo(56, 100) {
        // spec48/COMMON_chord48.md §1: r <= 0.9 * (0.8b + 0.6w)
        let clip_hi = mulu(
            rat_hi(9, 10),
            mulu(if b1 < 0 { rat_lo(8, 10) } else { rat_hi(8, 10) }, b1)
                + mulu(rat_hi(6, 10), w_hi),
        );
        r_hi = r_hi.min(clip_hi);
        if r_lo > clip_hi {
            return Some(1000 * S);
        }
    }

    let c_lo = sqd((S - z1).max(0));
    let c_hi = squ((S - z0).max(0));
    let s_hi = squ(z1.max(0));
    let v_lo = b0 + muld(cfg.beta, muld(z0, w_lo));
    let v_hi = b1 + mulu(cfg.beta, mulu(z1, w_hi));
    let d_lo = muld(c_lo, w_lo);
    let d_hi = mulu(c_hi, w_hi);
    if d_lo <= 0 || r_lo <= 0 {
        return None;
    }

    // Check denominator positivity for positive-side tail
    let eps_v_d_hi = divu(mulu(cfg.eps, v_hi.max(0)), d_lo);
    if eps_v_d_hi >= S {
        return None;
    }

    // Uniform dyadic time step within the checked strip. Each weight
    // numerator is dt^3 times the exact adjacent hat integral coefficient.
    let n = cfg.n_t;
    let dt = div_floor_i128(cfg.t_max, n as i128);
    let scale = squ(S + mulu(mulu(cfg.beta, cfg.beta), z1));
    let mut ts = Vec::new();
    let mut ws = Vec::new();
    let mut base = Vec::new();
    let mut target = Vec::new();
    let sec = is_long || cfg.is_bridge;
    for k in 0..=n {
        let i = k as i128;
        let t = i * dt;
        ts.push(t);
        let coeff = if k == 0 {
            1
        } else if k == n {
            6 * i * i - 4 * i + 1
        } else {
            12 * i * i + 2
        };
        ws.push(div_floor_i128(coeff * dt * dt * dt, S * S));
        let bs = rat_hi(182, 100).min(rat_hi(114, 100) + div_floor_i128(t, 2));
        let bl = rat_hi(175, 100);
        let (bottom, top) = if is_long { (-bs, bl) } else { (-bl, bs) };
        let height = |order: u32| -> Option<i128> {
            let pass = |h: i128| {
                let y = if is_long { h } else { -h };
                let xl = -t - mulu(cfg.eps, y);
                let xu = -t - muld(cfg.eps, y);
                let m = norm2_hi(mulu(scale, xl.abs().max(xu.abs())), h).max(1);
                let p = mulu(xl, v_lo)
                    .max(mulu(xl, v_hi))
                    .max(mulu(xu, v_lo))
                    .max(mulu(xu, v_hi))
                    + mulu(h, if h >= 0 { d_hi } else { d_lo });
                let arg = divu(p, m).clamp(-S, S);
                let g = if order == 4 {
                    g4_enc(arg).1
                } else {
                    c_up(order, arg)
                };
                mulu(mulu(r_hi, m), g) < S
            };
            if !pass(bottom) {
                return None;
            }
            if pass(top) {
                return Some(top);
            }
            let (mut lo, mut hi) = (bottom, top);
            for _ in 0..19 {
                let mid = div_floor_i128(lo + hi, 2);
                if pass(mid) {
                    lo = mid
                } else {
                    hi = mid
                }
            }
            Some(lo)
        };
        let j = if is_long { 4 } else { 2 };
        base.push(height(j)?);
        if sec {
            target.push(height(j + 1)?);
        }
    }
    // w <= exact weight < w+1. All secants exceed -160 units
    // (strip height < 2 on each side, <=38 steps), even extrapolated.
    let n_lo = if sec {
        weighted_secant_lower(&ts, &ws, &base, &target, drop_secant_j)
    } else {
        ws.iter()
            .zip(&base)
            .map(|(&w, &p)| muld(w, p))
            .sum::<i128>()
    } - 160 * (n + 1) as i128;
    let nx = if n == 30 { 20 } else { 25 };
    let deltas: &[i128] = if n == 30 {
        &[
            0, 25, 55, 100, 150, 225, 320, 500, 800, 1300, 2200, 3500, 5500,
        ]
    } else {
        &[0, 30, 70, 125, 200, 350, 600, 1000, 1800, 3000, 5000]
    };
    let mut nodes = Vec::new();
    for i in 0..=nx {
        let xa = rat_lo(i, nx);
        let xb = rat_hi(i, nx);
        let xv = muld(if v_lo >= 0 { xa } else { xb }, v_lo);
        let pivot = divu(divu(S, r_lo) - xv, d_lo);
        let mut pred = None;
        if let Some(pc) = if is_long {
            Some(cfg.pred_l)
        } else {
            cfg.pred_s
        } {
            if muld(r_lo, r_lo) > mulu(b1.max(0), b1.max(0)) + mulu(z1, mulu(w_hi, w_hi)) {
                for &dn in deltas {
                    if let Some(h) = pred_height_upper(
                        &pc,
                        r_lo,
                        r_hi,
                        b0,
                        b1,
                        w_lo,
                        w_hi,
                        d_hi,
                        z1,
                        s_hi,
                        cfg.beta,
                        xa,
                        xb,
                        rat_lo(dn, 1000),
                    ) {
                        pred = Some(h.min(pred.unwrap_or(h)));
                    }
                }
            }
        } else {
            // Use xa for both P and the RHS, xb for Q (v_lo>=0).
            let valid =
                |h| short2_pred_row_ok(a0, b1, xa, h, b0, b1, w_lo, w_hi, v_lo, d_lo, cfg.beta, z1);
            let mut hi = pivot + rat_hi(1, 10);
            if valid(hi) {
                let mut lo = 0;
                for _ in 0..20 {
                    let mid = div_floor_i128(lo + hi, 2);
                    if valid(mid) {
                        hi = mid
                    } else {
                        lo = mid
                    }
                }
                pred = Some(hi);
            }
        }
        nodes.push((xa, xb, pivot, pred));
    }
    let mut m_hi = 0;
    for pair in nodes.windows(2) {
        let [(a, au, p, pa), (b, bu, q, pb)] = [pair[0], pair[1]];
        let cube_hi = |l, r| mulu(l + r, mulu(l, l) + mulu(r, r));
        let cube_lo = |l: i128, r: i128| {
            if l.min(r) >= 0 {
                muld(l + r, muld(l, l) + muld(r, r))
            } else if l.max(r) <= 0 {
                0
            } else {
                let sq = muld(l.max(r), l.max(r));
                divd(muld(sq, sq), l.max(r) - l.min(r))
            }
        };
        let integral = |h, k| {
            let num = if is_long {
                cube_hi(au + mulu(cfg.eps, h), bu + mulu(cfg.eps, k)) - cube_lo(a, b)
            } else {
                cube_hi(au, bu) - cube_lo(a - mulu(cfg.eps, h), b - mulu(cfg.eps, k))
            };
            divu(num, nx * cfg.eps)
        };
        let mut value = integral(p, q);
        if let (Some(h), Some(k)) = (pa, pb) {
            value = value.min(integral(h, k))
        }
        m_hi += value;
    }

    // x < 0 tail applies ONLY for sigma = +1 (is_long): eps^3 / ((r d)^4 (1 - eps v/d))
    if is_long {
        let rd_lo = muld(r_lo, d_lo);
        let rd2 = muld(rd_lo, rd_lo);
        let rd4 = muld(rd2, rd2);
        let eps2 = mulu(cfg.eps, cfg.eps);
        let eps3 = mulu(eps2, cfg.eps);
        let tail_den = muld(rd4, S - eps_v_d_hi);
        if tail_den <= 0 {
            return None;
        }
        m_hi += divu(eps3, tail_den);
    }

    Some(n_lo - 8 * m_hi)
}

#[derive(Clone, Debug)]
pub struct ShearedArmReport {
    pub name: &'static str,
    pub band: usize,
    pub is_long: bool,
    pub ok: bool,
    pub nodes: u64,
    pub leaves: u64,
    pub min_margin: i128,
}

/// Depth-first 3D box cover for one arm (`L` or `S`) in one `z`-band of `h42chord` / `h42bridge`.
/// Requires strict Decision 6 inequality `margin > target_t` (where `target_t` is `T` for `S`, `-T` for `L`).
pub fn cover_sheared_arm(
    cfg: &ShearedConfig,
    band: usize,
    is_long: bool,
    target_t: i128,
    max_nodes: u64,
) -> ShearedArmReport {
    assert!(verify_prefix_ball_corners(cfg));
    let (z0, z1) = cfg.z_bands[band];
    let (b0, b1, a0, a1) = if is_long {
        (
            rat_lo(-197, 1000),
            rat_hi(666667, 1_000_000),
            rat_lo(80, 100),
            S,
        )
    } else if cfg.is_bridge {
        (0, rat_hi(80, 100), rat_lo(78, 100), S)
    } else {
        (rat_lo(-20, 100), rat_hi(80, 100), rat_lo(78, 100), S)
    };
    let mut stack = vec![(b0, b1, a0, a1, z0, z1)];
    let mut nodes = 0u64;
    let mut leaves = 0u64;
    let mut min_m = i128::MAX;
    let min_w = cfg.min_step;
    let mut ok = true;
    let [wb_w, wa_w, wz_w] = cfg.weights;

    while let Some((bl, bh, al, ah, zl, zh)) = stack.pop() {
        nodes += 1;
        if nodes > max_nodes {
            println!("unresolved b=[{bl},{bh}] a=[{al},{ah}] z=[{zl},{zh}] scale={S}");
            ok = false;
            break;
        }
        if let Some(mg) = eval_sheared_arm_box(cfg, is_long, bl, bh, al, ah, zl, zh, None) {
            if mg > target_t {
                leaves += 1;
                if mg < min_m {
                    min_m = mg;
                }
                continue;
            }
        }
        let wb = bh - bl;
        let wa = ah - al;
        let wz = zh - zl;
        if (if cfg.n_t == 30 {
            (wb * wb_w).max(wa * wa_w).max(wz * wz_w)
        } else {
            wb.max(wa).max(wz)
        }) <= min_w
        {
            println!("unresolved b=[{bl},{bh}] a=[{al},{ah}] z=[{zl},{zh}] scale={S}");
            ok = false;
            break;
        }
        let sb = wb * wb_w;
        let sa = wa * wa_w;
        let sz = wz * wz_w;
        if sb >= sa && sb >= sz {
            let m = bl + wb / 2;
            stack.push((m, bh, al, ah, zl, zh));
            stack.push((bl, m, al, ah, zl, zh));
        } else if sa >= sz {
            let m = al + wa / 2;
            stack.push((bl, bh, m, ah, zl, zh));
            stack.push((bl, bh, al, m, zl, zh));
        } else {
            let m = zl + wz / 2;
            stack.push((bl, bh, al, ah, m, zh));
            stack.push((bl, bh, al, ah, zl, m));
        }
    }
    if ok {
        assert_eq!(nodes + 1, 2 * leaves, "sheared tree invariant violated");
    }
    ShearedArmReport {
        name: cfg.name,
        band,
        is_long,
        ok,
        nodes,
        leaves,
        min_margin: if min_m == i128::MAX { 0 } else { min_m },
    }
}
