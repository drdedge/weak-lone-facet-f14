//! Clean-room exact i128/U256 3D tilted volume moment engine with simultaneous scaling
//! `(Q_*, R_*, M_*)` for:
//!   - `l26eps57`: codes `23, 32, 34, 43` (`3 = S_2`, `4 = L_2`, `2 = L_3`), octahedron & cube
//!   - `l26short` Sub-part B: codes `12, 21, 14, 41` (`1 = S_3`, `2 = L_3`, `4 = L_2`), octahedron & cube
//!
//! Strict outward rounding at `S = 2^40`, zero floating point in any deciding comparison,
//! exact tree invariant `nodes + 1 == 2 * leaves` on every completed cover.

use crate::s66u::{
    compute_arm_support_m, h2_enc, h3_enc_arm, scaled_ratio_floor_n, AzArc, Mesh, MAX_VERTS,
};
use crate::tpk::{
    divd, divu, muld, mulu, norm2_hi, rat_hi, rat_lo, sqd, squ, S, S2, S_BITS,
};
use crate::u256::{div_floor_i128, div_ceil_i128, mul_div_ceil_i128, mul_div_floor_i128, U256};
use std::sync::atomic::{AtomicBool, AtomicUsize, Ordering};
use std::sync::Mutex;
use std::time::Instant;

/// Exact simultaneous scaling parameters `(m_star_24, q_star_hi, r_star_lo)` for a given
/// `(nu, eps = en/ed)` on closed intervals `[s0, s1], [bp0, bp1], [bm0, bm1], [q0, q1], [r0, r1]`.
/// Returns `None` if `u_lo <= 0` or `cs_lo <= 0` or `p_lo <= 0` or `q_lo <= 0`.
#[allow(clippy::too_many_arguments)]
pub fn simultaneous_scale(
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
    nu: i128,
    en: i128,
    ed: i128,
) -> Option<(i128, i128, i128)> {
    if q0 <= 0 || q1 < q0 || r0 <= 0 || r1 < r0 || nu <= 0 || ed <= 0 || en < 0 || en >= ed {
        return None;
    }
    let p_lo = mul_div_floor_i128(nu, ed + en, 2 * ed);
    let p_hi = mul_div_ceil_i128(nu, ed + en, 2 * ed);
    let q_lo = mul_div_floor_i128(nu, ed - en, 2 * ed);
    let q_hi = mul_div_ceil_i128(nu, ed - en, 2 * ed);
    if p_lo <= 0 || q_lo <= 0 {
        return None;
    }
    let pbp_hi = if bp1 >= 0 { mulu(p_hi, bp1) } else { mulu(p_lo, bp1) };
    let qbm_hi = if bm1 >= 0 { mulu(q_hi, bm1) } else { mulu(q_lo, bm1) };
    let u_lo = S - pbp_hi - qbm_hi;
    if u_lo <= 0 {
        return None;
    }
    let pbp_lo = if bp0 >= 0 { muld(p_lo, bp0) } else { muld(p_hi, bp0) };
    let qbm_lo = if bm0 >= 0 { muld(q_lo, bm0) } else { muld(q_hi, bm0) };
    let u_hi = (S - pbp_lo - qbm_lo).max(u_lo);

    let cs0 = muld(s0, sqd((S - mulu(s0, s0)).max(0)));
    let cs1 = muld(s1, sqd((S - mulu(s1, s1)).max(0)));
    let cs_lo = cs0.min(cs1);
    if cs_lo <= 0 {
        return None;
    }

    // M_* (multiplied by 24 to match eval_negative_24_lo):
    // 24 * M_*(u) = (u/Q_0 + p + q R_1)^4 / (2 * cs_lo * u * p * q)
    let pq_lo = muld(p_lo, q_lo);
    if pq_lo <= 0 {
        return None;
    }
    let eval_m24 = |u: i128| -> i128 {
        let base_hi = divu(u, q0) + p_hi + mulu(q_hi, r1);
        let b2 = U256::mul_u128_u128(base_hi as u128, base_hi as u128);
        let csu = U256::mul_u128_u128(cs_lo as u128, u as u128);
        let pqu = U256::from_u128(pq_lo as u128);
        if b2.bit_len() * 2 + S_BITS <= 255 && csu.bit_len() + pqu.bit_len() + 1 <= 255 {
            // base_hi^4 / (2 * cs * u * pq) scaled by S:
            // (base_hi / S)^4 * S / (2 * (cs/S) * (u/S) * (pq/S))
            // = base_hi^4 / (2 * cs * u * pq)
            let num = b2.mul(b2);
            let den = csu.mul(pqu).mul_u64(2);
            num.div_ceil(den).to_u128_checked() as i128
        } else {
            let t1 = b2.mul(U256::from_u128(S as u128)).div_ceil(csu);
            let t2 = b2.div_ceil(pqu.mul_u64(2));
            t1.mul(t2).div_ceil(U256::from_u128(S as u128)).to_u128_checked() as i128
        }
    };
    let m_star = eval_m24(u_lo).max(eval_m24(u_hi));

    // Q_* = max_{u in {u_lo, u_hi}} (u + (p + q R_1) Q_1) / (u/Q_0 + p + q R_1) (rounded UP)
    let eval_q_hi = |u: i128| -> i128 {
        let num = u + mulu(p_hi + mulu(q_hi, r1), q1);
        let den = (divd(u, q0) + p_lo + muld(q_lo, r1)).max(1);
        divu(num, den)
    };
    let q_star = eval_q_hi(u_lo).max(eval_q_hi(u_hi)).min(q1);

    // R_* = min_{u in {u_lo, u_hi}} R_0 * (u/Q_0 + p + q R_1) / (u/Q_0 + p + q R_0) (rounded DOWN)
    let eval_r_lo = |u: i128| -> i128 {
        let num = muld(r0, divd(u, q0) + p_lo + muld(q_lo, r1));
        let den = (divu(u, q0) + p_hi + mulu(q_hi, r0)).max(1);
        divd(num, den)
    };
    let r_star = eval_r_lo(u_lo).min(eval_r_lo(u_hi)).max(r0);

    Some((m_star, q_star, r_star))
}

/// Exact early-pole support bound on the negative side for vertex `(px, py, pz)` (scaled by `S`).
/// `has_l3`: include `L_3` asymmetric bound (`1.301` for `x > 0`, `max` with `(1+d_*)(d_* x + z_* rho)/2` for `x <= 0`).
/// `kap_extra`: `1.125` when `d_2^S >= 0.8` (for `S_3`), else `S` (`1.0`).
#[inline]
fn early_support_up(px: i128, py: i128, pz: i128, e_hi: i128, has_l3: bool, kap_extra: i128) -> i128 {
    let base = div_ceil_i128((px + e_hi).max(0), 2);
    let mut h = if kap_extra > S { mulu(kap_extra, base) } else { base };
    if has_l3 {
        if px > 0 {
            let l3_pos = mulu(rat_hi(1301, 1000), base);
            if l3_pos > h { h = l3_pos; }
        } else {
            let rho = norm2_hi(py, pz);
            // d_* = 4/sqrt(41), z_* = 5/sqrt(41)
            let d_lo = rat_lo(624695, 1_000_000);
            let d_hi = rat_hi(624696, 1_000_000);
            let z_hi = rat_hi(780869, 1_000_000);
            let lin_hi = mulu(d_lo, px) + mulu(z_hi, rho); // px <= 0 so d_lo * px >= d * px
            if lin_hi > 0 {
                let l3_neg = div_ceil_i128(mulu(S + d_hi, lin_hi), 2);
                if l3_neg > h { h = l3_neg; }
            }
        }
    }
    h
}

/// Evaluate strict negative moment `N_lo = 24 * int_P T_-` with simultaneous scaling `(Q_*, R_*)`.
#[allow(clippy::too_many_arguments)]
fn eval_neg_tilted_lo(
    mesh: &Mesh,
    s0: i128,
    s1: i128,
    q_star_hi: i128,
    r_star_lo: i128,
    nu: i128,
    en: i128,
    ed: i128,
    has_l3: bool,
    kap_extra: i128,
    sup_p: &[i128],
    sup_m: &[i128],
    lam_cap: i128,
) -> i128 {
    let n = mesh.pts.len();
    let inv_r_hi = divu(S, r_star_lo.max(1));
    let c_lo = sqd((S - mulu(s1, s1)).max(0));
    let c_hi = squ((S - muld(s0, s0)).max(0));
    let cap_lam = lam_cap * S;
    let mut lam = [0i128; MAX_VERTS];
    let mut mm = [0i128; MAX_VERTS];
    for i in 0..n {
        let (vx, vy, vz) = mesh.pts[i];
        let px = vx * S;
        let py = vy * S;
        let pz = vz * S;
        let e_hi = mesh.norms_hi[i];
        let h_early = mulu(q_star_hi, early_support_up(px, py, pz, e_hi, has_l3, kap_extra));
        let h_m = mulu(inv_r_hi, sup_m[i]);
        let h_sup = h_early.max(sup_p[i]).max(h_m).max(1);
        let l = (S2 / h_sup).min(cap_lam);
        let sz_up = if pz >= 0 { mulu(s1, pz) } else { mulu(s0, pz) };
        let ecy_up = if en == 0 {
            0
        } else if en * py >= 0 {
            mul_div_ceil_i128(en * py, c_hi, ed * S)
        } else {
            mul_div_ceil_i128(en * py, c_lo, ed * S)
        };
        let t_up = px + mulu(nu, sz_up + ecy_up);
        lam[i] = l;
        mm[i] = mul_div_floor_i128(l, -t_up, S);
    }
    let mut total: i128 = 0;
    for (&(i, j, k), &d) in mesh.tris.iter().zip(mesh.dets.iter()) {
        let sum_m = mm[i] + mm[j] + mm[k];
        if sum_m > 0 {
            let t1 = (d as u128) * (lam[i] as u128);
            let t2 = (t1 * (lam[j] as u128)) >> S_BITS;
            let t3 = (t2 * (lam[k] as u128)) >> S_BITS;
            let t4 = (t3 * (sum_m as u128)) >> S_BITS;
            total += t4 as i128;
        }
    }
    total
}

/// Code definitions (`spec_s57k.md:271, 330`):
///   `1 = S_3` (`m=1`, short, `rho=0.77`, `B in [-0.09, 1.62]`)
///   `2 = L_3` (`m=3`, long,  `rho=0.67`, `B in [-0.44, 1.70]` for eps57, `[-0.44, 1.30]` for short)
///   `3 = S_2` (`m=2`, short, `rho=0.77`, `B in [0.08, 1.334]`)
///   `4 = L_2` (`m=4`, long,  `rho=0.67`, `B in [0.08, 0.80]`)
#[derive(Clone, Copy, Debug)]
struct ArmSpec {
    m: u32,
    long_arm: bool,
    rho_lo: i128,
    b0: i128,
    b1: i128,
    is_depth3_long: bool,
    is_s3: bool,
}

fn arm_spec(code: u32, is_short_theorem: bool) -> ArmSpec {
    match code {
        1 => ArmSpec {
            m: 1,
            long_arm: false,
            rho_lo: rat_lo(77, 100),
            b0: rat_lo(-9, 100),
            b1: rat_hi(162, 100),
            is_depth3_long: false,
            is_s3: true,
        },
        2 => ArmSpec {
            m: 3,
            long_arm: true,
            rho_lo: rat_lo(67, 100),
            b0: rat_lo(-44, 100),
            b1: if is_short_theorem { rat_hi(130, 100) } else { rat_hi(170, 100) },
            is_depth3_long: true,
            is_s3: false,
        },
        3 => ArmSpec {
            m: 2,
            long_arm: false,
            rho_lo: rat_lo(77, 100),
            b0: rat_lo(8, 100),
            b1: rat_hi(1334, 1000),
            is_depth3_long: false,
            is_s3: false,
        },
        4 => ArmSpec {
            m: 4,
            long_arm: true,
            rho_lo: rat_lo(67, 100),
            b0: rat_lo(8, 100),
            b1: rat_hi(80, 100),
            is_depth3_long: false,
            is_s3: false,
        },
        _ => panic!("unknown arm code {}", code),
    }
}

fn h_range_for_arm(spec: &ArmSpec, b0: i128, b1: i128) -> (i128, i128) {
    if spec.m == 2 || spec.m == 4 {
        h2_enc(b0, b1)
    } else {
        h3_enc_arm(b0, b1, spec.long_arm)
    }
}

#[derive(Clone, Copy, Debug)]
struct TiltedBox {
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
    arc_p: AzArc,
    arc_m: AzArc,
}

#[derive(Clone, Default)]
struct TiltedStats {
    ok: bool,
    nodes: u64,
    mom_leaves: u64,
    other_leaves: u64,
    min_ratio: Option<i128>,
}

/// Cover a single `(code_p, code_m)` configuration on a given mesh (octahedron or cube).
#[allow(clippy::too_many_arguments)]
pub fn run_tilted_code(
    name: &str,
    code_p: u32,
    code_m: u32,
    is_short_theorem: bool,
    use_cube: bool,
    s_lo_num: i128,
    s_hi_num: i128,
    q_hi_num: i128,
    q_hi_den: i128,
    n_threads: usize,
    max_nodes: u64,
    expect_pass: bool,
) -> bool {
    let t0 = Instant::now();
    let ap = arm_spec(code_p, is_short_theorem);
    let am = arm_spec(code_m, is_short_theorem);
    let mesh = if use_cube { Mesh::cube(3) } else { Mesh::octahedron(5) };
    let ratio_scale = if use_cube { 1_024_000_000i128 } else { 1_000_000_000i128 };
    let has_l3 = ap.is_depth3_long || am.is_depth3_long;
    let kap_extra = if ap.is_s3 || am.is_s3 { rat_hi(1125, 1000) } else { S };
    let kq_cap = rat_hi(38, 10);
    let b114_hi = rat_hi(114, 100);
    let b130_hi = rat_hi(130, 100);

    let full_slab = (-S, S);
    let az_init = [
        AzArc::from_u(1, 0, S),
        AzArc::from_u(1, -S, 0),
        AzArc::from_u(-1, 0, S),
        AzArc::from_u(-1, -S, 0),
    ];

    let s_min = rat_lo(s_lo_num, 100);
    let s_max = rat_hi(s_hi_num, 100);
    let q_min = rat_lo(137, 100);
    let q_max = rat_hi(q_hi_num, q_hi_den);
    let r_min = S;
    let r_max = rat_hi(28, 10);

    // Build initial shard grid: 4x4 azimuth quadrants split 2x2 on (bp, bm) -> 64 balanced shards.
    let mut seeds = Vec::with_capacity(64);
    for &arc_p in &az_init {
        for &arc_m in &az_init {
            for bi in 0..2i128 {
                let bp0 = ap.b0 + div_floor_i128((ap.b1 - ap.b0) * bi, 2);
                let bp1 = ap.b0 + div_floor_i128((ap.b1 - ap.b0) * (bi + 1), 2);
                for bj in 0..2i128 {
                    let bm0 = am.b0 + div_floor_i128((am.b1 - am.b0) * bj, 2);
                    let bm1 = am.b0 + div_floor_i128((am.b1 - am.b0) * (bj + 1), 2);
                    seeds.push(TiltedBox {
                        s0: s_min, s1: s_max,
                        bp0, bp1,
                        bm0, bm1,
                        q0: q_min, q1: q_max,
                        r0: r_min, r1: r_max,
                        arc_p,
                        arc_m,
                    });
                }
            }
        }
    }
    let split_nodes = (seeds.len() - 1) as u64;
    let n_shards = seeds.len();
    let next_idx = AtomicUsize::new(0);
    let failed = AtomicBool::new(false);
    let results: Vec<Mutex<Option<TiltedStats>>> = (0..n_shards).map(|_| Mutex::new(None)).collect();
    // The multiplier is a free witness. Try the v1 thresholds before nearby values.
    let rates = [35, 40, 45, 48, 51, 55, 60].map(|v| rat_lo(v, 100));
    let eps_grid = [0, 10, 16, 24];
    std::thread::scope(|scope| {
        for _ in 0..n_threads.max(1).min(n_shards) {
            scope.spawn(|| {
                let npts = mesh.pts.len();
                let mut sup_p = [0i128; MAX_VERTS];
                let mut sup_m = [0i128; MAX_VERTS];
                loop {
                    if failed.load(Ordering::Relaxed) {
                        break;
                    }
                    let idx = next_idx.fetch_add(1, Ordering::Relaxed);
                    if idx >= n_shards {
                        break;
                    }
                    let mut st = TiltedStats { ok: true, ..Default::default() };
                    let mut stack = vec![seeds[idx]];
                    let mut nodes = 0u64;
                    while let Some(mut bx) = stack.pop() {
                        if failed.load(Ordering::Relaxed) { st.ok = false; break; }
                        nodes += 1;
                        if nodes > max_nodes {
                            eprintln!("{name} max_nodes shard {idx}: {bx:?} (S={S})");
                            st.ok = false;
                            failed.store(true, Ordering::Relaxed);
                            break;
                        }
                        // Pre-exclusion cut from c28extra: discard B_2^S >= 1.14 and B_3^L >= 1.30
                        if !is_short_theorem {
                            if (code_p == 3 && code_m == 2 && bx.bp0 > b114_hi && bx.bm0 > b130_hi)
                                || (code_p == 2 && code_m == 3 && bx.bm0 > b114_hi && bx.bp0 > b130_hi)
                            {
                                st.other_leaves += 1;
                                continue;
                            }
                        }
                        // Box feasibility check on (Q_0, Q_1)
                        let (hp_lo, hp_hi) = h_range_for_arm(&ap, bx.bp0, bx.bp1);
                        let (hm_lo, hm_hi) = h_range_for_arm(&am, bx.bm0, bx.bm1);
                        let a_lo = hp_lo;
                        let b_hi = divu(hp_hi, ap.rho_lo).min(kq_cap);
                        let d_lo = hm_lo;
                        let f_hi = divu(hm_hi, am.rho_lo).min(kq_cap);
                        let q0 = bx.q0.max(a_lo).max(divd(d_lo, bx.r1.max(1)));
                        let q1 = bx.q1.min(b_hi).min(divu(f_hi, bx.r0.max(1)));
                        if q0 > q1 {
                            st.other_leaves += 1;
                            continue;
                        }

                        // Invert the same radius constraints in R, retaining closed endpoints.
                        bx.r0 = bx.r0.max(divd(d_lo, q1));
                        bx.r1 = bx.r1.min(divu(f_hi, q0));
                        if bx.r0 > bx.r1 {
                            st.other_leaves += 1;
                            continue;
                        }
                        let target = 500 * (bx.bp0 + bx.bp1 + bx.bm0 + bx.bm1);
                        let rate = [3000,2570,2310,1900,1400,1040].iter()
                            .position(|&cut| target >= cut * S).unwrap_or(6);
                        let r = 1000 * bx.r0;
                        let cap = if r >= 1550*S {3} else if r >= 1320*S {4}
                                  else if r >= 1120*S {5} else {6};
                        let chosen = rate.min(cap);
                        let eps: i128 = if r < 1080*S {0} else if r < 1190*S {10}
                                       else if r < 1340*S {16} else {24};
                        let tilt = if bx.bp0 >= rat_hi(76,100) && bx.bm0 <= rat_lo(50,100) {
                            (eps-12).max(0)
                        } else {eps};
                        let quick = [rates[chosen]];
                        let quick_eps = [tilt];
                        let nearby = &rates[chosen.saturating_sub(1)..=(chosen+1).min(6)];
                        let mut closed = false;
                        for &fast_only in &[true, false] {
                            compute_arm_support_m(&mesh, ap.m, 1, bx.bp0, bx.bp1, bx.s0, bx.s1, &bx.arc_p, full_slab, fast_only, &mut sup_p[..npts]);
                            compute_arm_support_m(&mesh, am.m, -1, bx.bm0, bx.bm1, bx.s0, bx.s1, &bx.arc_m, full_slab, fast_only, &mut sup_m[..npts]);
                            let ngrid = if fast_only { &quick[..] } else { nearby };
                            let egrid = if fast_only { &quick_eps[..] } else { &eps_grid[..] };
                            for &nu in ngrid {
                                for &en in egrid {
                                let ed = 100;
                                    let Some((m_star, q_star, r_star)) = simultaneous_scale(
                                        bx.s0, bx.s1, bx.bp0, bx.bp1, bx.bm0, bx.bm1,
                                        q0, q1, bx.r0, bx.r1, nu, en, ed,
                                    ) else {
                                        continue;
                                    };
                                    let n_lo = eval_neg_tilted_lo(
                                        &mesh, bx.s0, bx.s1, q_star, r_star,
                                        nu, en, ed, has_l3, kap_extra,
                                        &sup_p[..npts], &sup_m[..npts], 8,
                                    );
                                    if n_lo > m_star {
                                        let rf = scaled_ratio_floor_n(n_lo, m_star, ratio_scale);
                                        if rf <= ratio_scale { continue; }
                                        st.min_ratio = Some(match st.min_ratio {
                                            None => rf,
                                            Some(p) => p.min(rf),
                                        });
                                        st.mom_leaves += 1;
                                        closed = true;
                                        break;
                                    }
                                }
                                if closed { break; }
                            }
                            if closed { break; }
                        }
                        if closed { continue; }

                        // Split widest dimension (exact integer comparison), including azimuth arcs
                        let ds = bx.s1 - bx.s0;
                        let dbp = bx.bp1 - bx.bp0;
                        let dbm = bx.bm1 - bx.bm0;
                        let dq = q1 - q0;
                        let dr = bx.r1 - bx.r0;
                        let dap = bx.arc_p.u1 - bx.arc_p.u0;
                        let dam = bx.arc_m.u1 - bx.arc_m.u0;
                        let min_w = rat_hi(1, 10_000);
                        let mx = ds.max(dbp).max(dbm).max(dq).max(dr).max(dap).max(dam);
                        if mx <= min_w {
                            eprintln!("{name} min_width shard {idx}: {bx:?} (S={S})");
                            st.ok = false;
                            failed.store(true, Ordering::Relaxed);
                            break;
                        }
                        let mut c1 = bx;
                        let mut c2 = bx;
                        c1.q0 = q0; c1.q1 = q1;
                        c2.q0 = q0; c2.q1 = q1;
                        if dap == mx {
                            let (a1, a2) = bx.arc_p.split();
                            c1.arc_p = a1; c2.arc_p = a2;
                        } else if dam == mx {
                            let (a1, a2) = bx.arc_m.split();
                            c1.arc_m = a1; c2.arc_m = a2;
                        } else if dbp == mx {
                            let m = bx.bp0 + div_floor_i128(dbp, 2);
                            c1.bp1 = m; c2.bp0 = m;
                        } else if dbm == mx {
                            let m = bx.bm0 + div_floor_i128(dbm, 2);
                            c1.bm1 = m; c2.bm0 = m;
                        } else if dq == mx {
                            let m = q0 + div_floor_i128(dq, 2);
                            c1.q1 = m; c2.q0 = m;
                        } else if dr == mx {
                            let m = bx.r0 + div_floor_i128(dr, 2);
                            c1.r1 = m; c2.r0 = m;
                        } else {
                            let m = bx.s0 + div_floor_i128(ds, 2);
                            c1.s1 = m; c2.s0 = m;
                        }
                        stack.push(c2);
                        stack.push(c1);
                    }
                    st.nodes = nodes;
                    *results[idx].lock().unwrap() = Some(st);
                }
            });
        }
    });

    let mut total_nodes = split_nodes;
    let mut mom = 0u64;
    let mut oth = 0u64;
    let mut min_r: Option<i128> = None;
    let mut ok = true;
    for r in &results {
        if let Some(st) = r.lock().unwrap().clone() {
            total_nodes += st.nodes;
            mom += st.mom_leaves;
            oth += st.other_leaves;
            if let Some(v) = st.min_ratio {
                min_r = Some(match min_r { None => v, Some(p) => p.min(v) });
            }
            if !st.ok { ok = false; }
        } else {
            ok = false;
        }
    }
    if ok {
        assert_eq!(total_nodes + 1, 2 * (mom + oth), "{}: tree invariant failed", name);
    }
    println!(
        "{} ({}) | {} | nodes {} | mom {} other {} | min_ratio {} | {:.3}s",
        name,
        if use_cube { "cube" } else { "oct" },
        if ok { "PASS" } else { "FAIL" },
        total_nodes,
        mom,
        oth,
        min_r.map(|v| v.to_string()).unwrap_or_else(|| "None".into()),
        t0.elapsed().as_secs_f64()
    );
    ok == expect_pass
}

pub fn run_l26eps57_all(n_threads: usize) -> bool {
    let mut ok = true;
    for &(nm, cp, cm) in &[
        ("l26eps57_23", 2u32, 3u32),
        ("l26eps57_32", 3, 2),
        ("l26eps57_34", 3, 4),
        ("l26eps57_43", 4, 3),
    ] {
        ok &= run_tilted_code(nm, cp, cm, false, false, 28, 50, 245, 100, n_threads, 1_000_000, true);
        ok &= run_tilted_code(nm, cp, cm, false, true, 28, 50, 245, 100, n_threads, 1_000_000, true);
    }
    ok
}

pub fn run_l26eps57_ctl() -> bool {
    // Negative control: lower s from 0.28 -> 0.25 (must fail!)
    run_tilted_code("l26eps57_ctl_s25", 3, 4, false, false, 25, 50, 245, 100, 1, 5_000, false)
}

pub fn run_l26short_b_all(n_threads: usize) -> bool {
    let mut ok = true;
    for &(nm, cp, cm) in &[
        ("l26short_b_12", 1u32, 2u32),
        ("l26short_b_21", 2, 1),
        ("l26short_b_14", 1, 4),
        ("l26short_b_41", 4, 1),
    ] {
        ok &= run_tilted_code(nm, cp, cm, true, false, 28, 50, 280, 100, n_threads, 1_000_000, true);
        ok &= run_tilted_code(nm, cp, cm, true, true, 28, 50, 280, 100, n_threads, 1_000_000, true);
    }
    ok
}

pub fn run_l26short_b_ctl() -> bool {
    // Negative control: lower s from 0.28 -> 0.25 (must fail!)
    run_tilted_code("l26short_b_ctl_s25", 1, 4, true, false, 25, 50, 280, 100, 1, 5_000, false)
}

/// Rational regression for u=3/4, p=q=1/4, cs=12/25,
/// Q,R in [1,2]. The extremal M*24 is 225/2.
pub fn selftest_simultaneous_scale() -> bool {
    let h = S >> 1;
    let (m, q, r) = simultaneous_scale(
        rat_lo(3,5), rat_hi(3,5), h,h,h,h,S,2*S,S,2*S,h,0,1
    ).unwrap();
    assert!(2*m >= 225*S && 2*m < 226*S);
    assert!(2*q >= 3*S && 2*q < 4*S);
    assert!(5*r <= 6*S && 5*r > 5*S);
    // x=0, transverse unit vector: L3 term exceeds the plain 1/2.
    assert!(early_support_up(0,S,0,S,true,S) > rat_hi(63,100));
    for unit in [1_000_000_000,1_024_000_000] {
        assert_eq!(scaled_ratio_floor_n(S,S,unit),unit);
        assert_eq!(scaled_ratio_floor_n(S+1,S,unit),unit);
    }
    true
}
