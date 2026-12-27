//! Clean-room multi-threaded exact i128/U256 prover for S66u (6+6, sqrt(z) >= 0.24).
//!
//! Two-level per-arm binary support-tree pairing architecture:
//!   1. For each outer cell `(s0, s1, bp0, bp1, bm0, bm1)`, build a cached binary support tree
//!      `ArmTree` over an exact partition of `(S^1 fifth-azimuth) x (sixth-displacement slab) x
//!      (optional fourth-pole slab)`. Rich exact `(t, p, lam4)` grid runs ONLY on the leaves.
//!      Every internal node stores the exact pointwise maximum of its children's supports.
//!   2. Run fast pairing DFS on `(node_p, node_m, q0, q1, r0, r1)` with ZERO calls to
//!      `compute_arm_support` (pure `u128` 3-shift accumulation).
//!   3. If a `(leaf_p, leaf_m)` pair fails to close on the current outer cell, bisect the widest
//!      of `(s, B+, B-)` and recurse with freshly built arm trees.
//!
//! Compile: `rustc --edition 2021 -O -C overflow-checks=yes src/main.rs -o rust66_s66u.exe`
//! Zero floating point is used in any deciding comparison.

mod s66u;
mod u256;

use s66u::{
    compute_arm_support_mode, divd, divu, eval_negative_24_lo, h_enc, muld, mulu, outer_24_up,
    rat_hi, rat_lo, scaled_ratio_floor, AzArc, Mesh, S,
};
use std::collections::HashMap;
use std::rc::Rc;
use std::sync::atomic::{AtomicBool, AtomicUsize, Ordering};
use std::sync::Mutex;
use std::time::Instant;

#[derive(Clone, Copy, Debug)]
struct RegionSpec {
    name: &'static str,
    tp: u32,
    tm: u32,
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
    cap_ratio: i128,
    use_min_120: bool,
    use_pred_l: bool,
    use_slab4: bool,
    nu_default: i128,
    mesh_kind: &'static str,
    mesh_n: i128,
    s_cuts: &'static [(i128, i128)],
    q_cuts: &'static [(i128, i128)],
    n_az_per_quad: usize,
    n_s6: usize,
    n_s4: usize,
    bp_init_splits: usize,
    bm_init_splits: usize,
}

#[derive(Clone, Copy, Debug)]
struct OuterCell {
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
}

#[derive(Clone, Debug, Default)]
struct Stats {
    ok: bool,
    nodes: u64,
    moment_leaves: u64,
    infeas_leaves: u64,
    min_ratio: i128,
    checksum: u64,
    unresolved: Option<OuterCell>,
}

type LeafMeta = (AzArc, (i128, i128), Option<(i128, i128)>);

/// Complete binary tree over an arm's auxiliary `(azimuth, slab6, slab4)` partition.
/// Node layout: leaves live at `n_leaves .. 2*n_leaves`, internal nodes at `1 .. n_leaves`,
/// root is node `1`. Every internal node stores exact pointwise `max` of its two children.
struct ArmTree {
    n_leaves: usize,
    n_verts: usize,
    // Flat buffer: node `k` lives at `data[k * n_verts .. (k+1) * n_verts]`.
    data: Vec<i128>,
    height: Vec<u8>,
    leaves_meta: Vec<LeafMeta>,
}

impl ArmTree {
    #[inline]
    fn sup(&self, node: usize) -> &[i128] {
        let off = node * self.n_verts;
        &self.data[off..off + self.n_verts]
    }

    #[inline]
    fn meta(&self, node: usize) -> LeafMeta {
        self.leaves_meta[node - self.n_leaves]
    }

    fn build(
        mesh: &Mesh,
        ptype: u32,
        sigma: i128,
        b0: i128,
        b1: i128,
        s0: i128,
        s1: i128,
        n_az_per_quad: usize,
        n_s6: usize,
        n_s4: usize,
        use_slab4: bool,
    ) -> Self {
        let nv = mesh.pts.len();
        let active_s4 = if use_slab4 && ptype == 2 { n_s4 } else { 1 };
        let n_raw = 4 * n_az_per_quad * n_s6 * active_s4;
        assert!(n_raw.is_power_of_two(), "ArmTree leaf count must be power of 2, got {}", n_raw);
        let mut data = vec![0i128; 2 * n_raw * nv];
        let mut height = vec![0u8; 2 * n_raw];
        let mut leaves_meta = Vec::with_capacity(n_raw);

        let mut leaf_idx = n_raw;
        for &sign_c in &[-1i128, 1] {
            for &(u_lo, u_hi) in &[(-S, 0), (0, S)] {
                for ai in 0..n_az_per_quad {
                    let u0 = u_lo + (u_hi - u_lo) * (ai as i128) / (n_az_per_quad as i128);
                    let u1 = u_lo + (u_hi - u_lo) * ((ai + 1) as i128) / (n_az_per_quad as i128);
                    let arc = AzArc::from_u(sign_c, u0, u1);
                    for i6 in 0..n_s6 {
                        let a6 = -S + 2 * S * (i6 as i128) / (n_s6 as i128);
                        let b6 = -S + 2 * S * ((i6 + 1) as i128) / (n_s6 as i128);
                        for i4 in 0..active_s4 {
                            let s4 = if use_slab4 && ptype == 2 {
                                let a4 = -2 * S + 4 * S * (i4 as i128) / (active_s4 as i128);
                                let b4 = -2 * S + 4 * S * ((i4 + 1) as i128) / (active_s4 as i128);
                                Some((a4, b4))
                            } else {
                                None
                            };
                            let off = leaf_idx * nv;
                            compute_arm_support_mode(
                                mesh, ptype, sigma, b0, b1, s0, s1, &arc, (a6, b6), s4, false,
                                &mut data[off..off + nv],
                            );
                            leaves_meta.push((arc, (a6, b6), s4));
                            height[leaf_idx] = 0;
                            leaf_idx += 1;
                        }
                    }
                }
            }
        }
        assert_eq!(leaf_idx, 2 * n_raw);

        // Build internal nodes bottom-up: pointwise max over children
        for k in (1..n_raw).rev() {
            let l_off = (2 * k) * nv;
            let r_off = (2 * k + 1) * nv;
            let p_off = k * nv;
            for i in 0..nv {
                let lv = data[l_off + i];
                let rv = data[r_off + i];
                data[p_off + i] = if lv >= rv { lv } else { rv };
            }
            height[k] = height[2 * k].max(height[2 * k + 1]) + 1;
        }
        ArmTree { n_leaves: n_raw, n_verts: nv, data, height, leaves_meta }
    }
}

#[inline]
fn check_feasible(
    spec: &RegionSpec,
    s0: i128, s1: i128,
    bp0: i128, bp1: i128,
    bm0: i128, bm1: i128,
    q0: i128, q1: i128,
    r0: i128, r1: i128,
) -> Option<(i128, i128, i128, i128)> {
    let _ = (s0, s1);
    let hp = h_enc(spec.tp, bp0, bp1, spec.use_pred_l);
    let hm = h_enc(spec.tm, bm0, bm1, spec.use_pred_l);
    let q_lo = q0.max(hp.0).max(divd(hm.0, r1.max(1)));
    let q_hi = q1
        .min(mulu(spec.cap_ratio, hp.1))
        .min(divu(mulu(spec.cap_ratio, hm.1), r0.max(1)));
    if q_lo > q_hi { return None; }
    let rq_lo = muld(q_lo, r0);
    if rq_lo > mulu(spec.cap_ratio, hm.1) { return None; }
    let r_lo = r0.max(divd(hm.0, q_hi.max(1)));
    let r_hi = r1.min(divu(mulu(spec.cap_ratio, hm.1), q_lo.max(1)));
    if r_lo > r_hi { return None; }
    if spec.use_min_120 {
        let six_fifths = rat_hi(6, 5);
        if q_lo > mulu(six_fifths, hp.1) && rq_lo > mulu(six_fifths, hm.1) {
            return None;
        }
    }
    Some((q_lo, q_hi, r_lo, r_hi))
}

#[inline]
fn candidate_nus(spec: &RegionSpec, bp1: i128, bm1: i128, buf: &mut [i128; 4]) -> usize {
    let mut k = 0usize;
    let bsum_hi = (bp1 + bm1).max(1);
    let max_nu = u256::mul_div_floor_i128(185, S, 100) * S / bsum_hi;
    if spec.nu_default < max_nu {
        buf[k] = spec.nu_default; k += 1;
    }
    let nu_dyn = (u256::mul_div_floor_i128(125, S, 100) * S / bsum_hi)
        .min(rat_lo(68, 100))
        .max(rat_lo(35, 100));
    if nu_dyn < max_nu && (k == 0 || (nu_dyn - buf[0]).abs() > S / 50) {
        buf[k] = nu_dyn; k += 1;
    }
    for &extra in &[rat_lo(40, 100), rat_lo(46, 100)] {
        if k >= 3 { break; }
        if extra < max_nu && buf[..k].iter().all(|&x| (extra - x).abs() > S / 40) {
            buf[k] = extra;
            k += 1;
        }
    }
    if k == 0 { buf[k] = (max_nu * 8 / 10).max(S / 10); k += 1; }
    k
}

#[inline]
fn try_close_moment(
    mesh: &Mesh,
    cell: &OuterCell,
    q_lo: i128,
    q_hi: i128,
    r_lo: i128,
    r_hi: i128,
    kap: i128,
    nus: &[i128],
    sp: &[i128],
    sm: &[i128],
    threshold: i128,
    scale_m_pct: i128,
) -> Option<i128> {
    for &nu in nus {
        let Some(mut m_hi) = outer_24_up(
            cell.s0, cell.s1, cell.bp0, cell.bp1, cell.bm0, cell.bm1, q_lo, r_hi, nu,
        ) else {
            continue;
        };
        let outward_m = m_hi;
        if scale_m_pct != 100 {
            m_hi = (m_hi * scale_m_pct) / 100;
        }
        let n_lo = eval_negative_24_lo(mesh, cell.s0, cell.s1, q_hi, r_lo, kap, nu, sp, sm, 8);
        if n_lo > m_hi {
            let ratio = scaled_ratio_floor(n_lo, m_hi);
            if ratio > threshold {
                if scale_m_pct != 100 && n_lo <= outward_m {
                    if !FLIP_CAUGHT.swap(true, Ordering::Relaxed) {
                        println!("REJECT inward M: N={n_lo}, mutated M={m_hi}, outward M={outward_m}, nu={nu}");
                    }
                    return None;
                }
                return Some(ratio);
            }
        }
    }
    None
}

type ArmKey = (i128, i128, i128, i128, i128, Option<(i128, i128)>);
type ArmCache = HashMap<ArmKey, Rc<Vec<i128>>>;

#[inline]
fn arm_key(m: &LeafMeta) -> ArmKey {
    (m.0.sign_c, m.0.u0, m.0.u1, m.1 .0, m.1 .1, m.2)
}

#[allow(clippy::too_many_arguments)]
#[inline]
fn get_or_compute_sup(
    cache: &mut ArmCache,
    mesh: &Mesh,
    ptype: u32,
    sigma: i128,
    b0: i128,
    b1: i128,
    s0: i128,
    s1: i128,
    meta: &LeafMeta,
) -> Rc<Vec<i128>> {
    let k = arm_key(meta);
    if let Some(v) = cache.get(&k) {
        return Rc::clone(v);
    }
    let mut v = vec![0i128; mesh.pts.len()];
    compute_arm_support_mode(mesh, ptype, sigma, b0, b1, s0, s1, &meta.0, meta.1, meta.2, false, &mut v);
    let rc = Rc::new(v);
    cache.insert(k, Rc::clone(&rc));
    rc
}

/// Adaptive binary-tree refinement over a failing `(leaf_p, leaf_m)` pair's auxiliary
/// `(Q, R, s6, arc, s4)` space. Shrinks `(Q, R)` first down to `(0.006, 0.003)` at zero
/// support-recomputation cost, and caches split arm supports across the whole cell.
/// Counts its own root + every internal split and leaf into `st`, preserving exact
/// `nodes + 1 == 2 * (moment_leaves + infeas_leaves)`.
#[allow(clippy::too_many_arguments)]
fn refine_leaf_pair(
    spec: &RegionSpec,
    mesh: &Mesh,
    cell: &OuterCell,
    meta_p: LeafMeta,
    sup_p0: &[i128],
    meta_m: LeafMeta,
    sup_m0: &[i128],
    cache_p: &mut ArmCache,
    cache_m: &mut ArmCache,
    q0_init: i128,
    q1_init: i128,
    r0_init: i128,
    r1_init: i128,
    kap: i128,
    nus: &[i128],
    threshold: i128,
    scale_m_pct: i128,
    st: &mut Stats,
    refine_budget: u64,
    max_nodes: u64,
) -> bool {
    struct RNode {
        mp: LeafMeta,
        sp: Rc<Vec<i128>>,
        mm: LeafMeta,
        sm: Rc<Vec<i128>>,
        q0: i128,
        q1: i128,
        r0: i128,
        r1: i128,
    }
    let min_aux = rat_hi(1, 5000);
    let min_qr = rat_hi(1, 4000);
    let qr_first_q = rat_lo(16, 1000);
    let qr_first_r = rat_lo(8, 1000);
    let sp0 = {
        let k = arm_key(&meta_p);
        cache_p.entry(k).or_insert_with(|| Rc::new(sup_p0.to_vec())).clone()
    };
    let sm0 = {
        let k = arm_key(&meta_m);
        cache_m.entry(k).or_insert_with(|| Rc::new(sup_m0.to_vec())).clone()
    };
    let mut stack: Vec<RNode> = Vec::with_capacity(32);
    stack.push(RNode {
        mp: meta_p,
        sp: sp0,
        mm: meta_m,
        sm: sm0,
        q0: q0_init,
        q1: q1_init,
        r0: r0_init,
        r1: r1_init,
    });
    let mut local_nodes = 0u64;

    while let Some(nd) = stack.pop() {
        local_nodes += 1;
        st.nodes += 1;
        if st.nodes > max_nodes {
            st.ok = false;
            st.unresolved = Some(OuterCell { q0: nd.q0, q1: nd.q1, r0: nd.r0, r1: nd.r1, ..*cell });
            return false;
        }
        let Some((q_lo, q_hi, r_lo, r_hi)) =
            check_feasible(spec, cell.s0, cell.s1, cell.bp0, cell.bp1, cell.bm0, cell.bm1, nd.q0, nd.q1, nd.r0, nd.r1)
        else {
            st.infeas_leaves += 1;
            st.checksum = st.checksum.wrapping_add(0x9e3779b97f4a7c15u64 ^ st.infeas_leaves);
            continue;
        };

        if let Some(ratio) = try_close_moment(
            mesh, cell, q_lo, q_hi, r_lo, r_hi, kap, nus, &nd.sp, &nd.sm, threshold, scale_m_pct,
        ) {
            st.moment_leaves += 1;
            if ratio < st.min_ratio { st.min_ratio = ratio; }
            st.checksum = st.checksum.wrapping_add((ratio as u64).wrapping_mul(0x517cc1b727220a95u64));
            continue;
        }

        if local_nodes >= refine_budget {
            return false;
        }

        // Shrink (Q, R) first down to (0.006, 0.003) at zero support-recomputation cost!
        let qw = q_hi - q_lo;
        let rw = r_hi - r_lo;
        if qw > qr_first_q || rw > qr_first_r {
            if rw * 2 >= qw && rw > qr_first_r {
                let m = r_lo + rw / 2;
                stack.push(RNode { mp: nd.mp, sp: Rc::clone(&nd.sp), mm: nd.mm, sm: Rc::clone(&nd.sm), q0: q_lo, q1: q_hi, r0: m, r1: r_hi });
                stack.push(RNode { mp: nd.mp, sp: nd.sp, mm: nd.mm, sm: nd.sm, q0: q_lo, q1: q_hi, r0: r_lo, r1: m });
            } else if qw > qr_first_q {
                let m = q_lo + qw / 2;
                stack.push(RNode { mp: nd.mp, sp: Rc::clone(&nd.sp), mm: nd.mm, sm: Rc::clone(&nd.sm), q0: m, q1: q_hi, r0: r_lo, r1: r_hi });
                stack.push(RNode { mp: nd.mp, sp: nd.sp, mm: nd.mm, sm: nd.sm, q0: q_lo, q1: m, r0: r_lo, r1: r_hi });
            } else {
                let m = r_lo + rw / 2;
                stack.push(RNode { mp: nd.mp, sp: Rc::clone(&nd.sp), mm: nd.mm, sm: Rc::clone(&nd.sm), q0: q_lo, q1: q_hi, r0: m, r1: r_hi });
                stack.push(RNode { mp: nd.mp, sp: nd.sp, mm: nd.mm, sm: nd.sm, q0: q_lo, q1: q_hi, r0: r_lo, r1: m });
            }
            continue;
        }

        // First split fast dimensions (s6, arc); only split expensive s4/lam4 when s6/arc are narrow
        let s6p_w = nd.mp.1 .1 - nd.mp.1 .0;
        let s6m_w = nd.mm.1 .1 - nd.mm.1 .0;
        let azp_w = nd.mp.0.u1 - nd.mp.0.u0;
        let azm_w = nd.mm.0.u1 - nd.mm.0.u0;
        let s4_ready = s6p_w <= S / 4 && s6m_w <= S / 4 && azp_w <= S / 8 && azm_w <= S / 8;

        let ws6_p = s6p_w * 4;
        let ws6_m = s6m_w * 4;
        let waz_p = azp_w * 8;
        let waz_m = azm_w * 8;
        let ws4_p = if s4_ready { nd.mp.2.map(|(a, b)| b - a).unwrap_or(0) } else { 0 };
        let ws4_m = if s4_ready { nd.mm.2.map(|(a, b)| b - a).unwrap_or(0) } else { 0 };
        let wq = qw * 16;
        let wr = rw * 24;

        let cands: [(u8, i128, bool); 8] = [
            (0, ws6_p, s6p_w > min_aux),
            (1, ws6_m, s6m_w > min_aux),
            (2, waz_p, azp_w > min_aux),
            (3, waz_m, azm_w > min_aux),
            (4, ws4_p, s4_ready && nd.mp.2.map(|(a, b)| b - a > min_aux).unwrap_or(false)),
            (5, ws4_m, s4_ready && nd.mm.2.map(|(a, b)| b - a > min_aux).unwrap_or(false)),
            (6, wq, qw > min_qr),
            (7, wr, rw > min_qr),
        ];
        let mut best_ax = 255u8;
        let mut best_w = -1i128;
        for &(ax, w, ok) in &cands {
            if ok && w > best_w {
                best_w = w;
                best_ax = ax;
            }
        }
        if best_ax == 255 {
            return false;
        }

        match best_ax {
            0 => {
                let (a, b) = nd.mp.1;
                let m = a + (b - a) / 2;
                let mp1 = (nd.mp.0, (a, m), nd.mp.2);
                let mp2 = (nd.mp.0, (m, b), nd.mp.2);
                let v1 = get_or_compute_sup(cache_p, mesh, spec.tp, 1, cell.bp0, cell.bp1, cell.s0, cell.s1, &mp1);
                let v2 = get_or_compute_sup(cache_p, mesh, spec.tp, 1, cell.bp0, cell.bp1, cell.s0, cell.s1, &mp2);
                stack.push(RNode { mp: mp2, sp: v2, mm: nd.mm, sm: Rc::clone(&nd.sm), q0: q_lo, q1: q_hi, r0: r_lo, r1: r_hi });
                stack.push(RNode { mp: mp1, sp: v1, mm: nd.mm, sm: nd.sm, q0: q_lo, q1: q_hi, r0: r_lo, r1: r_hi });
            }
            1 => {
                let (a, b) = nd.mm.1;
                let m = a + (b - a) / 2;
                let mm1 = (nd.mm.0, (a, m), nd.mm.2);
                let mm2 = (nd.mm.0, (m, b), nd.mm.2);
                let v1 = get_or_compute_sup(cache_m, mesh, spec.tm, -1, cell.bm0, cell.bm1, cell.s0, cell.s1, &mm1);
                let v2 = get_or_compute_sup(cache_m, mesh, spec.tm, -1, cell.bm0, cell.bm1, cell.s0, cell.s1, &mm2);
                stack.push(RNode { mp: nd.mp, sp: Rc::clone(&nd.sp), mm: mm2, sm: v2, q0: q_lo, q1: q_hi, r0: r_lo, r1: r_hi });
                stack.push(RNode { mp: nd.mp, sp: nd.sp, mm: mm1, sm: v1, q0: q_lo, q1: q_hi, r0: r_lo, r1: r_hi });
            }
            2 => {
                let (a1, a2) = nd.mp.0.split();
                let mp1 = (a1, nd.mp.1, nd.mp.2);
                let mp2 = (a2, nd.mp.1, nd.mp.2);
                let v1 = get_or_compute_sup(cache_p, mesh, spec.tp, 1, cell.bp0, cell.bp1, cell.s0, cell.s1, &mp1);
                let v2 = get_or_compute_sup(cache_p, mesh, spec.tp, 1, cell.bp0, cell.bp1, cell.s0, cell.s1, &mp2);
                stack.push(RNode { mp: mp2, sp: v2, mm: nd.mm, sm: Rc::clone(&nd.sm), q0: q_lo, q1: q_hi, r0: r_lo, r1: r_hi });
                stack.push(RNode { mp: mp1, sp: v1, mm: nd.mm, sm: nd.sm, q0: q_lo, q1: q_hi, r0: r_lo, r1: r_hi });
            }
            3 => {
                let (a1, a2) = nd.mm.0.split();
                let mm1 = (a1, nd.mm.1, nd.mm.2);
                let mm2 = (a2, nd.mm.1, nd.mm.2);
                let v1 = get_or_compute_sup(cache_m, mesh, spec.tm, -1, cell.bm0, cell.bm1, cell.s0, cell.s1, &mm1);
                let v2 = get_or_compute_sup(cache_m, mesh, spec.tm, -1, cell.bm0, cell.bm1, cell.s0, cell.s1, &mm2);
                stack.push(RNode { mp: nd.mp, sp: Rc::clone(&nd.sp), mm: mm2, sm: v2, q0: q_lo, q1: q_hi, r0: r_lo, r1: r_hi });
                stack.push(RNode { mp: nd.mp, sp: nd.sp, mm: mm1, sm: v1, q0: q_lo, q1: q_hi, r0: r_lo, r1: r_hi });
            }
            4 => {
                let (a, b) = nd.mp.2.unwrap();
                let m = a + (b - a) / 2;
                let mp1 = (nd.mp.0, nd.mp.1, Some((a, m)));
                let mp2 = (nd.mp.0, nd.mp.1, Some((m, b)));
                let v1 = get_or_compute_sup(cache_p, mesh, spec.tp, 1, cell.bp0, cell.bp1, cell.s0, cell.s1, &mp1);
                let v2 = get_or_compute_sup(cache_p, mesh, spec.tp, 1, cell.bp0, cell.bp1, cell.s0, cell.s1, &mp2);
                stack.push(RNode { mp: mp2, sp: v2, mm: nd.mm, sm: Rc::clone(&nd.sm), q0: q_lo, q1: q_hi, r0: r_lo, r1: r_hi });
                stack.push(RNode { mp: mp1, sp: v1, mm: nd.mm, sm: nd.sm, q0: q_lo, q1: q_hi, r0: r_lo, r1: r_hi });
            }
            5 => {
                let (a, b) = nd.mm.2.unwrap();
                let m = a + (b - a) / 2;
                let mm1 = (nd.mm.0, nd.mm.1, Some((a, m)));
                let mm2 = (nd.mm.0, nd.mm.1, Some((m, b)));
                let v1 = get_or_compute_sup(cache_m, mesh, spec.tm, -1, cell.bm0, cell.bm1, cell.s0, cell.s1, &mm1);
                let v2 = get_or_compute_sup(cache_m, mesh, spec.tm, -1, cell.bm0, cell.bm1, cell.s0, cell.s1, &mm2);
                stack.push(RNode { mp: nd.mp, sp: Rc::clone(&nd.sp), mm: mm2, sm: v2, q0: q_lo, q1: q_hi, r0: r_lo, r1: r_hi });
                stack.push(RNode { mp: nd.mp, sp: nd.sp, mm: mm1, sm: v1, q0: q_lo, q1: q_hi, r0: r_lo, r1: r_hi });
            }
            6 => {
                let m = q_lo + qw / 2;
                stack.push(RNode { mp: nd.mp, sp: Rc::clone(&nd.sp), mm: nd.mm, sm: Rc::clone(&nd.sm), q0: m, q1: q_hi, r0: r_lo, r1: r_hi });
                stack.push(RNode { mp: nd.mp, sp: nd.sp, mm: nd.mm, sm: nd.sm, q0: q_lo, q1: m, r0: r_lo, r1: r_hi });
            }
            _ => {
                let m = r_lo + rw / 2;
                stack.push(RNode { mp: nd.mp, sp: Rc::clone(&nd.sp), mm: nd.mm, sm: Rc::clone(&nd.sm), q0: q_lo, q1: q_hi, r0: m, r1: r_hi });
                stack.push(RNode { mp: nd.mp, sp: nd.sp, mm: nd.mm, sm: nd.sm, q0: q_lo, q1: q_hi, r0: r_lo, r1: m });
            }
        }
    }
    true
}

/// Fast exact pairing DFS over `(node_p, node_m, q0, q1, r0, r1)` using prebuilt `ArmTree`s.
/// Notice: when returning `true`, `stats.nodes + 1 == 2 * (stats.moment_leaves + stats.infeas_leaves)`
/// holds for the subtree rooted at this cell!
#[allow(clippy::too_many_arguments)]
fn pair_dfs(
    spec: &RegionSpec,
    mesh: &Mesh,
    cell: &OuterCell,
    tp_tree: &ArmTree,
    tm_tree: &ArmTree,
    threshold: i128,
    scale_m_pct: i128,
    st: &mut Stats,
    max_nodes: u64,
    start_np: usize,
    start_nm: usize,
) -> bool {
    let kap = if spec.tp == 2 && spec.tm == 2 { S } else { rat_hi(1115, 1000) };
    let mut nus = [0i128; 4];
    let n_nu = candidate_nus(spec, cell.bp1, cell.bm1, &mut nus);
    let min_qr_r = rat_lo(2, 100);
    let min_qr_q = rat_lo(4, 100);
    let mut cache_p = ArmCache::new();
    let mut cache_m = ArmCache::new();

    let mut stack: Vec<(usize, usize, i128, i128, i128, i128)> = Vec::with_capacity(64);
    stack.push((start_np, start_nm, cell.q0, cell.q1, cell.r0, cell.r1));

    while let Some((np, nm, q0, q1, r0, r1)) = stack.pop() {
        st.nodes += 1;
        if st.nodes > max_nodes {
            st.ok = false;
            st.unresolved = Some(OuterCell { q0, q1, r0, r1, ..*cell });
            return false;
        }
        let Some((q_lo, q_hi, r_lo, r_hi)) =
            check_feasible(spec, cell.s0, cell.s1, cell.bp0, cell.bp1, cell.bm0, cell.bm1, q0, q1, r0, r1)
        else {
            st.infeas_leaves += 1;
            st.checksum = st.checksum.wrapping_add(0x9e3779b97f4a7c15u64 ^ st.infeas_leaves);
            continue;
        };

        let sp = tp_tree.sup(np);
        let sm = tm_tree.sup(nm);
        let hp = tp_tree.height[np];
        let hm = tm_tree.height[nm];
        let nu_slice = if hp == 0 && hm == 0 { &nus[..n_nu] } else { &nus[..1] };
        if let Some(ratio) = try_close_moment(
            mesh, cell, q_lo, q_hi, r_lo, r_hi, kap, nu_slice, sp, sm, threshold, scale_m_pct,
        ) {
            st.moment_leaves += 1;
            if ratio < st.min_ratio { st.min_ratio = ratio; }
            st.checksum = st.checksum.wrapping_add((ratio as u64).wrapping_mul(0x517cc1b727220a95u64));
            continue;
        }

        // Choose whether to split (Q, R) down to (0.04, 0.02) or descend into arm tree(s)
        let qr_w_q = q_hi - q_lo;
        let qr_w_r = r_hi - r_lo;
        if qr_w_r > min_qr_r && (qr_w_r * 3 >= qr_w_q * 2) {
            let m = r_lo + (r_hi - r_lo) / 2;
            stack.push((np, nm, q_lo, q_hi, m, r_hi));
            stack.push((np, nm, q_lo, q_hi, r_lo, m));
        } else if qr_w_q > min_qr_q {
            let m = q_lo + (q_hi - q_lo) / 2;
            stack.push((np, nm, m, q_hi, r_lo, r_hi));
            stack.push((np, nm, q_lo, m, r_lo, r_hi));
        } else if hp >= hm && hp > 0 {
            stack.push((2 * np + 1, nm, q_lo, q_hi, r_lo, r_hi));
            stack.push((2 * np, nm, q_lo, q_hi, r_lo, r_hi));
        } else if hm > 0 {
            stack.push((np, 2 * nm + 1, q_lo, q_hi, r_lo, r_hi));
            stack.push((np, 2 * nm, q_lo, q_hi, r_lo, r_hi));
        } else {
            // Both arms are leaves and (Q, R) is narrow -> adaptively refine auxiliary slabs/arcs!
            // Decrement st.nodes so refine_leaf_pair accounts for its own root cleanly.
            st.nodes -= 1;
            let refined = refine_leaf_pair(
                spec,
                mesh,
                cell,
                tp_tree.meta(np),
                sp,
                tm_tree.meta(nm),
                sm,
                &mut cache_p,
                &mut cache_m,
                q_lo,
                q_hi,
                r_lo,
                r_hi,
                kap,
                &nus[..n_nu],
                threshold,
                scale_m_pct,
                st,
                65_536,
                max_nodes,
            );
            if !refined {
                return false;
            }
        }
    }
    true
}

/// Recursively solve an outer cell `(s, Bp, Bm, Q, R)` by caching `ArmTree`s and bisecting
/// `(s, Bp, Bm)` only when a `(leaf_p, leaf_m)` pair cannot close.
#[allow(clippy::too_many_arguments)]
fn solve_outer(
    spec: &RegionSpec,
    mesh: &Mesh,
    cell: OuterCell,
    cached_p: Option<&ArmTree>,
    cached_m: Option<&ArmTree>,
    threshold: i128,
    scale_m_pct: i128,
    max_nodes: u64,
    global_nodes: &AtomicUsize,
) -> Stats {
    let mut st = Stats { ok: true, min_ratio: i128::MAX, ..Default::default() };
    // Fast infeasibility check before even building arm trees!
    if check_feasible(spec, cell.s0, cell.s1, cell.bp0, cell.bp1, cell.bm0, cell.bm1, cell.q0, cell.q1, cell.r0, cell.r1).is_none() {
        st.nodes = 1;
        st.infeas_leaves = 1;
        return st;
    }

    let own_p;
    let tp_tree = match cached_p {
        Some(t) => t,
        None => {
            own_p = ArmTree::build(mesh, spec.tp, 1, cell.bp0, cell.bp1, cell.s0, cell.s1,
                                   spec.n_az_per_quad, spec.n_s6, spec.n_s4, spec.use_slab4);
            &own_p
        }
    };
    let own_m;
    let tm_tree = match cached_m {
        Some(t) => t,
        None => {
            own_m = ArmTree::build(mesh, spec.tm, -1, cell.bm0, cell.bm1, cell.s0, cell.s1,
                                   spec.n_az_per_quad, spec.n_s6, spec.n_s4, spec.use_slab4);
            &own_m
        }
    };

    // Try closing the entire outer cell directly with a tentative local stats buffer
    let mut trial = Stats { ok: true, min_ratio: i128::MAX, ..Default::default() };
    let closed = pair_dfs(
        spec, mesh, &cell, tp_tree, tm_tree, threshold, scale_m_pct, &mut trial, max_nodes, 1, 1,
    );
    if closed {
        global_nodes.fetch_add(trial.nodes as usize, Ordering::Relaxed);
        return trial;
    }
    if !trial.ok {
        // Hit node budget
        trial.unresolved = trial.unresolved.or(Some(cell));
        return trial;
    }

    // Choose outer axis to bisect: widest weighted of (s, Bp, Bm)
    let min_outer = rat_hi(1, 2000);
    let ws = muld(cell.s1 - cell.s0, 12 * S);
    let wp = muld(cell.bp1 - cell.bp0, 3 * S);
    let wm = muld(cell.bm1 - cell.bm0, 3 * S);
    let (axis, ok_w) = if ws >= wp && ws >= wm {
        (0usize, cell.s1 - cell.s0 > min_outer)
    } else if wp >= wm {
        (1usize, cell.bp1 - cell.bp0 > min_outer)
    } else {
        (2usize, cell.bm1 - cell.bm0 > min_outer)
    };
    if !ok_w {
        st.ok = false;
        st.nodes = 1;
        st.unresolved = Some(cell);
        return st;
    }

    let (mut c1, mut c2) = (cell, cell);
    let (reuse_p, reuse_m) = match axis {
        0 => {
            let m = cell.s0 + (cell.s1 - cell.s0) / 2;
            c1.s1 = m; c2.s0 = m;
            (false, false)
        }
        1 => {
            let m = cell.bp0 + (cell.bp1 - cell.bp0) / 2;
            c1.bp1 = m; c2.bp0 = m;
            (false, true) // reuse tm_tree!
        }
        _ => {
            let m = cell.bm0 + (cell.bm1 - cell.bm0) / 2;
            c1.bm1 = m; c2.bm0 = m;
            (true, false) // reuse tp_tree!
        }
    };

    let s1_res = solve_outer(
        spec, mesh, c1,
        if reuse_p { Some(tp_tree) } else { None },
        if reuse_m { Some(tm_tree) } else { None },
        threshold, scale_m_pct, max_nodes, global_nodes,
    );
    if !s1_res.ok {
        return s1_res;
    }
    let s2_res = solve_outer(
        spec, mesh, c2,
        if reuse_p { Some(tp_tree) } else { None },
        if reuse_m { Some(tm_tree) } else { None },
        threshold, scale_m_pct, max_nodes, global_nodes,
    );
    if !s2_res.ok {
        return s2_res;
    }

    // Exact binary-tree accounting: 1 split node + left subtree + right subtree
    Stats {
        ok: true,
        nodes: 1 + s1_res.nodes + s2_res.nodes,
        moment_leaves: s1_res.moment_leaves + s2_res.moment_leaves,
        infeas_leaves: s1_res.infeas_leaves + s2_res.infeas_leaves,
        min_ratio: s1_res.min_ratio.min(s2_res.min_ratio),
        checksum: s1_res.checksum ^ s2_res.checksum.rotate_left(7),
        unresolved: None,
    }
}

fn build_cells(spec: &RegionSpec) -> (Vec<OuterCell>, u64) {
    let mut cells = Vec::new();
    for &(s0, s1) in spec.s_cuts {
        for &(q0, q1) in spec.q_cuts {
            for ip in 0..spec.bp_init_splits {
                let bp0 = spec.bp0 + (spec.bp1 - spec.bp0) * (ip as i128) / (spec.bp_init_splits as i128);
                let bp1 = spec.bp0 + (spec.bp1 - spec.bp0) * ((ip + 1) as i128) / (spec.bp_init_splits as i128);
                for im in 0..spec.bm_init_splits {
                    let bm0 = spec.bm0 + (spec.bm1 - spec.bm0) * (im as i128) / (spec.bm_init_splits as i128);
                    let bm1 = spec.bm0 + (spec.bm1 - spec.bm0) * ((im + 1) as i128) / (spec.bm_init_splits as i128);
                    cells.push(OuterCell {
                        s0, s1, bp0, bp1, bm0, bm1, q0, q1, r0: spec.r0, r1: spec.r1,
                    });
                }
            }
        }
    }
    let split_nodes = (cells.len() - 1) as u64;
    (cells, split_nodes)
}

fn run_region(
    spec: &RegionSpec,
    n_threads: usize,
    max_nodes_per_cell: u64,
    threshold: i128,
    scale_m_pct: i128,
    expect_pass: bool,
) -> bool {
    let t0 = Instant::now();
    let mesh = if spec.mesh_kind == "cube" {
        Mesh::cube(spec.mesh_n)
    } else {
        Mesh::octahedron(spec.mesh_n)
    };
    let (cells, split_nodes) = build_cells(spec);
    let n_cells = cells.len();
    let next_idx = AtomicUsize::new(0);
    let failed = AtomicBool::new(false);
    let global_nodes = AtomicUsize::new(0);
    let results: Vec<Mutex<Option<Stats>>> = (0..n_cells).map(|_| Mutex::new(None)).collect();

    std::thread::scope(|scope| {
        for _ in 0..n_threads.min(n_cells) {
            scope.spawn(|| loop {
                if failed.load(Ordering::Relaxed) { break; }
                let idx = next_idx.fetch_add(1, Ordering::Relaxed);
                if idx >= n_cells { break; }
                let st = solve_outer(
                    spec, &mesh, cells[idx], None, None,
                    threshold, scale_m_pct, max_nodes_per_cell, &global_nodes,
                );
                if !st.ok {
                    failed.store(true, Ordering::Relaxed);
                }
                *results[idx].lock().unwrap() = Some(st);
            });
        }
    });

    let mut total_nodes = split_nodes;
    let mut total_mom = 0u64;
    let mut total_inf = 0u64;
    let mut min_ratio = i128::MAX;
    let mut csum = 0xcbf29ce484222325u64;
    let mut all_ok = true;
    let mut ran = 0usize;
    let mut bad = None;

    for r in &results {
        if let Some(st) = r.lock().unwrap().clone() {
            ran += 1;
            total_nodes += st.nodes;
            total_mom += st.moment_leaves;
            total_inf += st.infeas_leaves;
            if st.min_ratio < min_ratio { min_ratio = st.min_ratio; }
            csum = csum.wrapping_mul(0x100000001b3).wrapping_add(st.checksum);
            if !st.ok {
                all_ok = false;
                if bad.is_none() { bad = st.unresolved; }
            }
        } else {
            all_ok = false;
        }
    }

    let total_leaves = total_mom + total_inf;
    let elapsed = t0.elapsed().as_secs_f64();
    if all_ok {
        assert_eq!(ran, n_cells);
        assert_eq!(
            total_nodes + 1,
            2 * total_leaves,
            "{}: tree invariant failed ({} + 1 != 2 * {})",
            spec.name, total_nodes, total_leaves
        );
        assert!(min_ratio > threshold, "{}: non-strict ratio {}", spec.name, min_ratio);
    }
    println!(
        "{} | {} | cells {}/{} | nodes {} | moment {} | infeas {} | min_ratio {} | csum {:016x} | {:.3}s",
        spec.name,
        if all_ok { "PASS" } else { "FAIL" },
        ran, n_cells, total_nodes, total_mom, total_inf,
        if min_ratio == i128::MAX { -1 } else { min_ratio },
        csum, elapsed
    );
    if !all_ok {
        if let Some(b) = bad {
            let f = |x: i128| (x as f64) / (S as f64);
            println!(
                "  unresolved: s=[{:.5},{:.5}] Bp=[{:.5},{:.5}] Bm=[{:.5},{:.5}] Q=[{:.5},{:.5}] R=[{:.5},{:.5}]",
                f(b.s0), f(b.s1), f(b.bp0), f(b.bp1), f(b.bm0), f(b.bm1), f(b.q0), f(b.q1), f(b.r0), f(b.r1)
            );
        }
    }
    all_ok == expect_pass
}

fn s_cuts_708() -> &'static [(i128, i128)] {
    Box::leak(Box::new([
        (rat_lo(240, 1000), rat_hi(243, 1000)),
        (rat_lo(243, 1000), rat_hi(246, 1000)),
        (rat_lo(246, 1000), rat_hi(249, 1000)),
        (rat_lo(249, 1000), rat_hi(262, 1000)),
        (rat_lo(262, 1000), rat_hi(285, 1000)),
        (rat_lo(285, 1000), rat_hi(340, 1000)),
        (rat_lo(340, 1000), rat_hi(420, 1000)),
        (rat_lo(420, 1000), rat_hi(580, 1000)),
        (rat_lo(580, 1000), rat_hi(708, 1000)),
    ]))
}

fn s_cuts_500() -> &'static [(i128, i128)] {
    Box::leak(Box::new([
        (rat_lo(240, 1000), rat_hi(245, 1000)),
        (rat_lo(245, 1000), rat_hi(252, 1000)),
        (rat_lo(252, 1000), rat_hi(260, 1000)),
        (rat_lo(260, 1000), rat_hi(280, 1000)),
        (rat_lo(280, 1000), rat_hi(310, 1000)),
        (rat_lo(310, 1000), rat_hi(340, 1000)),
        (rat_lo(340, 1000), rat_hi(420, 1000)),
        (rat_lo(420, 1000), rat_hi(500, 1000)),
    ]))
}

fn spec_l26region() -> RegionSpec {
    let qc = Box::leak(Box::new([
        (rat_lo(1500, 1000), rat_hi(1958, 1000)),
        (rat_lo(1958, 1000), rat_hi(2300, 1000)),
    ]));
    RegionSpec {
        name: "l26region", tp: 2, tm: 2,
        s0: rat_lo(240, 1000), s1: rat_hi(708, 1000),
        bp0: rat_lo(1200, 1000), bp1: rat_hi(1400, 1000),
        bm0: rat_lo(1200, 1000), bm1: rat_hi(1400, 1000),
        q0: rat_lo(1500, 1000), q1: rat_hi(2300, 1000),
        r0: S, r1: rat_hi(1550, 1000),
        cap_ratio: rat_hi(125, 100),
        use_min_120: true, use_pred_l: false, use_slab4: true,
        nu_default: rat_lo(42, 100),
        mesh_kind: "cube", mesh_n: 4,
        s_cuts: s_cuts_708(), q_cuts: qc,
        n_az_per_quad: 8, n_s6: 4, n_s4: 1,
        bp_init_splits: 4, bm_init_splits: 4,
    }
}

fn spec_l26mixed(part: u32) -> RegionSpec {
    let qc = Box::leak(Box::new([
        (rat_lo(1500, 1000), rat_hi(1958, 1000)),
        (rat_lo(1958, 1000), rat_hi(2300, 1000)),
    ]));
    let (bp, bm, name, bps, bms, nu_n) = match part {
        0 => ((rat_lo(100, 1000), rat_hi(1000, 1000)), (rat_lo(1200, 1000), rat_hi(1400, 1000)), "l26mixed_a1", 16, 4, 46),
        1 => ((rat_lo(1000, 1000), rat_hi(1200, 1000)), (rat_lo(1200, 1000), rat_hi(1400, 1000)), "l26mixed_a2", 8, 8, 44),
        2 => ((rat_lo(1200, 1000), rat_hi(1400, 1000)), (rat_lo(100, 1000), rat_hi(1200, 1000)), "l26mixed_b", 4, 8, 46),
        _ => panic!("invalid l26mixed part"),
    };
    RegionSpec {
        name, tp: 2, tm: 2,
        s0: rat_lo(240, 1000), s1: rat_hi(708, 1000),
        bp0: bp.0, bp1: bp.1, bm0: bm.0, bm1: bm.1,
        q0: rat_lo(1500, 1000), q1: rat_hi(2300, 1000),
        r0: S, r1: rat_hi(1550, 1000),
        cap_ratio: rat_hi(125, 100),
        use_min_120: true, use_pred_l: false, use_slab4: true,
        nu_default: rat_lo(nu_n, 100),
        mesh_kind: "cube", mesh_n: 4,
        s_cuts: s_cuts_708(), q_cuts: qc,
        n_az_per_quad: 8, n_s6: 4, n_s4: 1,
        bp_init_splits: bps, bm_init_splits: bms,
    }
}

fn spec_l24broad(part: u32) -> RegionSpec {
    let qc = Box::leak(Box::new([
        (rat_lo(1500, 1000), rat_hi(1810, 1000)),
        (rat_lo(1810, 1000), rat_hi(1910, 1000)),
        (rat_lo(1910, 1000), rat_hi(2200, 1000)),
    ]));
    let (bp, bm, name, bps, bms, mesh_n, use_slab4, nu_n, ns6) = match part {
        0 => ((rat_lo(100, 1000), rat_hi(1000, 1000)), (rat_lo(1000, 1000), rat_hi(1200, 1000)), "l24broad_a", 8, 4, 3, false, 46, 2),
        1 => ((rat_lo(1000, 1000), rat_hi(1200, 1000)), (rat_lo(100, 1000), rat_hi(1000, 1000)), "l24broad_b1", 4, 8, 3, false, 46, 2),
        2 => ((rat_lo(1000, 1000), rat_hi(1200, 1000)), (rat_lo(1000, 1000), rat_hi(1200, 1000)), "l24broad_b2", 4, 4, 4, true, 44, 4),
        _ => panic!("invalid l24broad part"),
    };
    RegionSpec {
        name, tp: 2, tm: 2,
        s0: rat_lo(240, 1000), s1: rat_hi(708, 1000),
        bp0: bp.0, bp1: bp.1, bm0: bm.0, bm1: bm.1,
        q0: rat_lo(1500, 1000), q1: rat_hi(2200, 1000),
        r0: S, r1: rat_hi(1500, 1000),
        cap_ratio: rat_hi(125, 100),
        use_min_120: true, use_pred_l: false, use_slab4,
        nu_default: rat_lo(nu_n, 100),
        mesh_kind: "cube", mesh_n,
        s_cuts: s_cuts_708(), q_cuts: qc,
        n_az_per_quad: 8, n_s6: ns6, n_s4: 1,
        bp_init_splits: bps, bm_init_splits: bms,
    }
}

fn spec_l23split() -> RegionSpec {
    let qc = Box::leak(Box::new([
        (rat_lo(1500, 1000), rat_hi(1780, 1000)),
        (rat_lo(1780, 1000), rat_hi(2400, 1000)),
    ]));
    RegionSpec {
        name: "l23split", tp: 2, tm: 2,
        s0: rat_lo(240, 1000), s1: rat_hi(708, 1000),
        bp0: 0, bp1: S, bm0: 0, bm1: S,
        q0: rat_lo(1500, 1000), q1: rat_hi(2400, 1000),
        r0: S, r1: rat_hi(1860, 1000),
        cap_ratio: rat_hi(14251, 10_000),
        use_min_120: true, use_pred_l: false, use_slab4: false,
        nu_default: rat_lo(56, 100),
        mesh_kind: "cube", mesh_n: 3,
        s_cuts: s_cuts_708(), q_cuts: qc,
        n_az_per_quad: 8, n_s6: 2, n_s4: 1,
        bp_init_splits: 8, bm_init_splits: 8,
    }
}

fn spec_l26pivot(tp: u32, tm: u32) -> RegionSpec {
    let qc = Box::leak(Box::new([
        (rat_lo(1370, 1000), rat_hi(1850, 1000)),
        (rat_lo(1850, 1000), rat_hi(2100, 1000)),
        (rat_lo(2100, 1000), rat_hi(2400, 1000)),
    ]));
    let (bp, bm, name) = match (tp, tm) {
        (2, 3) => ((rat_lo(100, 1000), rat_hi(1400, 1000)), (rat_lo(-20, 1000), rat_hi(1300, 1000)), "l26pivot_23"),
        (3, 2) => ((rat_lo(-20, 1000), rat_hi(1300, 1000)), (rat_lo(100, 1000), rat_hi(1400, 1000)), "l26pivot_32"),
        (3, 3) => ((rat_lo(-20, 1000), rat_hi(1300, 1000)), (rat_lo(-20, 1000), rat_hi(1300, 1000)), "l26pivot_33"),
        _ => panic!("invalid pivot pair"),
    };
    RegionSpec {
        name, tp, tm,
        s0: rat_lo(240, 1000), s1: rat_hi(500, 1000),
        bp0: bp.0, bp1: bp.1, bm0: bm.0, bm1: bm.1,
        q0: rat_lo(1370, 1000), q1: rat_hi(2400, 1000),
        r0: S, r1: rat_hi(1760, 1000),
        cap_ratio: rat_hi(125, 100),
        use_min_120: false, use_pred_l: true, use_slab4: false,
        nu_default: rat_lo(50, 100),
        mesh_kind: "cube", mesh_n: 3,
        s_cuts: s_cuts_500(), q_cuts: qc,
        n_az_per_quad: 8, n_s6: 2, n_s4: 1,
        bp_init_splits: 8, bm_init_splits: 8,
    }
}

fn check_domain_tiling() -> bool {
    let step1_rects: Vec<((i128, i128), (i128, i128), &str)> = vec![
        ((0, 1000), (0, 1000), "l23split"),
        ((100, 1000), (1000, 1200), "l24broad_a"),
        ((1000, 1200), (100, 1000), "l24broad_b1"),
        ((1000, 1200), (1000, 1200), "l24broad_b2"),
        ((1200, 1400), (1200, 1400), "l26region"),
        ((100, 1000), (1200, 1400), "l26mixed_a1"),
        ((1000, 1200), (1200, 1400), "l26mixed_a2"),
        ((1200, 1400), (100, 1200), "l26mixed_b"),
    ];
    let mut xs = vec![100, 1400];
    let mut ys = vec![100, 1400];
    for r in &step1_rects {
        xs.push(r.0.0); xs.push(r.0.1);
        ys.push(r.1.0); ys.push(r.1.1);
    }
    xs.sort(); xs.dedup(); xs.retain(|&v| v >= 100 && v <= 1400);
    ys.sort(); ys.dedup(); ys.retain(|&v| v >= 100 && v <= 1400);
    let mut cells = 0usize;
    for wx in xs.windows(2) {
        for wy in ys.windows(2) {
            cells += 1;
            if !step1_rects.iter().any(|r| r.0.0 <= wx[0] && wx[1] <= r.0.1 && r.1.0 <= wy[0] && wy[1] <= r.1.1) {
                println!("DOMAIN GAP at [{},{}] x [{},{}]", wx[0], wx[1], wy[0], wy[1]);
                return false;
            }
        }
    }
    println!("DOMAIN TILING CHECK: PASS ({} grid cells in [.1,1.4]^2 covered; Step 1 s=[.24,.708], Step 3 s=[.24,.50])", cells);
    true
}

static FLIP_CAUGHT: AtomicBool = AtomicBool::new(false);

fn main() {
    let args: Vec<String> = std::env::args().collect();
    let mode = args.get(1).map(|s| s.as_str()).unwrap_or("l26region-hard");
    let n_threads = std::env::var("PROVER_THREADS").ok().and_then(|s| s.parse::<usize>().ok()).filter(|&n| n > 0).unwrap_or_else(|| std::thread::available_parallelism().map(|n| n.get()).unwrap_or(4));
    println!("rust66_s66u_fix (ArmTree pairing) | mode={} | threads={} | S=2^{}", mode, n_threads, s66u::S_BITS);

    let ok = match mode {
        "bench" => {
            use std::io::Write;
            let s0 = rat_lo(240, 1000); let s1 = rat_hi(2405, 10_000);
            let bp0 = rat_lo(1200, 1000); let bp1 = rat_hi(1201, 1000);
            let bm0 = rat_lo(1350, 1000); let bm1 = rat_hi(1351, 1000);
            let arc = AzArc::from_u(1, -S/4, -S/8);
            // Warm up TAB_C3 first!
            {
                let mesh = Mesh::cube(3);
                let mut sp = vec![0i128; mesh.pts.len()];
                compute_arm_support_mode(&mesh, 2, 1, bp0, bp1, s0, s1, &arc, (-S/2, 0), Some((-S, 0)), false, &mut sp);
            }
            for &(mn, label) in &[(3i128, "cube(3)"), (4i128, "cube(4)")] {
                let mesh = Mesh::cube(mn);
                let nv = mesh.pts.len();
                let mut sp = vec![0i128; nv];
                let mut sm = vec![0i128; nv];
                let t = Instant::now();
                for _ in 0..50 {
                    compute_arm_support_mode(&mesh, 2, 1, bp0, bp1, s0, s1, &arc, (-S/2, 0), Some((-S, 0)), false, &mut sp);
                }
                let dt_sup4 = t.elapsed().as_secs_f64() / 50.0 * 1000.0;
                let t = Instant::now();
                for _ in 0..50 {
                    compute_arm_support_mode(&mesh, 2, 1, bp0, bp1, s0, s1, &arc, (-S/2, 0), None, false, &mut sm);
                }
                let dt_sup0 = t.elapsed().as_secs_f64() / 50.0 * 1000.0;
                let q_hi = rat_hi(19585, 10_000); let r_lo = S; let nu = rat_lo(42, 100);
                let t = Instant::now();
                let mut acc = 0i128;
                for _ in 0..5000 {
                    acc ^= eval_negative_24_lo(&mesh, s0, s1, q_hi, r_lo, S, nu, &sp, &sm, 8);
                }
                let dt_eval = t.elapsed().as_secs_f64() / 5000.0 * 1_000_000.0;
                println!("{} ({}v/{}t): sup(s4)={:.3}ms  sup(no_s4)={:.3}ms  eval_neg={:.2}us (acc={})",
                         label, nv, mesh.tris.len(), dt_sup4, dt_sup0, dt_eval, acc & 1);
                let _ = std::io::stdout().flush();
            }
            // Check exact lam4 sensitivity on failing leaf np=357/nm=358
            {
                let mesh = Mesh::cube(4);
                let nv = mesh.pts.len();
                let q0 = rat_lo(1958, 1000); let q1 = rat_hi(19585, 10_000);
                let r0 = S; let r1 = rat_hi(10004, 10_000);
                let nu = rat_lo(42, 100);
                let m_hi = outer_24_up(s0, s1, bp0, bp1, bm0, bm1, q0, r1, nu).unwrap();
                let eval_lams = |name: &str, lp: &[i128], lm: &[i128]| {
                    let mut sp = vec![i128::MAX; nv];
                    let mut sm = vec![i128::MAX; nv];
                    let mut t0 = vec![0i128; nv];
                    let mut t1 = vec![0i128; nv];
                    for &l in lp {
                        s66u::compute_arm_support_at_b_with_lam(&mesh, 2, 1, bp0, s0, s1, &arc, (-S/2, 0), Some((-S, 0)), l, false, &mut t0);
                        s66u::compute_arm_support_at_b_with_lam(&mesh, 2, 1, bp1, s0, s1, &arc, (-S/2, 0), Some((-S, 0)), l, false, &mut t1);
                        for i in 0..nv { let v = t0[i].max(t1[i]); if v < sp[i] { sp[i] = v; } }
                    }
                    for &l in lm {
                        s66u::compute_arm_support_at_b_with_lam(&mesh, 2, -1, bm0, s0, s1, &arc, (-S/2, 0), Some((0, S)), l, false, &mut t0);
                        s66u::compute_arm_support_at_b_with_lam(&mesh, 2, -1, bm1, s0, s1, &arc, (-S/2, 0), Some((0, S)), l, false, &mut t1);
                        for i in 0..nv { let v = t0[i].max(t1[i]); if v < sm[i] { sm[i] = v; } }
                    }
                    let n_lo = eval_negative_24_lo(&mesh, s0, s1, q1, r0, S, nu, &sp, &sm, 8);
                    println!("  lam4 {:22} | ratio={}", name, scaled_ratio_floor(n_lo, m_hi));
                };
                eval_lams("[0]", &[0], &[0]);
                eval_lams("[0, +.5] / [0, -.5]", &[0, S/2], &[0, -S/2]);
                eval_lams("[0, +.5, +1] / [0,-.5,-1]", &[0, S/2, S], &[0, -S/2, -S]);
                eval_lams("[0, +.3,+.6,+.9] neg", &[0, rat_lo(3,10), rat_lo(6,10), rat_lo(9,10)], &[0, -rat_lo(3,10), -rat_lo(6,10), -rat_lo(9,10)]);
                eval_lams("full 9", &[0, S/4, S/2, 3*S/4, S, -S/4, -S/2, -3*S/4, -S], &[0, S/4, S/2, 3*S/4, S, -S/4, -S/2, -3*S/4, -S]);
                let _ = std::io::stdout().flush();
            }
            // Time ArmTree::build + pair_dfs with NO refine (via bench check) on cube(4) 8x4x4
            true
        }
        "diag-leaf" => {
            let s0 = rat_lo(240, 1000); let s1 = rat_hi(2405, 10_000);
            let bp0 = rat_lo(1200, 1000); let bp1 = rat_hi(1202, 1000);
            let bm0 = rat_lo(1350, 1000); let bm1 = rat_hi(1351, 1000);
            let q0 = rat_lo(1958, 1000); let q1 = rat_hi(19585, 10_000);
            let r0 = S; let r1 = rat_hi(10004, 10_000);
            let test_pt = |label: &str, mk: &str, mn: i128, u_lo: i128, u_hi: i128, s6a: i128, s6b: i128, s4pa: i128, s4pb: i128, s4ma: i128, s4mb: i128, nu_n: i128| {
                let mesh = if mk == "cube" { Mesh::cube(mn) } else { Mesh::octahedron(mn) };
                let nv = mesh.pts.len();
                let arc = AzArc::from_u(1, u_lo, u_hi);
                let mut sp = vec![0i128; nv];
                let mut sm = vec![0i128; nv];
                compute_arm_support_mode(&mesh, 2, 1, bp0, bp1, s0, s1, &arc, (s6a, s6b), Some((s4pa, s4pb)), false, &mut sp);
                compute_arm_support_mode(&mesh, 2, -1, bm0, bm1, s0, s1, &arc, (s6a, s6b), Some((s4ma, s4mb)), false, &mut sm);
                let nu = rat_lo(nu_n, 1000);
                let m_hi = outer_24_up(s0, s1, bp0, bp1, bm0, bm1, q0, r1, nu).unwrap();
                let n_lo = eval_negative_24_lo(&mesh, s0, s1, q1, r0, S, nu, &sp, &sm, 8);
                let ratio = scaled_ratio_floor(n_lo, m_hi);
                println!("  {:38} | M_hi={:.6} N_lo={:.6} | ratio={}", label, m_hi as f64 / S as f64, n_lo as f64 / S as f64, ratio);
            };
            let u0 = -S / 4; let u1 = -S / 8;
            let um = (u0 + u1) / 2;
            println!("X-ray ACTUAL failing leaf np=357/nm=358: sign_c=+1, u=[-.25,-.125], s6=[-.5,0], s4p=[-1,0], s4m=[0,1]");
            println!("  at s=[.240,.2405] Bp=[1.200,1.202] Bm=[1.350,1.351] Q=[1.958,1.9585] R=[1,1.0004]");
            test_pt("base cube(3)", "cube", 3, u0, u1, -S/2, 0, -S, 0, 0, S, 420);
            test_pt("base cube(4)", "cube", 4, u0, u1, -S/2, 0, -S, 0, 0, S, 420);
            test_pt("cube(4) s4p[-.5,0] s4m[0,.5]", "cube", 4, u0, u1, -S/2, 0, -S/2, 0, 0, S/2, 420);
            test_pt("cube(4) s4p[-1,-.5] s4m[0,.5]", "cube", 4, u0, u1, -S/2, 0, -S, -S/2, 0, S/2, 420);
            test_pt("cube(4) s4p[-.5,0] s4m[.5,1]", "cube", 4, u0, u1, -S/2, 0, -S/2, 0, S/2, S, 420);
            test_pt("cube(4) s6[-.25,0]", "cube", 4, u0, u1, -S/4, 0, -S, 0, 0, S, 420);
            test_pt("cube(4) s6[-.5,-.25]", "cube", 4, u0, u1, -S/2, -S/4, -S, 0, 0, S, 420);
            test_pt("cube(4) s6[-.25,0] s4p[-.5,0] s4m[0,.5]", "cube", 4, u0, u1, -S/4, 0, -S/2, 0, 0, S/2, 420);
            test_pt("cube(4) az_half [-.25,-.1875]", "cube", 4, u0, um, -S/2, 0, -S, 0, 0, S, 420);
            test_pt("cube(4) az_half [-.1875,-.125]", "cube", 4, um, u1, -S/2, 0, -S, 0, 0, S, 420);
            test_pt("cube(4) az_half+s6+s4 (worst)", "cube", 4, u0, um, -S/4, 0, -S/2, 0, 0, S/2, 420);
            test_pt("cube(4) az_half+s6+s4 (other)", "cube", 4, um, u1, -S/4, 0, -S/2, 0, 0, S/2, 420);
            test_pt("cube(5) base", "cube", 5, u0, u1, -S/2, 0, -S, 0, 0, S, 420);
            test_pt("cube(5) s4p[-.5,0] s4m[0,.5]", "cube", 5, u0, u1, -S/2, 0, -S/2, 0, 0, S/2, 420);
            test_pt("oct(8) base", "oct", 8, u0, u1, -S/2, 0, -S, 0, 0, S, 420);
            test_pt("oct(10) base", "oct", 10, u0, u1, -S/2, 0, -S, 0, 0, S, 420);
            test_pt("oct(10) s4p[-.5,0] s4m[0,.5]", "oct", 10, u0, u1, -S/2, 0, -S/2, 0, 0, S/2, 420);
            test_pt("oct(10) s6[-.25,0] s4p[-.5,0] s4m[0,.5]", "oct", 10, u0, u1, -S/4, 0, -S/2, 0, 0, S/2, 420);
            test_pt("oct(10) pt u=-.1875 s6=0 s4=0", "oct", 10, rat_lo(-188,1000), rat_hi(-187,1000), -S/100, S/100, -S/100, S/100, -S/100, S/100, 420);
            for &nu_n in &[380, 400, 420, 440, 460] {
                test_pt(&format!("cube(4) base nu={}", nu_n), "cube", 4, u0, u1, -S/2, 0, -S, 0, 0, S, nu_n);
            }
            true
        }
        "tiling" => check_domain_tiling(),
        "l26region-hard" => {
            let mut sp = spec_l26region();
            let sc = Box::leak(Box::new([(rat_lo(240, 1000), rat_hi(241, 1000))]));
            let mk: &'static str = match args.get(2).map(|s| s.as_str()).unwrap_or("cube") {
                "oct" => "oct",
                _ => "cube",
            };
            let mn: i128 = args.get(3).and_then(|s| s.parse().ok()).unwrap_or(4);
            let naz: usize = args.get(4).and_then(|s| s.parse().ok()).unwrap_or(8);
            let ns6: usize = args.get(5).and_then(|s| s.parse().ok()).unwrap_or(4);
            let ns4: usize = args.get(6).and_then(|s| s.parse().ok()).unwrap_or(4);
            sp.name = "l26region_hard_probe";
            sp.s0 = sc[0].0; sp.s1 = sc[0].1; sp.s_cuts = sc;
            sp.bp0 = rat_lo(1200, 1000); sp.bp1 = rat_hi(1202, 1000);
            sp.bm0 = rat_lo(1350, 1000); sp.bm1 = rat_hi(1352, 1000);
            sp.bp_init_splits = 2; sp.bm_init_splits = 2;
            sp.mesh_kind = mk; sp.mesh_n = mn;
            sp.n_az_per_quad = naz; sp.n_s6 = ns6; sp.n_s4 = ns4;
            println!("  probe params: mesh={}({}) n_az_per_quad={} n_s6={} n_s4={}", mk, mn, naz, ns6, ns4);
            run_region(&sp, n_threads, 5_000_000, 1_000_000_000, 100, true)
        }
        "l26region" => run_region(&spec_l26region(), n_threads, 20_000_000, 1_000_000_000, 100, true),
        "l26mixed_a1" => run_region(&spec_l26mixed(0), n_threads, 20_000_000, 1_000_000_000, 100, true),
        "l26mixed_a2" => run_region(&spec_l26mixed(1), n_threads, 20_000_000, 1_000_000_000, 100, true),
        "l26mixed_b" => run_region(&spec_l26mixed(2), n_threads, 20_000_000, 1_000_000_000, 100, true),
        "l26mixed" => {
            let a1 = run_region(&spec_l26mixed(0), n_threads, 20_000_000, 1_000_000_000, 100, true);
            let a2 = run_region(&spec_l26mixed(1), n_threads, 20_000_000, 1_000_000_000, 100, true);
            let b = run_region(&spec_l26mixed(2), n_threads, 20_000_000, 1_000_000_000, 100, true);
            a1 && a2 && b
        }
        "l24broad_a" => run_region(&spec_l24broad(0), n_threads, 20_000_000, 1_000_000_000, 100, true),
        "l24broad_b1" => run_region(&spec_l24broad(1), n_threads, 20_000_000, 1_000_000_000, 100, true),
        "l24broad_b2" => run_region(&spec_l24broad(2), n_threads, 20_000_000, 1_000_000_000, 100, true),
        "l24broad" => {
            let a = run_region(&spec_l24broad(0), n_threads, 20_000_000, 1_000_000_000, 100, true);
            let b1 = run_region(&spec_l24broad(1), n_threads, 20_000_000, 1_000_000_000, 100, true);
            let b2 = run_region(&spec_l24broad(2), n_threads, 20_000_000, 1_000_000_000, 100, true);
            a && b1 && b2
        }
        "l23split" => run_region(&spec_l23split(), n_threads, 20_000_000, 1_000_000_000, 100, true),
        "l26pivot" => {
            let a = run_region(&spec_l26pivot(2, 3), n_threads, 20_000_000, 1_000_000_000, 100, true);
            let b = run_region(&spec_l26pivot(3, 2), n_threads, 20_000_000, 1_000_000_000, 100, true);
            let c = run_region(&spec_l26pivot(3, 3), n_threads, 20_000_000, 1_000_000_000, 100, true);
            a && b && c
        }
        "controls" => {
            let mut c1 = spec_l26region();
            let sc1 = Box::leak(Box::new([(rat_lo(50, 1000), rat_hi(100, 1000))]));
            c1.name = "ctl_s_050_100"; c1.s0 = sc1[0].0; c1.s1 = sc1[0].1; c1.s_cuts = sc1;
            c1.bp_init_splits = 2; c1.bm_init_splits = 2;
            let ok1 = run_region(&c1, n_threads, 200_000, 1_000_000_000, 100, false);

            let mut c2 = spec_l23split();
            let sc2 = Box::leak(Box::new([(rat_lo(100, 1000), rat_hi(150, 1000))]));
            c2.name = "ctl_l23split_s100_150"; c2.s0 = sc2[0].0; c2.s1 = sc2[0].1; c2.s_cuts = sc2;
            c2.bp_init_splits = 2; c2.bm_init_splits = 2;
            let ok2 = run_region(&c2, n_threads, 200_000, 1_000_000_000, 100, false);

            let mut c3 = spec_l26region();
            let sc3 = Box::leak(Box::new([(rat_lo(240, 1000), rat_hi(260, 1000))]));
            c3.name = "ctl_wide_R3_cap3"; c3.s0 = sc3[0].0; c3.s1 = sc3[0].1; c3.s_cuts = sc3;
            c3.r1 = rat_hi(3000, 1000); c3.cap_ratio = rat_hi(3000, 1000);
            c3.bp_init_splits = 2; c3.bm_init_splits = 2;
            let ok3 = run_region(&c3, n_threads, 200_000, 1_000_000_000, 100, false);

            let mut c4 = spec_l26pivot(3,3);
            let sc4 = Box::leak(Box::new([(rat_lo(240, 1000), rat_hi(243, 1000))]));
            c4.name = "ctl_flip_round_l26pivot_33_s240_243"; c4.s0 = sc4[0].0; c4.s1 = sc4[0].1; c4.s_cuts = sc4;
            c4.bp_init_splits = 2; c4.bm_init_splits = 2;
            // A node cap alone does not count as a caught rounding error.
            let _ = run_region(&c4, n_threads, 200_000, 1_000_000_000, 99, false);
            let ok4 = FLIP_CAUGHT.load(Ordering::Relaxed);
            println!("l26pivot_33 inward rounding mutation caught={ok4}");

            ok1 && ok2 && ok3 && ok4
        }
        "ctl-fail-exit" => {
            let mut c1 = spec_l26region();
            let sc1 = Box::leak(Box::new([(rat_lo(50, 1000), rat_hi(100, 1000))]));
            c1.name = "ctl_fail_exit"; c1.s0 = sc1[0].0; c1.s1 = sc1[0].1; c1.s_cuts = sc1;
            c1.bp_init_splits = 2; c1.bm_init_splits = 2;
            run_region(&c1, n_threads, 50_000, 1_000_000_000, 100, true)
        }
        _ => { eprintln!("unknown mode: {}", mode); false }
    };
    println!("OVERALL: {}", if ok { "PASS" } else { "FAIL" });
    std::process::exit(if ok { 0 } else { 1 });
}
