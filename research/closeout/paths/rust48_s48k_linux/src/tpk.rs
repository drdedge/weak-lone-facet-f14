//! Clean-room exact `i128`/`U256` two-pivot meridian and 3D cube/octahedron volume kernel
//! for `S48k` (4+8 domain exclusions).
//!
//! Ported cleanly from `rust66_r10deps/src/tpk.rs` and `lf48b/m41.py` (`z41M` / `z41N`),
//! generalized for arbitrary chain lengths (`n = 8` long, `n = 4` short) and pivot depths
//! (`i = 2..=6`), with exact outward-rounded `G_j`, `c22low` first-pole cut, `e25third`
//! predecessor cut (`B = 0.8944` for `d_prev = 2/3`, `B = 1.333` for `d_prev = 0.8`),
//! strict Decision 6 inequality (`N_lo > 8*M_hi` / `Delta_lo * N_lo > 81`), and
//! complete binary tree invariant (`nodes + 1 == 2 * leaves`).

use crate::gm::{
    c_up, divd, divu, g3_enc, g4_enc, isqrt_u256, muld, mulu, sqd, squ, Mesh, S,
    S2, S_BITS,
};
use crate::u256::{div_ceil_i128, div_floor_i128, mul_div_ceil_i128, mul_div_floor_i128, U256};

// ---------------------------------------------------------------- arc maxima

#[derive(Clone, Copy, Debug)]
pub struct Arc {
    pub c0: i128,
    pub c1: i128,
    pub s0: (i128, i128),
    pub s1: (i128, i128),
    pub slo: i128,
    pub shi: i128,
}

impl Arc {
    pub fn new(c0: i128, c1: i128) -> Self {
        assert!(-S <= c0 && c0 <= c1 && c1 <= S);
        let c0_sq_hi = mulu(c0, c0);
        let c0_sq_lo = muld(c0, c0);
        let c1_sq_hi = mulu(c1, c1);
        let c1_sq_lo = muld(c1, c1);
        let s0 = (sqd((S - c0_sq_hi).max(0)), squ((S - c0_sq_lo).max(0)));
        let s1 = (sqd((S - c1_sq_hi).max(0)), squ((S - c1_sq_lo).max(0)));
        let m_hi = c0_sq_hi.max(c1_sq_hi);
        let n_lo = if c0 <= 0 && 0 <= c1 { 0 } else { c0_sq_lo.min(c1_sq_lo) };
        let slo = sqd((S - m_hi).max(0));
        let shi = squ((S - n_lo).max(0));
        Arc { c0, c1, s0, s1, slo, shi }
    }

    pub fn up(&self, px: i128, py: i128) -> i128 {
        let px2 = U256::mul_u128_u128(px.unsigned_abs(), px.unsigned_abs());
        let py2 = U256::mul_u128_u128(py.unsigned_abs(), py.unsigned_abs());
        let n2 = px2.add(py2);
        let r_val = isqrt_u256(n2).to_u128_checked() as i128;
        let r = if U256::mul_u128_u128(r_val as u128, r_val as u128) == n2 {
            r_val
        } else {
            r_val + 1
        };
        let v0 = mulu(self.c0, px) + mulu(if py >= 0 { self.s0.1 } else { self.s0.0 }, py);
        let v1 = mulu(self.c1, px) + mulu(if py >= 0 { self.s1.1 } else { self.s1.0 }, py);
        if py <= 0 {
            return v0.max(v1).min(r);
        }
        let s2u = U256::from_u128(S2 as u128);
        let lhs = px2.mul(s2u);
        let c1 = self.c1;
        let c0 = self.c0;
        let ge1 = if c1 <= 0 && 0 <= px {
            true
        } else if px >= 0 {
            lhs.ge(U256::mul_u128_u128(c1.unsigned_abs(), c1.unsigned_abs()).mul(n2))
        } else if c1 >= 0 {
            false
        } else {
            lhs.le(U256::mul_u128_u128(c1.unsigned_abs(), c1.unsigned_abs()).mul(n2))
        };
        if ge1 {
            return v1.min(r);
        }
        let le0 = if c0 >= 0 && px <= 0 {
            true
        } else if px <= 0 {
            lhs.ge(U256::mul_u128_u128(c0.unsigned_abs(), c0.unsigned_abs()).mul(n2))
        } else if c0 <= 0 {
            false
        } else {
            lhs.le(U256::mul_u128_u128(c0.unsigned_abs(), c0.unsigned_abs()).mul(n2))
        };
        if le0 {
            return v0.min(r);
        }
        r
    }

    #[inline]
    pub fn low(&self, px: i128, py: i128) -> i128 {
        -self.up(-px, -py)
    }
}

// ---------------------------------------------------------------- pivots

#[derive(Clone, Copy, Debug)]
pub struct Pivot {
    pub arc: Arc,
    pub rlo: i128,
    pub rhi: i128,
    pub depth: u32, // i in 2..=6
    pub j: u32,     // remaining tail index: (n + 1 - i), e.g., 7 for L_2, 6 for L_3, 5 for L_4, 3 for S_2, 2 for S_3
}

impl Pivot {
    #[inline]
    pub fn sup(&self, mut x_up: i128, e_up: i128) -> i128 {
        if x_up > e_up {
            x_up = e_up;
        }
        let g = c_up(self.j, divu(x_up, e_up));
        mulu(mulu(self.rhi, e_up), g)
    }

    #[inline]
    pub fn dot_up(&self, x_up: i128) -> i128 {
        mulu(if x_up >= 0 { self.rhi } else { self.rlo }, x_up)
    }
}

/// Construct a pivot for chain length `chain_len` (`8` for long, `4` for short) at index `depth`,
/// from cosine interval `[c0, c1]` and normalized radius interval `[a0, a1]`.
pub fn make_pivot_a(chain_len: u32, depth: u32, c0: i128, c1: i128, a0: i128, a1: i128) -> Pivot {
    let arc = Arc::new(c0, c1);
    let (g0, g1) = match depth {
        2 => (
            div_floor_i128(S + c0, 2).max(0),
            div_ceil_i128(S + c1, 2).min(S),
        ),
        3 => g3_enc(c0),
        4 => g4_enc(c0),
        5 | 6 => crate::gm::g_enc_exact(depth, c0),
        _ => panic!("unsupported pivot depth {}", depth),
    };
    let g1_hi = match depth {
        2 => g1,
        3 => g3_enc(c1).1,
        4 => g4_enc(c1).1,
        5 | 6 => crate::gm::g_enc_exact(depth, c1).1,
        _ => unreachable!(),
    };
    let rlo = muld(a0, g0).max(0);
    let rhi = mulu(a1, g1_hi).min(S);
    Pivot { arc, rlo, rhi, depth, j: chain_len + 1 - depth }
}

/// Construct a pivot from direct radius interval `[r0, r1]` (used for `L_5, L_6` `r`-boxes).
pub fn make_pivot_r(chain_len: u32, depth: u32, c0: i128, c1: i128, r0: i128, r1: i128) -> Pivot {
    Pivot {
        arc: Arc::new(c0, c1),
        rlo: r0.max(0),
        rhi: r1.min(S),
        depth,
        j: chain_len + 1 - depth,
    }
}

// ---------------------------------------------------------------- fan & tilts

#[inline]
pub fn gam_dot_up(g0: i128, g1: i128, py: i128) -> i128 {
    mulu(if py >= 0 { g1 } else { g0 }, py)
}

#[inline]
pub fn early_up(kap: i128, px: i128, e_up: i128) -> i128 {
    mul_div_ceil_i128(kap, px + e_up, 2 * S)
}

pub struct Fan {
    pub rays: Vec<(i128, i128, i128, i128, i128)>, // (px, py, E, X, Y)
    pub dets: Vec<i128>,
}

impl Fan {
    pub fn new(n: i128, ext: i128) -> Self {
        let mut rays = Vec::new();
        let mut u = n;
        while u >= -n - ext {
            let x = n * n - u * u;
            let y = 2 * n * u;
            let e = n * n + u * u;
            rays.push((-x * S, y * S, e * S, x, y));
            u -= 1;
        }
        let mut dets = Vec::with_capacity(rays.len() - 1);
        for w in rays.windows(2) {
            let a = w[0];
            let b = w[1];
            let d = (-a.3) * b.4 - a.4 * (-b.3);
            assert!(d != 0);
            dets.push(d.abs());
        }
        Fan { rays, dets }
    }
}

// ---------------------------------------------------------------- exact cuts (c22low & e25third)

pub fn cut_lower(oth: &Pivot, g1: i128, tn: i128, td: i128) -> i128 {
    if g1 >= 0 {
        return 0;
    }
    let b = muld(muld(oth.rlo, oth.arc.slo), -g1);
    if b <= 0 {
        return 0;
    }
    let c0 = oth.arc.c0;
    let p = muld(if c0 >= 0 { oth.rlo } else { oth.rhi }, c0).min(S);
    let xn = tn * p + td * b;
    let c = xn - tn * S;
    if c <= 0 {
        return 0;
    }
    let cu = U256::from_u128(c as u128);
    let c4 = cu.mul(cu).mul(cu.mul(cu));
    let d1 = U256::from_u128((td * td * tn) as u128);
    let bu = U256::from_u128(b as u128);
    let b3 = bu.mul(bu).mul(bu);
    let xnu = U256::from_u128(xn as u128);
    if c4.bit_len() + S_BITS <= 255 && xnu.bit_len() + b3.bit_len() + d1.bit_len() <= 255 {
        let num = c4.shl(S_BITS);
        let den = d1.mul(xnu).mul(b3);
        return num.div_floor(den).to_u128_checked() as i128;
    }
    let t1 = c4.div_floor(d1).div_floor(xnu);
    let b_s = b3.div_ceil(U256::from_u128(S as u128));
    t1.div_floor(b_s).to_u128_checked() as i128
}

/// Exact `c22low.md` first-pole cut for `depth == 2` pivots.
pub fn c22low_cut_lo(piv: &Pivot, g_lo: i128, g_hi: i128, tn: i128, td: i128, opposite: bool) -> i128 {
    let arc = &piv.arc;
    if piv.depth != 2 || g_lo <= 0 || arc.c0 < 0 || piv.rlo <= arc.c1 || arc.slo <= 0 {
        return 0;
    }
    let u_lo = arc.c0;
    let u_hi = arc.c1;
    let w_lo = arc.slo;
    let w_hi = arc.shi;
    let r_lo = piv.rlo;
    let r_hi = piv.rhi;

    let t_lo = (2 * r_lo - u_hi).max(0);
    if t_lo > S {
        return 0;
    }
    let delta_hi = squ((S - muld(t_lo, t_lo)).max(0));
    let gw_lo = muld(g_lo, w_lo);
    let gw_hi = mulu(g_hi, w_hi).max(1);
    let den_y = gw_lo - delta_hi;
    if den_y <= 0 {
        return 0;
    }
    let y_hi = divu(2 * (r_hi - u_lo), den_y);
    let h2_lo = divd(divd(S, r_hi) - u_hi, gw_hi);
    if y_hi >= h2_lo {
        return 0;
    }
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
        let y_x0 = divd((divd(S, r_hi) - mulu(u_hi, x0_hi)).max(0), w_hi);
        (
            x0_hi + mul_div_floor_i128(tn, y_x0, td),
            S + mul_div_floor_i128(tn, h2_lo, td),
            S + mul_div_floor_i128(tn, y_hi, td),
        )
    } else {
        let h2_x0_hi = divu((divu(S, r_lo) - muld(u_lo, x0_hi)).max(0), gw_lo);
        let h2_hi = divu((divu(S, r_lo) - u_lo).max(0), gw_lo);
        (
            x0_hi - mul_div_ceil_i128(tn, h2_x0_hi, td),
            S - mul_div_ceil_i128(tn, h2_hi, td),
            S - mul_div_ceil_i128(tn, y_hi, td),
        )
    };
    if a < 0 || b < 0 || c < 0 {
        return 0;
    }
    let sum_sq = muld(a, a) + muld(b, b) + muld(c, c) + muld(a, b) + muld(b, c) + muld(c, a);
    muld(muld(S - x0_hi, h2_lo - y_hi), sum_sq)
}

/// Exact `e25third` predecessor cut (`m41.py:second_gain`) for `depth >= 3` pivots.
/// `bc` is the sound lower bound of `cot(arccos(d_prev))`:
///   - `d_prev = 2/3`: `bc = rat_lo(8944, 10000)` (`sqrt(5)/2`? no, `2/sqrt(5) = 0.894427...`)
///   - `d_prev = 0.8`: `bc = rat_lo(1333, 1000)` (`4/3 = 1.333333...`)
pub fn e25third_cut_lo(
    piv: &Pivot,
    bc: i128,
    g_lo: i128,
    g_hi: i128,
    tn: i128,
    td: i128,
    opposite: bool,
) -> i128 {
    let arc = &piv.arc;
    if piv.depth < 3 || bc <= 0 || g_lo <= 0 || piv.rlo <= arc.c1 || arc.slo <= 0 {
        return 0;
    }
    let c0 = arc.c0;
    let c1 = arc.c1;
    let w_lo = arc.slo;
    let w_hi = arc.shi;
    let r_lo = piv.rlo;
    let r_hi = piv.rhi;

    let bottom = muld(w_lo, g_lo);
    let top = mulu(w_hi, g_hi).max(1);
    if bottom <= 0 {
        return 0;
    }
    let l = divu(c1, bottom).max(0);
    if l >= bc {
        return 0;
    }
    let h_perp = if g_lo >= S {
        0
    } else {
        mulu(w_hi, squ((S - muld(g_lo, g_lo)).max(0)))
    };
    let j_exact = {
        let b2 = muld(bc, bc);
        let l2 = mulu(l, l);
        if b2 <= l2 { 0 } else { sqd(b2 - l2) }
    };
    if j_exact <= 0 || muld(r_lo - c1, j_exact) <= h_perp {
        return 0;
    }
    let mut x = divu(c1 + divu(h_perp, j_exact), r_lo).max(0);
    let p = muld(bc, r_lo - c1);
    if p <= h_perp {
        return 0;
    }
    let p2_minus_h2 = muld(p, p) - mulu(h_perp, h_perp);
    if p2_minus_h2 <= 0 {
        return 0;
    }
    let tot = divu(top - sqd(p2_minus_h2), r_lo);
    if tot <= 0 {
        return 0;
    }
    let lo = divd(divd(S, r_hi) - c1, top);
    let hi = divu(divu(S, r_lo) - c0, bottom);
    if tot >= lo || hi > 15 * S {
        return 0;
    }
    if opposite {
        let den = bottom * td + tn * c0;
        if den <= 0 {
            return 0;
        }
        let den_x = muld(r_lo, den);
        if den_x <= 0 {
            return 0;
        }
        let x_opp = mul_div_ceil_i128(tn, S2, den_x);
        if x_opp > x {
            x = x_opp;
        }
    }
    if x >= S {
        return 0;
    }
    let (a_t, b_t, c_t) = if !opposite {
        let height = divd((divd(S, r_hi) - mulu(c1, x)).max(0), top);
        (
            (x + mul_div_floor_i128(tn, height, td)).max(0),
            S + mul_div_floor_i128(tn, lo, td),
            S + mul_div_floor_i128(tn, tot, td),
        )
    } else {
        let height = divu((divu(S, r_lo) - muld(c0, x)).max(0), bottom);
        (
            (x - mul_div_ceil_i128(tn, height, td)).max(0),
            S - mul_div_ceil_i128(tn, hi, td),
            S - mul_div_ceil_i128(tn, tot, td),
        )
    };
    if b_t <= 0 || c_t <= 0 {
        return 0;
    }
    let sum_sq = muld(a_t, a_t)
        + muld(b_t, b_t)
        + muld(c_t, c_t)
        + muld(a_t, b_t)
        + muld(b_t, c_t)
        + muld(c_t, a_t);
    muld(muld(S - x, lo - tot), sum_sq)
}

// ---------------------------------------------------------------- plane & volume tests

#[allow(clippy::too_many_arguments)]
pub fn plane_test_s48(
    own: &Pivot,
    oth: &Pivot,
    g0: i128,
    g1: i128,
    kap: i128,
    bc_own: i128,
    bc_oth: i128,
    fan: &Fan,
    tilts: &[(i128, i128)],
    lam_cap: i128,
    enable_cuts: bool,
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
        let t_num = U256::from_u128(tn as u128).shl(3 * S_BITS);
        let t_den = U256::mul_u128_u128(own.rlo as u128, den as u128);
        let big_t = t_num.div_ceil(t_den).to_u128_checked() as i128;
        let one_th = S + mul_div_ceil_i128(tn, h, td);
        let h_t = h + div_ceil_i128(td * S, tn);
        let mut big_m = mulu(mulu(S + big_t, h_t), mulu(one_th, one_th));
        if enable_cuts {
            big_m -= cut_lower(oth, g1, tn, td);
            if own.depth == 2 {
                big_m -= c22low_cut_lo(own, S, S, tn, td, false);
            } else if bc_own > 0 {
                big_m -= e25third_cut_lo(own, bc_own, S, S, tn, td, false);
            }
            if g1 < 0 {
                if oth.depth == 2 {
                    big_m -= c22low_cut_lo(oth, -g1, -g0, tn, td, true);
                } else if bc_oth > 0 {
                    big_m -= e25third_cut_lo(oth, bc_oth, -g1, -g0, tn, td, true);
                }
            }
        }
        if big_m < 0 {
            big_m = 0;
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
        // Decision 6: STRICT inequality `N_lo > 8 * M_hi`.
        if big_n > 8 * big_m {
            return Some(big_n - 8 * big_m);
        }
    }
    None
}

/// 3D volume moment test on any `Mesh` (Cube(3) with `|det|=3` or Octahedron(5) with `|det|=5`).
/// Strict Decision 6 check: `total * dl > 81 * S^2` (returns `Some(margin)` if strictly excluded).
pub fn volume_test_mesh(
    a: &Pivot,
    b: &Pivot,
    g0: i128,
    g1: i128,
    kap: i128,
    mesh: &Mesh,
    lam_cap: i128,
    strict_gt: bool,
) -> Option<i128> {
    let garc = Arc::new(g0, g1);
    let dl = muld(muld(muld(a.rlo, b.rlo), muld(a.arc.slo, b.arc.slo)), garc.slo);
    if dl <= 0 {
        return None;
    }
    let cap_lam = lam_cap * S;
    let npts = mesh.pts.len();
    let mut lam = vec![0i128; npts];
    let mut mm = vec![0i128; npts];
    for (i, &(vx, vy, vz)) in mesh.pts.iter().enumerate() {
        let px = vx * S;
        let py = vy * S;
        let pz = vz * S;
        let ehi = mesh.norms_hi[i];
        let ua = a.arc.up(px, py);
        let ub = b.arc.up(px, garc.up(py, pz));
        let h = early_up(kap, px, ehi)
            .max(a.sup(ua, ehi))
            .max(b.sup(ub, ehi))
            .max(1);
        let l = (S2 / h).min(cap_lam);
        let tup = px + a.dot_up(ua) + b.dot_up(ub);
        lam[i] = l;
        mm[i] = mul_div_floor_i128(l, -tup, S);
    }
    let mut total: i128 = 0;
    let s3_u = U256::from_u128(S2 as u128).mul(U256::from_u128(S as u128));
    for (&(i, j, k), &d) in mesh.tris.iter().zip(mesh.dets.iter()) {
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
    let pass = if strict_gt { lhs.gt(rhs) } else { lhs.ge(rhs) };
    if pass {
        let margin_u = lhs.sub(rhs).div_floor(U256::from_u128(S as u128));
        Some(margin_u.to_u128_checked() as i128)
    } else {
        None
    }
}

/// Predecessor cosine-loss clip check:
/// Returns `true` if the closed box is provably EMPTY under `q_prev . q >= |q|^2`
/// when `e . n_prev >= d_prev` (`d_prev_hi = c_prev_hi, s_prev_hi = sqrt(1 - c_prev_lo^2)`).
#[inline]
pub fn pred_clip_empty(piv: &Pivot, d_prev_lo: i128, d_prev_hi: i128, s_prev_hi: i128) -> bool {
    if piv.arc.c1 < d_prev_lo {
        let d_ref = if piv.arc.c1 >= 0 { d_prev_hi } else { d_prev_lo };
        let bound = mulu(piv.arc.c1, d_ref) + mulu(piv.arc.shi, s_prev_hi);
        if piv.rlo > bound {
            return true;
        }
    }
    false
}

/// Exact `1/3` support feasibility check: returns `true` if box is EMPTY because
/// the entire pivot chain cannot achieve `e . q_n <= -1/3`.
#[inline]
pub fn support_neg_third_empty(piv: &Pivot) -> bool {
    let g_max = c_up(piv.j, -piv.arc.c0);
    // 3 * r_hi * g_max < S  ==>  r_hi * g_max < 1/3
    U256::mul_u128_u128(3 * (piv.rhi.max(0) as u128), g_max as u128)
        .lt(U256::from_u128(S2 as u128))
}

// ---------------------------------------------------------------- box cover driver

pub type Box5 = [(i128, i128); 5];

#[derive(Clone, Debug, Default)]
pub struct CoverStats {
    pub ok: bool,
    pub nodes: u64,
    pub leaves_infeas: u64,
    pub leaves_sec: u64,
    pub leaves_vol: u64,
    pub min_gap: Option<i128>,
    pub unresolved: Option<Box5>,
}

impl CoverStats {
    #[inline]
    pub fn total_leaves(&self) -> u64 {
        self.leaves_infeas + self.leaves_sec + self.leaves_vol
    }

    #[inline]
    pub fn assert_tree_invariant(&self) {
        if self.ok {
            assert_eq!(
                self.nodes + 1,
                2 * self.total_leaves(),
                "tree invariant violated: nodes={} leaves={}",
                self.nodes,
                self.total_leaves()
            );
        }
    }
}

pub fn cover_box5<F>(
    root: Box5,
    weights: [i128; 5],
    max_nodes: u64,
    min_width: i128,
    test: F,
) -> CoverStats
where
    F: FnMut(&Box5) -> Option<(u8, Option<i128>)>, // 0=infeas, 1=sec, 2=vol
{
    let width0 = [
        root[0].1 - root[0].0,
        root[1].1 - root[1].0,
        root[2].1 - root[2].0,
        root[3].1 - root[3].0,
        root[4].1 - root[4].0,
    ];
    cover_box5_with_w0(root, width0, weights, max_nodes, min_width, test)
}

pub fn cover_box5_with_w0<F>(
    root: Box5,
    width0: [i128; 5],
    weights: [i128; 5],
    max_nodes: u64,
    min_width: i128,
    mut test: F,
) -> CoverStats
where
    F: FnMut(&Box5) -> Option<(u8, Option<i128>)>, // 0=infeas, 1=sec, 2=vol
{
    let mut stack = Vec::with_capacity(64);
    stack.push(root);
    let mut st = CoverStats { ok: true, ..Default::default() };
    while let Some(b) = stack.pop() {
        st.nodes += 1;
        if st.nodes > max_nodes {
            st.ok = false;
            st.unresolved = Some(b);
            return st;
        }
        if let Some((kind, gap)) = test(&b) {
            match kind {
                0 => st.leaves_infeas += 1,
                1 => st.leaves_sec += 1,
                _ => st.leaves_vol += 1,
            }
            if let Some(g) = gap {
                st.min_gap = Some(match st.min_gap {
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
            if w0 == 0 || w <= min_width {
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
            st.ok = false;
            st.unresolved = Some(b);
            return st;
        };
        let (l, h) = b[k];
        let m = l + (h - l) / 2;
        let mut c1 = b;
        c1[k] = (l, m);
        let mut c2 = b;
        c2[k] = (m, h);
        stack.push(c2);
        stack.push(c1);
    }
    st.assert_tree_invariant();
    st
}
