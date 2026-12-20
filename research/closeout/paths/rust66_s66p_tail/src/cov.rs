//! Exact ports of `lf66d/{cov2,cov3,cov4,cov4b,cov5}.py` exclusion predicates.
//! Zero floating point is used anywhere in this module.

use crate::tpk::{
    b_hi, b_lo, box_rat_hi, box_rat_lo, incl_test, make_fp, make_pivot, make_pivot_actual, muld,
    mulu, plane_test, rad_bound_up, rat_hi, rat_lo, second_b, sqd, squ, Arc, Box5, CorrStat, Cube,
    Fan, FpKind, Pivot, PredData, PD, S,
};
use crate::tpk5::{incl_test5, Fifth};
use crate::u256::{div_ceil_i128, mul_div_ceil_i128, mul_div_floor_i128, BSCALE};

pub const DEFAULT_TILTS: &[(i128, i128)] = &[
    (18, 100),
    (24, 100),
    (12, 100),
    (32, 100),
    (7, 100),
    (42, 100),
    (55, 100),
];
pub const DEFAULT_ALPHAS: &[(i128, i128)] = &[(28, 100), (42, 100)];
pub const COV4B_ALPHAS: &[(i128, i128)] = &[
    (0, 100),
    (5, 100),
    (10, 100),
    (15, 100),
    (20, 100),
    (28, 100),
    (35, 100),
    (42, 100),
    (55, 100),
];
/// Same 9 alphas as `COV4B_ALPHAS`, ordered to test the most effective slopes first.
pub const COV4B_ALPHAS_FAST: &[(i128, i128)] = &[
    (28, 100),
    (42, 100),
    (20, 100),
    (35, 100),
    (15, 100),
    (10, 100),
    (5, 100),
    (0, 100),
    (55, 100),
];
pub const ROTS: &[(i128, i128)] = &[(95, 100), (85, 100)];
pub const WEIGHTS: [i128; 5] = [3, 4, 3, 4, 1];

// ---------------------------------------------------------------- cov4 / cov4b (c26up / c27up)

pub struct Cov4Ctx {
    pub second: bool,
    pub corr: bool,
    pub tri2: bool,
    pub wn: i128,
    pub wd: i128,
    pub kap: i128,
    pub bp: (i128, i128),
    pub cpred: PredData,
    pub fan: Fan,
    pub ifan: Fan,
    pub cube: Cube,
    pub alphas: Vec<(i128, i128)>,
    pub constants: Vec<Vec<(i128, i128)>>,
    pub f5a: Option<Fifth>,
    pub f5b: Option<Fifth>,
}

pub const COV4_LABELS: &[&str] = &[
    "prefix_A", "radius_A", "prefix_B", "radius_B", "axial", "volume", "inclined", "plane_A",
    "plane_B",
];

/// Derived constants matching `cov4.py:29-39` for default or control `--W`.
pub fn cov4_ctx(
    second: bool,
    corr: bool,
    tri2: bool,
    wn: i128,
    wd: i128,
    ma5: usize,
    mb5: usize,
    alphas: Vec<(i128, i128)>,
) -> Cov4Ctx {
    let (kap, bp, aq) = if wn == 7926 && wd == 10000 {
        (rat_hi(1175, 1000), (12998i128, 10000i128), (61i128, 100i128))
    } else {
        // KAPF = ceil((2 + W) * 1000 / (3 * W)) / 1000
        let kap_n = div_ceil_i128((2 * wd + wn) * 1000, 3 * wn);
        // BP: largest k/10000 with k^2 * (wd^2 - wn^2) <= 10000^2 * wn^2
        let w2 = (wn as u128) * (wn as u128);
        let d2 = (wd as u128) * (wd as u128);
        let diff = d2 - w2;
        let rhs = 100_000_000u128 * w2;
        let mut bk = 0i128;
        let mut step = 100_000i128;
        while step > 0 {
            while ((bk + step) as u128) * ((bk + step) as u128) * diff <= rhs {
                bk += step;
            }
            step /= 2;
        }
        // AQ: smallest k/1000 with k^2 * wd^2 >= 1000^2 * (wd^2 - wn^2)
        let aq_rhs = 1_000_000u128 * diff;
        let mut ak = 0i128;
        while (ak as u128) * (ak as u128) * d2 < aq_rhs {
            ak += 1;
        }
        (rat_hi(kap_n, 1000), (bk, 10000), (ak, 1000))
    };
    let f5a = if ma5 > 0 {
        Some(Fifth::new(1, ma5, crate::tpk5::BadFifth::None))
    } else {
        None
    };
    let f5b = if mb5 > 0 {
        Some(Fifth::new(if second { 3 } else { 2 }, mb5, crate::tpk5::BadFifth::None))
    } else {
        None
    };
    let ifan = Fan::new(24, 0);
    Cov4Ctx {
        constants: crate::tpk5::ray_constants(kap, &alphas, &ifan),
        second,
        corr,
        tri2,
        wn,
        wd,
        kap,
        bp,
        cpred: (bp.0, bp.1, aq.0, aq.1),
        fan: Fan::new(24, 40),
        ifan,
        cube: Cube::new(3),
        alphas,
        f5a,
        f5b,
    }
}

pub fn cov4_root(second: bool, wn: i128, wd: i128, g_lo: (i128, i128), g_hi: (i128, i128)) -> Box5 {
    let g0 = box_rat_lo(g_lo.0, g_lo.1);
    let g1 = box_rat_hi(g_hi.0, g_hi.1);
    if !second {
        [
            (-BSCALE, BSCALE),
            (0, BSCALE),
            (-BSCALE, BSCALE),
            (0, BSCALE),
            (g0, g1),
        ]
    } else {
        let v_hi = box_rat_hi(wn, wd).max(box_rat_hi(10, 100));
        [
            (-BSCALE, BSCALE),
            (0, BSCALE),
            (box_rat_lo(10, 100), v_hi),
            (box_rat_lo(80, 100), BSCALE),
            (g0, g1),
        ]
    }
}

pub fn cov4_test(ctx: &Cov4Ctx, b: &Box5, stat: &mut CorrStat) -> Option<(usize, Option<i128>)> {
    let (u0, u1) = b[0];
    let (p0, p1) = b[1];
    let (v0, v1) = b[2];
    let (q0, q1) = b[3];
    let (g0, g1) = b[4];
    // Marked arm, fourth pole: 143 * p1 < 50 * (1 + u0)
    if 143 * p1 < 50 * (BSCALE + u0) {
        return Some((0, None));
    }
    let a = make_pivot_actual(b_lo(u0), b_hi(u1), b_lo(p0), b_hi(p1), 4);
    if a.rlo > rad_bound_up(a.arc.c1, a.arc.shi, 2, ctx.wn, ctx.wd, 32) {
        return Some((1, None));
    }
    let (bb, fb, cb, rho_b) = if !ctx.second {
        if 57 * q1 < 20 * (BSCALE + v0) {
            return Some((2, None));
        }
        let piv = make_pivot_actual(b_lo(v0), b_hi(v1), b_lo(q0), b_hi(q1), 3);
        if piv.rlo > rad_bound_up(piv.arc.c1, piv.arc.shi, 1, ctx.wn, ctx.wd, 32) {
            return Some((3, None));
        }
        let f = if ctx.corr {
            Some(FpKind::Pd(PD::new(&piv, ctx.bp.0, ctx.bp.1)))
        } else {
            None
        };
        let c = if ctx.corr { Some(ctx.cpred) } else { None };
        (piv, f, c, None)
    } else {
        let q0s = b_lo(q0);
        let q1s = b_hi(q1).min(S);
        let piv = make_pivot(b_lo(v0), b_hi(v1), q0s, q1s, 2);
        let f = if ctx.corr {
            Some(FpKind::Fp(make_fp(&piv, q0s, q1s)))
        } else {
            None
        };
        let c = if ctx.corr { second_b(&piv, q0s, q1s) } else { None };
        let rb = if ctx.corr && ctx.tri2 { Some(q0s) } else { None };
        (piv, f, c, rb)
    };
    let fa = if ctx.corr {
        Some(FpKind::Pd(PD::new(&a, ctx.bp.0, ctx.bp.1)))
    } else {
        None
    };
    let ca = if ctx.corr { Some(ctx.cpred) } else { None };
    if 3 * a.sup(a.arc.up(-S, 0), S) < S && 3 * bb.sup(bb.arc.up(-S, 0), S) < S {
        return Some((4, None));
    }
    let g0s = b_lo(g0).max(-S);
    let g1s = b_hi(g1).min(S);
    if volume_test_default(&a, &bb, g0s, g1s, ctx.kap, &ctx.cube) {
        return Some((5, None));
    }
    let gap_incl = if ctx.f5a.is_some() || ctx.f5b.is_some() || (ctx.corr && ctx.tri2) {
        incl_test5(
            &a,
            &bb,
            g0s,
            g1s,
            &ctx.constants,
            &ctx.alphas,
            &ctx.ifan,
            ctx.f5a.as_ref(),
            ctx.f5b.as_ref(),
            8,
            ca,
            cb,
            Some(stat),
            rho_b,
            16,
            None,
        )
    } else {
        incl_test(
            &a,
            &bb,
            g0s,
            g1s,
            ctx.kap,
            &ctx.alphas,
            &ctx.ifan,
            8,
            ca,
            cb,
            Some(stat),
        )
    };
    if let Some(gap) = gap_incl {
        return Some((6, Some(gap)));
    }
    if let Some(gap) = plane_test(
        &a,
        &bb,
        g0s,
        g1s,
        ctx.kap,
        &ctx.fan,
        DEFAULT_TILTS,
        8,
        true,
        fa.as_ref(),
        fb.as_ref(),
        None,
        Some(stat),
    ) {
        return Some((7, Some(gap)));
    }
    if let Some(gap) = plane_test(
        &bb,
        &a,
        g0s,
        g1s,
        ctx.kap,
        &ctx.fan,
        DEFAULT_TILTS,
        8,
        true,
        fb.as_ref(),
        fa.as_ref(),
        None,
        Some(stat),
    ) {
        return Some((8, Some(gap)));
    }
    None
}

#[inline]
fn volume_test_default(a: &Pivot, b: &Pivot, g0: i128, g1: i128, kap: i128, cube: &Cube) -> bool {
    crate::tpk::volume_test(a, b, g0, g1, kap, cube, 8)
}

// ---------------------------------------------------------------- cov5 (l22_22 / l22_32 / l22_33)

pub const COV5_LABELS: &[&str] = &[
    "order", "prefix_A", "prefix_B", "azimuth", "axial", "volume", "inclined", "plane_A",
    "plane_B", "rot_A", "rot_B",
];

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Cov5Kind {
    L22_22,
    L22_32,
    L22_33,
}

pub struct Cov5Ctx {
    pub ta: bool,
    pub tb: bool,
    pub corr: bool,
    pub kap: i128,
    pub bs: i128,
    pub bw: i128,
    pub fan: Fan,
    pub ifan: Fan,
    pub cube: Cube,
}

pub fn cov5_ctx(kind: Cov5Kind, corr: bool, b_num: i128, b_den: i128) -> Cov5Ctx {
    let (ta, tb, kap) = match kind {
        Cov5Kind::L22_22 => (false, false, S),
        Cov5Kind::L22_32 => (true, false, rat_hi(19, 18)),
        Cov5Kind::L22_33 => (true, true, rat_hi(19, 18)),
    };
    assert!(b_num <= 0 && -b_den < b_num && b_den > 0);
    let bs = rat_lo(b_num, b_den);
    let bw = squ(rat_hi(b_den * b_den - b_num * b_num, b_den * b_den));
    Cov5Ctx {
        ta,
        tb,
        corr,
        kap,
        bs,
        bw,
        fan: Fan::new(24, 40),
        ifan: Fan::new(24, 0),
        cube: Cube::new(3),
    }
}

pub fn cov5_root(kind: Cov5Kind, b_num: i128, b_den: i128) -> Box5 {
    let wf = box_rat_hi(9, 10);
    let rmin = box_rat_lo(701754, 1_000_000);
    match kind {
        Cov5Kind::L22_22 => [
            (0, wf),
            (rmin, BSCALE),
            (0, wf),
            (rmin, BSCALE),
            (box_rat_lo(b_num, b_den), BSCALE),
        ],
        Cov5Kind::L22_32 => [
            (-BSCALE, BSCALE),
            (0, BSCALE),
            (0, wf),
            (rmin, BSCALE),
            (-BSCALE, BSCALE),
        ],
        Cov5Kind::L22_33 => [
            (-BSCALE, BSCALE),
            (0, BSCALE),
            (-BSCALE, BSCALE),
            (0, BSCALE),
            (-BSCALE, BSCALE),
        ],
    }
}

#[inline]
fn cos_parts(g1: i128, bs: i128, bw: i128) -> (i128, i128, i128, i128) {
    let c1 = (mulu(g1, bs) + mulu(squ((S - muld(g1, g1)).max(0)), bw)).min(S);
    let c2 = squ(div_ceil_i128(S + c1, 2).max(0)).min(S);
    let c4 = squ(div_ceil_i128(S + c2, 2).max(0)).min(S);
    let c34 = (4 * mulu(mulu(c4, c4), c4) - 3 * c4).min(S);
    (c1, c2, c4, c34)
}

#[inline]
fn radok(p: &Pivot, c: i128) -> bool {
    p.rlo > rad_bound_up(p.arc.c1, mulu(p.arc.shi, c), 1, 9, 10, 32)
}

#[inline]
fn kappa_range(g0: i128, g1: i128, cn: i128, cd: i128) -> (i128, i128) {
    let c = mul_div_floor_i128(cn, S, cd);
    let cu = mul_div_ceil_i128(cn, S, cd);
    let sc_lo = sqd((S - mulu(cu, cu)).max(0));
    let sc_hi = squ((S - muld(c, c)).max(0));
    let ga = Arc::new(g0, g1);
    let lo = muld(g0, c).min(muld(g0, cu)) + muld(sc_lo, ga.slo);
    let hi = mulu(g1, c).max(mulu(g1, cu)) + mulu(sc_hi, ga.shi);
    (lo.max(-S), hi.min(S))
}

const CP3: PredData = (2, 1, 436, 1000);

pub fn cov5_test(ctx: &Cov5Ctx, b: &Box5, stat: &mut CorrStat) -> Option<(usize, Option<i128>)> {
    let (d0, d1) = b[0];
    let (p0, p1) = b[1];
    let (f0, f1) = b[2];
    let (q0, q1) = b[3];
    let (g0, g1) = b[4];
    if ctx.ta && ctx.tb && d0 > f1 {
        return Some((0, None));
    }
    if ctx.ta && 57 * p1 < 20 * (BSCALE + d0) {
        return Some((1, None));
    }
    if ctx.tb && 57 * q1 < 20 * (BSCALE + f0) {
        return Some((2, None));
    }
    let mk = |third: bool, c0: i128, c1: i128, l0: i128, l1: i128| {
        if third {
            let p = make_pivot_actual(b_lo(c0), b_hi(c1), b_lo(l0), b_hi(l1), 3);
            let f = if ctx.corr { Some(FpKind::Pd(PD::new(&p, 2, 1))) } else { None };
            let c = if ctx.corr { Some(CP3) } else { None };
            (p, f, c)
        } else {
            let l0s = b_lo(l0);
            let l1s = b_hi(l1).min(S);
            let p = make_pivot(b_lo(c0), b_hi(c1), l0s, l1s, 2);
            let f = if ctx.corr { Some(FpKind::Fp(make_fp(&p, l0s, l1s))) } else { None };
            let c = if ctx.corr { second_b(&p, l0s, l1s) } else { None };
            (p, f, c)
        }
    };
    let (a, fa, ca) = mk(ctx.ta, d0, d1, p0, p1);
    let (bb, fb, cb) = mk(ctx.tb, f0, f1, q0, q1);
    let g0s = b_lo(g0).max(-S);
    let g1s = b_hi(g1).min(S);
    if ctx.ta || ctx.tb {
        let (c1, c2, c4, c34) = if g1s < ctx.bs {
            cos_parts(g1s, ctx.bs, ctx.bw)
        } else {
            (S, S, S, S)
        };
        if ctx.ta && ctx.tb {
            if radok(&a, S) || radok(&bb, S) {
                return Some((3, None));
            }
            if g1s < ctx.bs {
                for &(ca_c, cb_c) in &[(c2, c2), (c4, c34), (c34, c4)] {
                    if radok(&a, ca_c) && radok(&bb, cb_c) {
                        return Some((3, None));
                    }
                }
            }
        } else if ctx.ta && radok(&a, c1) {
            return Some((3, None));
        }
    }
    if 3 * a.sup(a.arc.up(-S, 0), S) < S && 3 * bb.sup(bb.arc.up(-S, 0), S) < S {
        return Some((4, None));
    }
    if volume_test_default(&a, &bb, g0s, g1s, ctx.kap, &ctx.cube) {
        return Some((5, None));
    }
    if let Some(gap) = incl_test(
        &a,
        &bb,
        g0s,
        g1s,
        ctx.kap,
        DEFAULT_ALPHAS,
        &ctx.ifan,
        8,
        ca,
        cb,
        Some(stat),
    ) {
        return Some((6, Some(gap)));
    }
    if let Some(gap) = plane_test(
        &a,
        &bb,
        g0s,
        g1s,
        ctx.kap,
        &ctx.fan,
        DEFAULT_TILTS,
        8,
        true,
        fa.as_ref(),
        fb.as_ref(),
        None,
        Some(stat),
    ) {
        return Some((7, Some(gap)));
    }
    if let Some(gap) = plane_test(
        &bb,
        &a,
        g0s,
        g1s,
        ctx.kap,
        &ctx.fan,
        DEFAULT_TILTS,
        8,
        true,
        fb.as_ref(),
        fa.as_ref(),
        None,
        Some(stat),
    ) {
        return Some((8, Some(gap)));
    }
    for &(cn, cd) in ROTS {
        let (k0, k1) = kappa_range(g0s, g1s, cn, cd);
        if let Some(gap) = plane_test(
            &a,
            &bb,
            k0,
            k1,
            ctx.kap,
            &ctx.fan,
            DEFAULT_TILTS,
            8,
            true,
            None,
            None,
            Some((cn, cd)),
            None,
        ) {
            return Some((9, Some(gap)));
        }
        if let Some(gap) = plane_test(
            &bb,
            &a,
            k0,
            k1,
            ctx.kap,
            &ctx.fan,
            DEFAULT_TILTS,
            8,
            true,
            None,
            None,
            Some((cn, cd)),
            None,
        ) {
            return Some((10, Some(gap)));
        }
    }
    None
}

// ---------------------------------------------------------------- cov2 (e23m2 / c22m0 / c22m3)

pub const COV2_LABELS: &[&str] = &["prefix", "turn", "axial", "plane_marked", "plane_other"];

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Cov2Kind {
    E23m2,
    C22m0,
    C22m3,
}

pub struct Cov2Ctx {
    pub third: bool,
    pub corr: bool,
    pub kap: i128,
    pub fan: Fan,
}

pub fn cov2_ctx(kind: Cov2Kind, corr: bool) -> Cov2Ctx {
    let (third, kap) = match kind {
        Cov2Kind::E23m2 => (false, S),
        Cov2Kind::C22m0 => (false, S),
        Cov2Kind::C22m3 => (true, rat_hi(193, 186)),
    };
    Cov2Ctx { third, corr, kap, fan: Fan::new(24, 40) }
}

pub fn cov2_root(kind: Cov2Kind) -> Box5 {
    match kind {
        Cov2Kind::E23m2 => [
            (box_rat_lo(10, 100), box_rat_hi(999, 1000)),
            (box_rat_lo(701754, 1_000_000), box_rat_hi(80, 100)),
            (box_rat_lo(10, 100), box_rat_hi(93, 100)),
            (box_rat_lo(833333, 1_000_000), BSCALE),
            (-BSCALE, 0),
        ],
        Cov2Kind::C22m0 => [
            (0, box_rat_hi(10, 100)),
            (box_rat_lo(701754, 1_000_000), BSCALE),
            (box_rat_lo(10, 100), box_rat_hi(93, 100)),
            (box_rat_lo(701754, 1_000_000), BSCALE),
            (-BSCALE, box_rat_hi(7, 10)),
        ],
        Cov2Kind::C22m3 => [
            (0, box_rat_hi(10, 100)),
            (box_rat_lo(701754, 1_000_000), BSCALE),
            (-BSCALE, BSCALE),
            (0, BSCALE),
            (-BSCALE, BSCALE),
        ],
    }
}

pub fn cov2_test(ctx: &Cov2Ctx, b: &Box5, stat: &mut CorrStat) -> Option<(usize, Option<i128>)> {
    let (u0, u1) = b[0];
    let (p0, p1) = b[1];
    let (v0, v1) = b[2];
    let (q0, q1) = b[3];
    let (g0, g1) = b[4];
    let p0s = b_lo(p0);
    let p1s = b_hi(p1).min(S);
    let a = make_pivot(b_lo(u0), b_hi(u1), p0s, p1s, 2);
    let fa = if ctx.corr { Some(FpKind::Fp(make_fp(&a, p0s, p1s))) } else { None };
    let (bb, fb) = if !ctx.third {
        let q0s = b_lo(q0);
        let q1s = b_hi(q1).min(S);
        let piv = make_pivot(b_lo(v0), b_hi(v1), q0s, q1s, 2);
        let f = if ctx.corr { Some(FpKind::Fp(make_fp(&piv, q0s, q1s))) } else { None };
        (piv, f)
    } else {
        if 57 * q1 < 20 * (BSCALE + v0) {
            return Some((0, None));
        }
        let piv = make_pivot_actual(b_lo(v0), b_hi(v1), b_lo(q0), b_hi(q1), 3);
        let c93 = box_rat_lo(93, 100);
        if v1 < c93 && 10000 * q0 > 9300 * v1 + 3676 * 256 * piv.arc.shi {
            return Some((1, None));
        }
        (piv, None)
    };
    if 3 * a.sup(a.arc.up(-S, 0), S) < S && 3 * bb.sup(bb.arc.up(-S, 0), S) < S {
        return Some((2, None));
    }
    let g0s = b_lo(g0).max(-S);
    let g1s = b_hi(g1).min(S);
    if let Some(gap) = plane_test(
        &a,
        &bb,
        g0s,
        g1s,
        ctx.kap,
        &ctx.fan,
        DEFAULT_TILTS,
        8,
        true,
        fa.as_ref(),
        fb.as_ref(),
        None,
        Some(stat),
    ) {
        return Some((3, Some(gap)));
    }
    if let Some(gap) = plane_test(
        &bb,
        &a,
        g0s,
        g1s,
        ctx.kap,
        &ctx.fan,
        DEFAULT_TILTS,
        8,
        true,
        fb.as_ref(),
        fa.as_ref(),
        None,
        Some(stat),
    ) {
        return Some((4, Some(gap)));
    }
    None
}

// ---------------------------------------------------------------- cov3 (e25m2 / e25m3)

pub const COV3_LABELS: &[&str] = &["turn_marked", "turn_other", "axial", "plane_marked", "plane_other"];

pub struct Cov3Ctx {
    pub third: bool,
    pub corr: bool,
    pub kap: i128,
    pub fan: Fan,
}

pub fn cov3_ctx(third: bool, corr: bool) -> Cov3Ctx {
    Cov3Ctx { third, corr, kap: rat_hi(1151, 1000), fan: Fan::new(24, 40) }
}

pub fn cov3_root(third: bool) -> Box5 {
    let rmin = box_rat_lo(701754, 1_000_000);
    if !third {
        [
            (-BSCALE, BSCALE),
            (rmin, box_rat_hi(80, 100)),
            (box_rat_lo(10, 100), box_rat_hi(93, 100)),
            (box_rat_lo(80, 100), BSCALE),
            (-BSCALE, BSCALE),
        ]
    } else {
        [
            (-BSCALE, BSCALE),
            (rmin, box_rat_hi(80, 100)),
            (-BSCALE, BSCALE),
            (rmin, BSCALE),
            (-BSCALE, BSCALE),
        ]
    }
}

pub fn cov3_test(ctx: &Cov3Ctx, b: &Box5, stat: &mut CorrStat) -> Option<(usize, Option<i128>)> {
    let (u0, u1) = b[0];
    let (p0, p1) = b[1];
    let (v0, v1) = b[2];
    let (q0, q1) = b[3];
    let (g0, g1) = b[4];
    let a = make_pivot(b_lo(u0), b_hi(u1), b_lo(p0), b_hi(p1), 3);
    let pm = box_rat_lo(7682, 10000);
    if u1 < pm && 100_000 * 256 * a.rlo > 76820 * u1 + 64025 * 256 * a.arc.shi {
        return Some((0, None));
    }
    let fa = if ctx.corr { Some(FpKind::Pd(PD::new(&a, 6, 5))) } else { None };
    let q0s = b_lo(q0);
    let q1s = b_hi(q1).min(S);
    let (bb, fb) = if !ctx.third {
        let piv = make_pivot(b_lo(v0), b_hi(v1), q0s, q1s, 2);
        let f = if ctx.corr { Some(FpKind::Fp(make_fp(&piv, q0s, q1s))) } else { None };
        (piv, f)
    } else {
        let piv = make_pivot(b_lo(v0), b_hi(v1), q0s, b_hi(q1), 3);
        let p93 = box_rat_lo(93, 100);
        if v1 < p93 && 10_000 * 256 * piv.rlo > 9300 * v1 + 3676 * 256 * piv.arc.shi {
            return Some((1, None));
        }
        let f = if ctx.corr { Some(FpKind::Pd(PD::new(&piv, 5, 2))) } else { None };
        (piv, f)
    };
    if 3 * a.sup(a.arc.up(-S, 0), S) < S && 3 * bb.sup(bb.arc.up(-S, 0), S) < S {
        return Some((2, None));
    }
    let g0s = b_lo(g0).max(-S);
    let g1s = b_hi(g1).min(S);
    if let Some(gap) = plane_test(
        &a,
        &bb,
        g0s,
        g1s,
        ctx.kap,
        &ctx.fan,
        DEFAULT_TILTS,
        8,
        true,
        fa.as_ref(),
        fb.as_ref(),
        None,
        Some(stat),
    ) {
        return Some((3, Some(gap)));
    }
    if let Some(gap) = plane_test(
        &bb,
        &a,
        g0s,
        g1s,
        ctx.kap,
        &ctx.fan,
        DEFAULT_TILTS,
        8,
        true,
        fb.as_ref(),
        fa.as_ref(),
        None,
        Some(stat),
    ) {
        return Some((4, Some(gap)));
    }
    None
}
