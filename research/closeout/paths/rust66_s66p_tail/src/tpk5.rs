//! Clean-room exact i128 fifth-direction support bound (`c27four.md:105-178`),
//! ported from `research/closeout/paths/lf66d/tpk5.py`.
//!
//! Arithmetic: exact integer scale `S = 2^40`, strict outward rounding, zero floats in any
//! deciding comparison (floats appear solely inside the `fifthcheck` diagnostic sampler).

use crate::tpk::{
    divd, divu, early_up, g_up, incl_gain, kterm, line1_lo, mul_shr120_floor_i128, muld, mulu, sc,
    sq_isqrt_ceil_u128, sqd, squ_wide, CorrStat, Fan, Pivot, PredData, S, S2,
};
use crate::u256::{div_ceil_i128, mul_div_ceil_i128, mul_div_floor_i128, U256};

/// `(lo_num, lo_den, hi_num, hi_den)` range for `a = cos(delta_5 / k)`.
pub fn a_range(k: u32) -> (i128, i128, i128, i128) {
    match k {
        1 => (0, 1, 1, 1),
        2 => (0, 1, 1, 1),
        3 => (1, 2, 1, 1),
        _ => panic!("unsupported k={}", k),
    }
}

fn cheb_rat(k: u32, num: i128, den: i128) -> (i128, i128) {
    match k {
        1 => (num, den),
        2 => (2 * num * num - den * den, den * den),
        3 => (4 * num * num * num - 3 * num * den * den, den * den * den),
        _ => panic!("unsupported k={}", k),
    }
}

fn pow_rat(num: i128, den: i128, k: u32) -> (i128, i128) {
    let mut n = 1i128;
    let mut d = 1i128;
    for _ in 0..k {
        n *= num;
        d *= den;
    }
    (n, d)
}

#[inline]
pub fn ceil_s(num: i128, den: i128) -> i128 {
    assert!(den > 0);
    mul_div_ceil_i128(num, S, den)
}

#[inline]
pub fn floor_s(num: i128, den: i128) -> i128 {
    assert!(den > 0);
    mul_div_floor_i128(num, S, den)
}

#[inline]
pub fn sqrt_up(x: i128) -> i128 {
    if x <= 0 {
        0
    } else {
        squ_wide(x)
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum BadFifth {
    None,
    A0,
    NoG,
}

#[derive(Clone, Debug)]
pub struct Fifth {
    pub k: u32,
    pub m: usize,
    pub bad: BadFifth,
    /// `(c0_lo, s0_up, c1_hi, a_hi^k_up)`
    pub iv: Vec<(i128, i128, i128, i128)>,
}

impl Fifth {
    pub fn new(k: u32, m: usize, bad: BadFifth) -> Self {
        let (alo_n, alo_d, ahi_n, ahi_d) = a_range(k);
        // Common denominator for range endpoints.
        assert!(alo_d == 1 || alo_d == 2);
        assert!(ahi_d == 1);
        let base_den = alo_d * (m as i128);
        let a_start = alo_n;
        let a_span = ahi_n * alo_d - alo_n;
        let mut iv = Vec::with_capacity(m);
        for i in 0..m {
            let i_i = i as i128;
            let a0n = a_start * (m as i128) + a_span * i_i;
            let a1n = a_start * (m as i128) + a_span * (i_i + 1);
            let (c0n, c0d) = cheb_rat(k, a0n, base_den);
            let (c1n, c1d) = cheb_rat(k, a1n, base_den);
            let c0lo = floor_s(c0n, c0d).max(-S);
            let s0up = if c0lo.abs() < S {
                sqrt_up(S - muld(c0lo, c0lo) + 1).min(S)
            } else {
                0
            };
            let (an_use, ad_use) = if bad == BadFifth::A0 {
                (a0n, base_den)
            } else {
                (a1n, base_den)
            };
            let (pn, pd) = pow_rat(an_use, ad_use, k);
            let amul = ceil_s(pn, pd);
            let c1hi = ceil_s(c1n, c1d).min(S);
            iv.push((c0lo, s0up, c1hi, amul));
        }
        Fifth { k, m, bad, iv }
    }

    #[inline]
    pub fn gk_up(&self, z: i128) -> i128 {
        match self.k {
            1 => z,
            2 => div_ceil_i128(S + z, 2),
            3 => g_up(3, z),
            _ => panic!("unsupported k={}", self.k),
        }
    }

    #[inline]
    pub fn unit_bound(&self, z: i128, idx: usize) -> i128 {
        let (c0lo, s0up, c1hi, amul) = self.iv[idx];
        let t1 = if self.bad == BadFifth::NoG {
            -S
        } else {
            self.gk_up(z)
        };
        if z > c1hi && self.bad != BadFifth::NoG {
            return t1;
        }
        let mm = if z < c0lo {
            let sz = sqrt_up(S - muld(z, z) + 1).min(S);
            (mulu(c0lo, z) + mulu(s0up, sz)).min(S)
        } else {
            S
        };
        let t2 = mul_div_ceil_i128(amul, S + mm, 2 * S);
        t1.max(t2)
    }
}

#[inline]
pub fn ref_sup(p: &Pivot, fifth: &Fifth, mut x_up: i128, e_up: i128, idx: usize) -> i128 {
    if x_up > e_up {
        x_up = e_up;
    }
    if x_up < -e_up {
        x_up = -e_up;
    }
    let z = divu(x_up, e_up).clamp(-S, S);
    let g = fifth.unit_bound(z, idx);
    if g <= 0 {
        return 0;
    }
    mulu(mulu(p.rhi, e_up), g)
}

// ---------------------------------------------------------------- c27four.md:61-103 (C7)

pub fn incl_prep2(
    p: &Pivot,
    rho0: i128,
    slo: i128,
    shi: i128,
    clo: i128,
    chi: i128,
    an: i128,
    ad: i128,
    other1_lo: i128,
) -> Option<(i128, i128, i128)> {
    let c0 = p.arc.c0;
    let c1 = p.arc.c1;
    let wlo = p.arc.slo;
    let whi = p.arc.shi;
    let rlo = p.rlo;
    let rhi = p.rhi;
    if c0 < 0 || wlo <= 0 || clo <= 0 || rlo <= c1 || other1_lo < 0 {
        return None;
    }
    let mut zlo = rho0 - mulu(c1, S - rho0);
    if zlo <= 0 {
        return None;
    }
    zlo = zlo.min(S);
    let dup = sqrt_up((S - muld(zlo, zlo)).max(0));
    let wc = muld(wlo, clo);
    if wc <= dup {
        return None;
    }
    let al_lo = mul_div_floor_i128(an, S, ad);
    let al_hi = mul_div_ceil_i128(an, S, ad);
    let d = (2 * (rhi - c0) - muld(muld(wlo, slo), al_lo)).max(0);
    let den = muld(wc, wc) - mulu(dup, dup);
    if den <= 0 {
        return None;
    }
    let num = mulu(wc, d) + mulu(dup, sqrt_up(mulu(d, d) + mulu(mulu(al_hi, al_hi), den)));
    let mut y = divu(num, den);
    let mut ok_y = false;
    for _ in 0..8 {
        if muld(wc, y) - mulu(dup, sqrt_up(mulu(y, y) + mulu(al_hi, al_hi))) >= d {
            ok_y = true;
            break;
        }
        y += y / 1_000_000_000 + 2;
    }
    if !ok_y || dup == 0 {
        return None;
    }
    let q = muld(wlo, wlo) - mulu(dup, dup);
    if q <= 0 {
        return None;
    }
    let flo = divd(muld(clo, sqd(q)), mulu(whi, dup));
    let uw = divu(c1, wlo);
    let e0_lo = al_lo + muld(slo, divd(c0, whi));
    let e0_hi = al_hi + mulu(shi, uw);
    let d0_lo = muld(slo, wlo) - mulu(al_hi, c1);
    let d0_hi = mulu(shi, whi) - muld(al_lo, c0);
    if flo <= e0_hi {
        return None;
    }
    let mut dl = 0i128;
    if d0_hi > 0 {
        dl = dl.max(divu(d0_hi, flo + e0_lo));
    }
    if d0_lo < 0 {
        dl = dl.max(divu(-d0_lo, flo - e0_hi));
    }
    let x0 = divu(c1 + dl, rlo);
    if x0 >= S {
        return None;
    }
    let h1 = line1_lo(p, clo, chi, shi, an, ad);
    if h1 <= y {
        return None;
    }
    Some((x0, y, h1))
}

#[inline]
pub fn incl_gain2(
    p: &Pivot,
    rho0: i128,
    slo: i128,
    shi: i128,
    clo: i128,
    chi: i128,
    an: i128,
    ad: i128,
    other1_lo: i128,
) -> i128 {
    let Some((x0, y, h1)) = incl_prep2(p, rho0, slo, shi, clo, chi, an, ad, other1_lo) else {
        return 0;
    };
    let s_mx0 = S - x0;
    let dh = h1 - y;
    let quad = U256::from_u128((x0 * x0 + 2 * x0 * S + 3 * S2) as u128);
    let p1 = U256::mul_u128_u128(s_mx0 as u128, dh as u128);
    mul_shr120_floor_i128(p1, quad)
}

#[derive(Clone, Copy, Default)]
struct InclRay {
    lam: i128,
    m: i128,
    x: i128,
    ea: i128,
    sa: i128,
    sb: i128,
    xa: i128,
    xb: i128,
    eu: i128,
}

fn direct_min(
    a: &Pivot,
    b: &Pivot,
    fa: Option<&Fifth>,
    fb: Option<&Fifth>,
    rays: &[InclRay],
    fan: &Fan,
    lam_cap: i128,
) -> i128 {
    let na = fa.map(|f| f.iv.len()).unwrap_or(1);
    let nb = fb.map(|f| f.iv.len()).unwrap_or(1);
    let cap_lam = lam_cap * S;
    let mut best: Option<i128> = None;
    let mut lams = [0i128; 128];
    let nr = rays.len();
    assert!(nr <= lams.len());
    for ia in 0..na {
        for ib in 0..nb {
            for (i, r) in rays.iter().enumerate() {
                let mut sa = r.sa;
                let mut sb = r.sb;
                if sa >= sb {
                    if let Some(f) = fa {
                        sa = sa.min(ref_sup(a, f, r.xa, r.eu, ia));
                    }
                } else if let Some(f) = fb {
                    sb = sb.min(ref_sup(b, f, r.xb, r.eu, ib));
                }
                let hn = r.ea.max(sa).max(sb).max(1);
                lams[i] = (S2 / hn).min(cap_lam);
            }
            let mut big_n = 0i128;
            for i in 1..nr {
                let lp = lams[i - 1];
                let lq = lams[i];
                let mp = lp * rays[i - 1].x;
                let mq = lq * rays[i].x;
                let d_l = mul_div_floor_i128(fan.dets[i - 1] * lp, lq, S);
                let quad = mp * mp + mp * mq + mq * mq;
                big_n += U256::mul_u128_u128(d_l as u128, quad as u128).shr80_to_i128_checked();
            }
            best = Some(match best {
                None => big_n,
                Some(prev) => prev.min(big_n),
            });
        }
    }
    best.unwrap_or(0)
}

// Fixed for a given context, independent of the searched box.
pub fn ray_constants(kap: i128, alphas: &[(i128,i128)], fan: &Fan) -> Vec<Vec<(i128,i128)>> {
    alphas.iter().map(|&(an, ad)| {
        let a2 = an * an;
        let d2 = ad * ad;
        fan.rays.iter().map(|&(_, _, _, x, yr)| {
            let coeff = ((d2 + a2) * x * x + d2 * yr * yr) as u128;
            let n2 = coeff.checked_mul(S2 as u128).expect("incl_test5 n2 overflow");
            let eu = div_ceil_i128(sq_isqrt_ceil_u128(n2), ad);
            (eu, early_up(kap, -x * S, eu))
        }).collect()
    }).collect()
}

/// Inclined section test with fifth-direction per-owner linearised gains (`tpk5.incl_test5`).
#[allow(clippy::too_many_arguments)]
pub fn incl_test5(
    a: &Pivot,
    b: &Pivot,
    g0: i128,
    g1: i128,
    constants: &[Vec<(i128,i128)>],
    alphas: &[(i128, i128)],
    fan: &Fan,
    fa: Option<&Fifth>,
    fb: Option<&Fifth>,
    lam_cap: i128,
    c_a: Option<PredData>,
    c_b: Option<PredData>,
    mut stat: Option<&mut CorrStat>,
    rho_b: Option<i128>,
    skip_frac: i128,
    mut check_out: Option<&mut Vec<(i128, i128, i128)>>,
) -> Option<i128> {
    if a.arc.slo <= 0 || b.arc.slo <= 0 || a.rlo <= 0 || b.rlo <= 0 {
        return None;
    }
    let (slo, shi, clo, chi) = sc(g0, g1);
    if clo <= 0 {
        return None;
    }
    let big_j = divu(S, muld(a.rlo, a.arc.slo)) + divu(S, muld(b.rlo, b.arc.slo));
    let ka = kterm(a);
    let kb = kterm(b);
    let cap_lam = lam_cap * S;
    let nr = fan.rays.len();
    let mut rays_buf = [InclRay::default(); 128];
    assert!(nr <= rays_buf.len());
    let rays = &mut rays_buf[..nr];

    for (j, &(an, ad)) in alphas.iter().enumerate() {
        let big_k = ka + kb - mul_div_floor_i128(2 * an, slo, ad);
        let mut big_m = divu(big_j + 3 * big_k.max(0), clo);
        let ha = line1_lo(a, clo, chi, shi, an, ad);
        let hb = line1_lo(b, clo, chi, shi, an, ad);
        if let Some(ca) = c_a {
            let ga = incl_gain(a, ca, slo, shi, clo, chi, an, ad, hb);
            if ga >= big_m && big_m > 0 {
                big_m = 0;
            } else {
                big_m -= ga;
            }
        }
        let mut gb = if let Some(cb) = c_b {
            incl_gain(b, cb, slo, shi, clo, chi, an, ad, ha)
        } else {
            0
        };
        if let Some(rho0) = rho_b {
            let g2 = incl_gain2(b, rho0, slo, shi, clo, chi, an, ad, ha);
            if g2 > gb {
                gb = g2;
                if let Some(st) = stat.as_deref_mut() {
                    st.tri2 += 1;
                }
            }
        }
        if gb >= big_m && big_m > 0 {
            big_m = 0;
        } else {
            big_m -= gb;
        }

        let qa = a.arc.c0 + mul_div_floor_i128(an, muld(a.arc.slo, slo), ad);
        let qb = b.arc.c0 + mul_div_floor_i128(an, muld(b.arc.slo, slo), ad);
        let wca_hi = mulu(a.arc.shi, chi);
        let wca_lo = muld(a.arc.slo, clo);
        let zcb_hi = mulu(b.arc.shi, chi);
        let zcb_lo = muld(b.arc.slo, clo);
        for (i, &(_, _, _, x, yr)) in fan.rays.iter().enumerate() {
            let (eu, ea) = constants[j][i];
            let xa = -x * qa + if yr >= 0 { yr * wca_hi } else { yr * wca_lo };
            let xb = -x * qb + if yr >= 0 { -yr * zcb_lo } else { -yr * zcb_hi };
            let sa = a.sup(xa, eu);
            let sb = b.sup(xb, eu);
            let h = ea.max(sa).max(sb).max(1);
            let lam = (S2 / h).min(cap_lam);
            rays[i] = InclRay { lam, m: lam * x, x, ea, sa, sb, xa, xb, eu };
        }

        let mut big_n = 0i128;
        for i in 1..nr {
            let lp = rays[i - 1].lam;
            let mp = rays[i - 1].m;
            let lam = rays[i].lam;
            let m = rays[i].m;
            let d_l = mul_div_floor_i128(fan.dets[i - 1] * lp, lam, S);
            let quad = mp * mp + mp * m + m * m;
            big_n += U256::mul_u128_u128(d_l as u128, quad as u128).shr80_to_i128_checked();
        }
        if big_n > 8 * big_m {
            return Some(big_n - 8 * big_m);
        }
        if fa.is_none() && fb.is_none() {
            continue;
        }
        let deficit = 8 * big_m - big_n + 1;
        if skip_frac > 0 && deficit.saturating_mul(skip_frac) > big_n {
            continue;
        }
        let mut best_a = 0i128;
        let mut best_b = 0i128;
        let mut failed = false;
        // Precompute per-ray interval-independent values (z, t1, sz, rhi*eu) once across all m intervals.
        let mut z_cache = [0i128; 128];
        let mut t1_cache = [0i128; 128];
        let mut sz_cache = [0i128; 128];
        let mut re_cache = [0i128; 128];
        let mut w_cache = [0i128; 128];
        for arm in 0..2 {
            let fif = if arm == 0 { fa } else { fb };
            let Some(fif) = fif else { continue; };
            let piv = if arm == 0 { a } else { b };
            let other_min = if arm == 1 { Some(best_a) } else { None };
            // Precompute ray constants and edge weights for this arm's owned rays only.
            let mut owned_idx = [0usize; 128];
            let mut n_owned = 0usize;
            for i in 0..nr {
                let r = &rays[i];
                let own_is_a = r.sa >= r.sb;
                if (arm == 0) != own_is_a {
                    continue;
                }
                // Only the owner's support can decrease. A binding competitor or
                // an already capped lambda therefore makes the gain identically zero.
                if r.lam == cap_lam || r.ea >= r.sa.max(r.sb) || r.sa == r.sb {
                    continue;
                }
                let mut x_up = if arm == 0 { r.xa } else { r.xb };
                if x_up > r.eu {
                    x_up = r.eu;
                }
                if x_up < -r.eu {
                    x_up = -r.eu;
                }
                let z = divu(x_up, r.eu).clamp(-S, S);
                let t1 = if fif.bad == BadFifth::NoG {
                    -S
                } else {
                    fif.gk_up(z)
                };
                let sz = sqrt_up(S - muld(z, z) + 1).min(S);
                let re = mulu(piv.rhi, r.eu);
                // Precompute linear weight per unit dl across adjacent edges? Store exact (d*lo, 3m^2+2m*mo+mo^2)
                // directly inside loop using exact integer arithmetic — zero rounding change.
                z_cache[i] = z;
                t1_cache[i] = t1;
                sz_cache[i] = sz;
                re_cache[i] = re;
                w_cache[i] = if arm == 0 { r.ea.max(r.sb).max(1) } else { r.ea.max(r.sa).max(1) };
                owned_idx[n_owned] = i;
                n_owned += 1;
            }
            let mut mins: Option<i128> = None;
            // Cyclic permutation. Every interval still participates in a PASS.
            for offset in 0..fif.iv.len() {
                let idx = (offset + fif.iv.len() / 2) % fif.iv.len();
                let (c0lo, s0up, c1hi, amul) = fif.iv[idx];
                let mut tot = 0i128;
                for &i in &owned_idx[..n_owned] {
                    // All summands are nonnegative. No remaining term can lower
                    // the previous minimum once this partial sum attains it.
                    if mins.is_some_and(|prev| tot >= prev) {
                        break;
                    }
                    let r = &rays[i];
                    let z = z_cache[i];
                    let t1 = t1_cache[i];
                    let g = if z > c1hi && fif.bad != BadFifth::NoG {
                        t1
                    } else {
                        let mm = if z < c0lo {
                            (mulu(c0lo, z) + mulu(s0up, sz_cache[i])).min(S)
                        } else {
                            S
                        };
                        let t2 = mul_div_ceil_i128(amul, S + mm, 2 * S);
                        t1.max(t2)
                    };
                    let s_ref = if g <= 0 { 0 } else { mulu(re_cache[i], g) };
                    let s_own = if arm == 0 { r.sa } else { r.sb };
                    let sn = s_own.min(s_ref);
                    let hn = w_cache[i].max(sn);
                    let lam_n = (S2 / hn).min(cap_lam);
                    let dl = lam_n - r.lam;
                    if dl <= 0 {
                        continue;
                    }
                    let m = r.m;
                    if i > 0 {
                        let o = i - 1;
                        let d = fan.dets[o];
                        let lo = rays[o].lam;
                        let mo = rays[o].m;
                        let d_l = mul_div_floor_i128(d * dl, lo, S);
                        let quad = 3 * m * m + 2 * m * mo + mo * mo;
                        tot += U256::mul_u128_u128(d_l as u128, quad as u128).shr80_to_i128_checked();
                    }
                    if i + 1 < nr {
                        let o = i + 1;
                        let d = fan.dets[i];
                        let lo = rays[o].lam;
                        let mo = rays[o].m;
                        let d_l = mul_div_floor_i128(d * dl, lo, S);
                        let quad = 3 * m * m + 2 * m * mo + mo * mo;
                        tot += U256::mul_u128_u128(d_l as u128, quad as u128).shr80_to_i128_checked();
                    }
                }
                mins = Some(match mins {
                    None => tot,
                    Some(prev) => prev.min(tot),
                });
                if check_out.is_none() {
                    if let Some(om) = other_min {
                        if om + mins.unwrap() < deficit {
                            failed = true;
                            break;
                        }
                    }
                }
            }
            if arm == 0 {
                best_a = mins.unwrap_or(0);
            } else {
                best_b = mins.unwrap_or(0);
            }
            if failed {
                break;
            }
        }
        if failed {
            continue;
        }
        let gn = best_a + best_b;
        let n5 = big_n + gn;
        if let Some(co) = check_out.as_deref_mut() {
            let nd = direct_min(a, b, fa, fb, rays, fan, lam_cap);
            co.push((big_n, gn, nd));
        }
        if gn > 0 {
            if let Some(st) = stat.as_deref_mut() {
                st.fifth += 1;
            }
        }
        if n5 > 8 * big_m {
            return Some(n5 - 8 * big_m);
        }
    }
    None
}

// ---------------------------------------------------------------- PRNG & self-checks

struct Rng(u64);

impl Rng {
    fn next_u64(&mut self) -> u64 {
        let mut z = self.0.wrapping_add(0x9e3779b97f4a7c15);
        self.0 = z;
        z = (z ^ (z >> 30)).wrapping_mul(0xbf58476d1ce4e5b9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94d049bb133111eb);
        z ^ (z >> 31)
    }

    fn next_f64(&mut self) -> f64 {
        ((self.next_u64() >> 11) as f64) * (1.0 / ((1u64 << 53) as f64))
    }

    fn uniform(&mut self, lo: f64, hi: f64) -> f64 {
        lo + (hi - lo) * self.next_f64()
    }

    fn gauss(&mut self) -> f64 {
        let u1 = self.next_f64().max(1e-15);
        let u2 = self.next_f64();
        (-2.0 * u1.ln()).sqrt() * (2.0 * std::f64::consts::PI * u2).cos()
    }

    fn rdir(&mut self) -> [f64; 3] {
        loop {
            let v = [self.gauss(), self.gauss(), self.gauss()];
            let n = (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt();
            if n > 1e-9 {
                return [v[0] / n, v[1] / n, v[2] / n];
            }
        }
    }
}

/// Port of `lf66d/fifthcheck.py`: float diagnostic sampler verifying `ref_sup` on random chains.
/// Returns `(tested, violations, worst)`.
pub fn run_fifthcheck(n_chains: usize, seed: u64, k: u32, m: usize, bad: BadFifth) -> (usize, usize, f64) {
    let fif = Fifth::new(k, m, bad);
    let mut rng = Rng(seed);
    let (alo_n, alo_d, ahi_n, ahi_d) = a_range(k);
    let lo_f = (alo_n as f64) / (alo_d as f64);
    let hi_f = (ahi_n as f64) / (ahi_d as f64);
    let dot = |u: [f64; 3], v: [f64; 3]| u[0] * v[0] + u[1] * v[1] + u[2] * v[2];
    let mut viol = 0usize;
    let mut worst = -1e9f64;
    let mut tested = 0usize;
    let sf = S as f64;
    for _ in 0..n_chains {
        let r = rng.uniform(0.05, 1.0);
        let nj = rng.rdir();
        let mut q: Vec<[f64; 3]> = Vec::with_capacity((k + 2) as usize);
        q.push([r * nj[0], r * nj[1], r * nj[2]]);
        for _ in 0..(k + 1) {
            let c = *q.last().unwrap();
            let rad_max = dot(c, c).sqrt() / 2.0;
            let u = rng.rdir();
            let rad = rad_max * rng.next_f64().powf(0.15);
            q.push([
                c[0] / 2.0 + rad * u[0],
                c[1] / 2.0 + rad * u[1],
                c[2] / 2.0 + rad * u[2],
            ]);
        }
        let q5 = q[k as usize];
        let n5 = dot(q5, q5).sqrt();
        if n5 < 1e-12 {
            continue;
        }
        let d5 = (dot(nj, q5) / n5).clamp(-1.0, 1.0).acos();
        let av = (d5 / (k as f64)).cos();
        let r_sc = (r * sf) as i128 + 1;
        let piv = Pivot {
            arc: crate::tpk::Arc::new(0, S),
            rlo: r_sc,
            rhi: r_sc,
            j: 0,
        };
        for _ in 0..4 {
            let mut v = rng.rdir();
            if rng.next_f64() < 0.5 {
                let base = if rng.next_f64() < 0.5 {
                    nj
                } else {
                    [q5[0] / n5, q5[1] / n5, q5[2] / n5]
                };
                let s = rng.uniform(0.0, 0.7);
                v = [base[0] + s * v[0], base[1] + s * v[1], base[2] + s * v[2]];
            }
            let vn = dot(v, v).sqrt();
            let l_len = rng.uniform(0.3, 2.0);
            v = [v[0] / vn * l_len, v[1] / vn * l_len, v[2] / vn * l_len];
            let mut act = -1e30f64;
            for qq in &q {
                act = act.max(dot(*qq, v));
            }
            let eup = (l_len * rng.uniform(1.0, 1.3) * sf) as i128 + 2;
            let xup = (dot(nj, v) * sf) as i128 + 2;
            for idx in 0..m {
                let a0 = lo_f + (hi_f - lo_f) * (idx as f64) / (m as f64);
                let a1 = lo_f + (hi_f - lo_f) * ((idx + 1) as f64) / (m as f64);
                if a0 - 1e-12 <= av && av <= a1 + 1e-12 {
                    let b = (ref_sup(&piv, &fif, xup, eup, idx) as f64) / sf;
                    tested += 1;
                    worst = worst.max(act - b);
                    if act > b + 1e-9 {
                        viol += 1;
                    }
                }
            }
        }
    }
    let bad_s = match bad {
        BadFifth::None => "None",
        BadFifth::A0 => "a0",
        BadFifth::NoG => "noG",
    };
    println!(
        "fifthcheck k {} m {} bad {} N {} seed {} tests {} violations {} max(actual - bound) {:.6e}",
        k, m, bad_s, n_chains, seed, tested, viol, worst
    );
    (tested, viol, worst)
}

/// Port of `lf66d/fifthgain.py`: exact integer check of linearised per-owner gains vs direct min.
/// Returns `(checked, violations, max_ratio)`.
pub fn run_fifthgain(n_boxes: usize, seed: u64, ma: usize, mb: usize, bad_x3: bool) -> (usize, usize, f64) {
    let fa = Fifth::new(1, ma, BadFifth::None);
    let fb = Fifth::new(3, mb, BadFifth::None);
    let fan = Fan::new(24, 0);
    let mut rng = Rng(seed);
    let kap = crate::tpk::rat_hi(1175, 1000);
    let alphas = [(28, 100)];
    let mut used = 0usize;
    let mut viol = 0usize;
    let mut maxratio = 0.0f64;
    let mut check_vec = Vec::new();
    let sc_lo = |x: f64| -> i128 {
        let num = (x * 1_000_000.0).floor() as i128;
        mul_div_floor_i128(num, S, 1_000_000)
    };
    let sc_hi = |x: f64| -> i128 {
        let num = (x * 1_000_000.0).ceil() as i128;
        mul_div_ceil_i128(num, S, 1_000_000)
    };
    for _ in 0..n_boxes {
        let iv = |rng: &mut Rng, lo: f64, hi: f64| -> (i128, i128) {
            let x = lo + (hi - lo) * rng.next_f64();
            let w = if rng.next_f64() < 0.5 { 0.0 } else { 0.01 };
            (sc_lo(x), sc_hi((x + w).min(hi)))
        };
        let (u0, u1) = iv(&mut rng, 0.0, 0.6);
        let (r0, r1) = iv(&mut rng, 0.6, 0.95);
        let (v0, v1) = iv(&mut rng, 0.4, 0.79);
        let (q0, q1_raw) = iv(&mut rng, 0.9, 1.0);
        let q1 = q1_raw.min(S);
        let (g0_raw, g1_raw) = iv(&mut rng, -1.0, -0.8);
        let g0 = g0_raw.max(-S);
        let g1 = g1_raw.min(S);
        let a = crate::tpk::make_pivot_actual(u0, u1, r0, r1, 4);
        let b = crate::tpk::make_pivot(v0, v1, q0, q1, 2);
        check_vec.clear();
        let _ = incl_test5(
            &a,
            &b,
            g0,
            g1,
            &ray_constants(kap, &alphas, &fan),
            &alphas,
            &fan,
            Some(&fa),
            Some(&fb),
            8,
            None,
            None,
            None,
            None,
            0,
            Some(&mut check_vec),
        );
        for &(n0, gn, nd) in &check_vec {
            used += 1;
            let g = if bad_x3 { 3 * gn } else { gn };
            if n0 + g > nd {
                viol += 1;
            }
            if nd > n0 {
                let ratio = (gn as f64) / ((nd - n0) as f64);
                if ratio > maxratio {
                    maxratio = ratio;
                }
            }
        }
    }
    println!(
        "fifthgain N {} seed {} fifth {} {} bad {} checked {} violations {} max gain/(direct - base) {:.4}",
        n_boxes,
        seed,
        ma,
        mb,
        if bad_x3 { "x3" } else { "None" },
        used,
        viol,
        maxratio
    );
    (used, viol, maxratio)
}
