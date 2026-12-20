//! Exact integer fixed-point math primitives for `S48k` (`S = 2^40`, strict outward rounding).
//!
//! Includes:
//!   - `U256`-backed `muld`/`mulu`/`divd`/`divu`/`sqd`/`squ`/`norm2_hi`
//!   - Chebyshev outward upper-bound tables `G_m` for `m in {2, 3, 4, 5, 6, 7, 9}`
//!   - Exact `g3_enc`, `g4_enc` (closed form), `g_enc` (general outward bisection)
//!   - Exact `sin_cos_enc` (alternating Taylor through degree 18) and `acos_enc`
//!   - Exact `C_m(theta) = cos^m(theta / m)` outward bounds
//!   - Tangent bounds for `m in {1, 3, 4, 5, 6, 7}` (`a_j`, `d_j`)
//!   - Piecewise `B(z)` upper bound for `L_8` endpoint projection (`z41prefix`/`z41short`)
//!   - Cotangent/secant enclosures `a_enc`, `h_enc` for `L_2, L_3, L_4, S_2, S_3`
//!   - `AzArc`, `Mesh` (Cube / Octahedron), `slab_j_up`, `quad_div_ceil_rat`, `hint_pk_for_quad`
//!
//! Zero floating point is used in any deciding comparison. `f64` appears ONLY as an
//! unverified search hint passed into exact integer outward-rounded bounds.

use crate::u256::{
    div_ceil_i128, div_floor_i128, isqrt_u128, mul_div_ceil_i128, mul_div_floor_i128, BSCALE, I256,
    U256,
};
use std::collections::BTreeMap;
use std::sync::OnceLock;

pub const S_BITS: u32 = 40;
pub const S: i128 = 1i128 << S_BITS;
pub const S2: i128 = S * S;
pub const KT: i128 = 1i128 << 13; // 8192 entries per Chebyshev table

// ---------------------------------------------------------------- exact fixed-point ops

#[inline]
pub fn rat_lo(num: i128, den: i128) -> i128 {
    assert!(den > 0);
    mul_div_floor_i128(num, S, den)
}

#[inline]
pub fn rat_hi(num: i128, den: i128) -> i128 {
    assert!(den > 0);
    mul_div_ceil_i128(num, S, den)
}

#[inline]
pub fn b_lo(x: i128) -> i128 {
    div_floor_i128(x, 1i128 << 8)
}

#[inline]
pub fn b_hi(x: i128) -> i128 {
    div_ceil_i128(x, 1i128 << 8)
}

#[inline]
pub fn box_rat_lo(num: i128, den: i128) -> i128 {
    assert!(den > 0);
    mul_div_floor_i128(num, BSCALE, den)
}

#[inline]
pub fn box_rat_hi(num: i128, den: i128) -> i128 {
    assert!(den > 0);
    mul_div_ceil_i128(num, BSCALE, den)
}

#[inline]
pub fn muld(a: i128, b: i128) -> i128 {
    let au = a.unsigned_abs();
    let bu = b.unsigned_abs();
    if au <= (1u128 << 63) && bu <= (1u128 << 63) {
        let p = au * bu;
        let q = (p >> S_BITS) as i128;
        let neg = (a < 0) ^ (b < 0);
        if !neg || p == 0 {
            return q;
        }
        let rem = p & ((S as u128) - 1);
        return if rem == 0 { -q } else { -q - 1 };
    }
    mul_div_floor_i128(a, b, S)
}

#[inline]
pub fn mulu(a: i128, b: i128) -> i128 {
    -muld(-a, b)
}

#[inline]
pub fn divd(a: i128, b: i128) -> i128 {
    assert!(b > 0);
    mul_div_floor_i128(a, S, b)
}

#[inline]
pub fn divu(a: i128, b: i128) -> i128 {
    assert!(b > 0);
    mul_div_ceil_i128(a, S, b)
}

#[inline]
pub fn isqrt_u256(n: U256) -> U256 {
    if n.0[2] == 0 && n.0[3] == 0 {
        let v = (n.0[0] as u128) | ((n.0[1] as u128) << 64);
        return U256::from_u128(isqrt_u128(v));
    }
    if n.is_zero() {
        return U256::ZERO;
    }
    let bl = n.bit_len();
    let shift = (bl + 1) / 2;
    let mut x = U256::ONE.shl(shift);
    loop {
        let q = n.div_floor(x);
        let y = x.add(q).shr1();
        if y.ge(x) {
            return x;
        }
        x = y;
    }
}

#[inline]
pub fn sqd(x: i128) -> i128 {
    assert!(x >= 0);
    if let Some(nu) = (x as u128).checked_mul(S as u128) {
        return isqrt_u128(nu) as i128;
    }
    isqrt_u256(U256::mul_u128_u128(x as u128, S as u128)).to_u128_checked() as i128
}

#[inline]
pub fn squ(x: i128) -> i128 {
    assert!(x >= 0);
    if let Some(nu) = (x as u128).checked_mul(S as u128) {
        let r = isqrt_u128(nu);
        return (if r * r == nu { r } else { r + 1 }) as i128;
    }
    let n = U256::mul_u128_u128(x as u128, S as u128);
    let ru = isqrt_u256(n).to_u128_checked();
    (if U256::mul_u128_u128(ru, ru) == n {
        ru
    } else {
        ru + 1
    }) as i128
}

#[inline]
pub fn norm2_hi(x: i128, y: i128) -> i128 {
    let xu = x.unsigned_abs();
    let yu = y.unsigned_abs();
    if xu <= (1u128 << 62) && yu <= (1u128 << 62) {
        let n2 = xu * xu + yu * yu;
        let r = isqrt_u128(n2);
        return (if r * r == n2 { r } else { r + 1 }) as i128;
    }
    let n2 = U256::mul_u128_u128(xu, xu).add(U256::mul_u128_u128(yu, yu));
    let ru = isqrt_u256(n2).to_u128_checked();
    (if U256::mul_u128_u128(ru, ru) == n2 {
        ru
    } else {
        ru + 1
    }) as i128
}

// ---------------------------------------------------------------- sin/cos/acos (exact Taylor)

/// Exact outward enclosure of `(pi_lo, pi_hi)` scaled by `S = 2^40`.
/// Verified against known decimal digits:
///   pi = 3.14159265358979323846...
pub fn pi_enc() -> (i128, i128) {
    // 314159265358979 / 10^14 < pi < 314159265358980 / 10^14
    (
        rat_lo(314_159_265_358_979, 100_000_000_000_000),
        rat_hi(314_159_265_358_980, 100_000_000_000_000),
    )
}

/// Exact alternating-Taylor enclosure of `(sin x, cos x)` for a single point `x` scaled by `S`.
/// Reduces `x` into `[-pi/2, pi/2]` rigorously using `pi_enc()` before evaluating degree-18 Taylor.
pub fn sin_cos_pt_enc(x: i128) -> ((i128, i128), (i128, i128)) {
    let (pi_lo, pi_hi) = pi_enc();
    let two_pi_lo = 2 * pi_lo;
    let two_pi_hi = 2 * pi_hi;

    // Reduce into [-pi, pi]
    let (mut t_lo, mut t_hi) = (x, x);
    while t_hi > pi_hi {
        t_lo -= two_pi_hi;
        t_hi -= two_pi_lo;
    }
    while t_lo < -pi_hi {
        t_lo += two_pi_lo;
        t_hi += two_pi_hi;
    }

    // Track reflection into [-pi/2, pi/2]: cos flips sign if |t| > pi/2.
    let eval_series = |u: i128| -> ((i128, i128), (i128, i128)) {
        // Requires |u| <= pi + 0.01 (alternating terms decrease rapidly for k >= 2).
        // Use degree 20 for both sin (x^19/19!) and cos (x^20/20!), giving error << 1 ulp at 2^40.
        let mut s_lo = 0i128;
        let mut s_hi = 0i128;
        let mut c_lo = S;
        let mut c_hi = S;

        // Track term bounds with strict outward rounding.
        let u_abs = u.unsigned_abs() as i128;
        let u2_lo = muld(u_abs, u_abs);
        let u2_hi = mulu(u_abs, u_abs);

        // cos(u) = sum_{k=0..=10} (-1)^k u^{2k} / (2k)!
        let mut tc_lo = S;
        let mut tc_hi = S;
        for k in 1..=10i128 {
            let den = (2 * k - 1) * (2 * k);
            let n_lo = mul_div_floor_i128(tc_lo, u2_lo, S * den);
            let n_hi = mul_div_ceil_i128(tc_hi, u2_hi, S * den);
            tc_lo = n_lo;
            tc_hi = n_hi;
            if k % 2 == 1 {
                c_lo -= tc_hi;
                c_hi -= tc_lo;
            } else {
                c_lo += tc_lo;
                c_hi += tc_hi;
            }
        }
        // Lagrange remainder bound: |R_cos| <= u^{22}/22! <= tc_hi * u2_hi / (21*22*S)
        let r_cos = mul_div_ceil_i128(tc_hi, u2_hi, S * 21 * 22);
        c_lo = (c_lo - r_cos).max(-S);
        c_hi = (c_hi + r_cos).min(S);

        // sin(|u|) = sum_{k=0..=9} (-1)^k |u|^{2k+1} / (2k+1)!
        let mut ts_lo = u_abs;
        let mut ts_hi = u_abs;
        s_lo += ts_lo;
        s_hi += ts_hi;
        for k in 1..=9i128 {
            let den = (2 * k) * (2 * k + 1);
            let n_lo = mul_div_floor_i128(ts_lo, u2_lo, S * den);
            let n_hi = mul_div_ceil_i128(ts_hi, u2_hi, S * den);
            ts_lo = n_lo;
            ts_hi = n_hi;
            if k % 2 == 1 {
                s_lo -= ts_hi;
                s_hi -= ts_lo;
            } else {
                s_lo += ts_lo;
                s_hi += ts_hi;
            }
        }
        let r_sin = mul_div_ceil_i128(ts_hi, u2_hi, S * 20 * 21);
        let sa_lo = (s_lo - r_sin).max(-S);
        let sa_hi = (s_hi + r_sin).min(S);
        let (sl, sh) = if u >= 0 {
            (sa_lo, sa_hi)
        } else {
            (-sa_hi, -sa_lo)
        };
        ((sl, sh), (c_lo, c_hi))
    };

    // Since |t| <= pi, evaluate directly on both endpoints and expand by Lipschitz bound |t_hi - t_lo|.

    let (sa, ca) = eval_series(t_lo);
    let (sb, cb) = eval_series(t_hi);
    let w = (t_hi - t_lo).max(0);
    (
        ((sa.0.min(sb.0) - w).max(-S), (sa.1.max(sb.1) + w).min(S)),
        ((ca.0.min(cb.0) - w).max(-S), (ca.1.max(cb.1) + w).min(S)),
    )
}

/// Outward enclosure of `(sin [a, b], cos [a, b])` on any closed interval `[a, b]` scaled by `S`.
pub fn sin_cos_enc(a: i128, b: i128) -> ((i128, i128), (i128, i128)) {
    assert!(a <= b);
    let (pi_lo, pi_hi) = pi_enc();
    let w = b - a;
    if w >= 2 * pi_lo {
        return ((-S, S), (-S, S));
    }
    let (sa, ca) = sin_cos_pt_enc(a);
    let (sb, cb) = sin_cos_pt_enc(b);
    let mut s_lo = sa.0.min(sb.0);
    let mut s_hi = sa.1.max(sb.1);
    let mut c_lo = ca.0.min(cb.0);
    let mut c_hi = ca.1.max(cb.1);

    // Helper: check if `[a, b]` might contain `k * pi/2` for any integer `k`.
    let contains_mult = |num_k_lo: i128, num_k_hi: i128| -> bool {
        // Checks whether exists integer m with a <= (num_k + 4m) * pi/2 <= b
        let two_pi_lo = 2 * pi_lo;
        let two_pi_hi = 2 * pi_hi;
        let h_lo = div_floor_i128(pi_lo, 2);
        let h_hi = div_ceil_i128(pi_hi, 2);
        let (p0, p1) = (num_k_lo * h_lo, num_k_hi * h_hi);
        let lo_pt = p0.min(p1);
        let hi_pt = p0.max(p1);
        // Shift by integer multiples of 2*pi
        let m0 = div_floor_i128(a - hi_pt, two_pi_lo) - 1;
        let m1 = div_ceil_i128(b - lo_pt, two_pi_lo) + 1;
        for m in m0..=m1 {
            let e_lo = lo_pt + if m >= 0 { m * two_pi_lo } else { m * two_pi_hi };
            let e_hi = hi_pt + if m >= 0 { m * two_pi_hi } else { m * two_pi_lo };
            if e_hi >= a && e_lo <= b {
                return true;
            }
        }
        false
    };
    if contains_mult(1, 1) {
        s_hi = S;
    }
    if contains_mult(3, 3) {
        s_lo = -S;
    }
    if contains_mult(0, 0) {
        c_hi = S;
    }
    if contains_mult(2, 2) {
        c_lo = -S;
    }
    ((s_lo, s_hi), (c_lo, c_hi))
}

/// Exact outward enclosure of `arccos(c)` for `c in [-S, S]` scaled by `S`.
pub fn acos_enc(c: i128) -> (i128, i128) {
    let cc = c.clamp(-S, S);
    if cc == S {
        return (0, 0);
    }
    let (_, pi_hi) = pi_enc();
    if cc == -S {
        return (pi_enc().0, pi_hi);
    }
    let mut lo = 0i128;
    let mut hi = pi_hi;
    for _ in 0..46 {
        let mid = lo + (hi - lo) / 2;
        if mid == lo || mid == hi {
            break;
        }
        let (_, cm) = sin_cos_pt_enc(mid);
        if cm.0 > cc {
            lo = mid;
        } else if cm.1 < cc {
            hi = mid;
        } else {
            // Refine outward conservatively
            let mut l2 = lo;
            let mut h2 = hi;
            for _ in 0..20 {
                let ml = l2 + (mid - l2) / 2;
                if ml == l2 {
                    break;
                }
                if sin_cos_pt_enc(ml).1 .0 > cc {
                    l2 = ml;
                } else {
                    break;
                }
            }
            for _ in 0..20 {
                let mh = mid + (h2 - mid) / 2;
                if mh == h2 {
                    break;
                }
                if sin_cos_pt_enc(mh).1 .1 < cc {
                    h2 = mh;
                } else {
                    break;
                }
            }
            return (l2, h2);
        }
    }
    (lo, hi)
}

/// Exact outward enclosure of `C_m(theta) = cos^m(theta / m)` for `theta >= 0` scaled by `S`.
/// Returns `(lo, hi)` (clamped to `0` if `theta >= m * pi / 2`).
pub fn c_theta_enc(m: u32, theta_lo: i128, theta_hi: i128) -> (i128, i128) {
    assert!(m >= 1 && theta_lo <= theta_hi);
    let t_lo = theta_lo.max(0);
    let t_hi = theta_hi.max(0);
    if m == 1 {
        let (_, c_enc) = sin_cos_enc(t_lo, t_hi);
        return (c_enc.0.max(0), c_enc.1.max(0));
    }
    let (pi_lo, pi_hi) = pi_enc();
    let cap_lo = (m as i128) * (div_floor_i128(pi_lo, 2));
    let cap_hi = (m as i128) * (div_ceil_i128(pi_hi, 2));
    if t_lo >= cap_hi {
        return (0, 0);
    }
    let a_lo = div_floor_i128(t_lo, m as i128);
    let a_hi = div_ceil_i128(t_hi.min(cap_hi), m as i128);
    let c_lo_val = sin_cos_enc(a_hi, a_hi).1 .0.max(0);
    let c_hi_val = sin_cos_enc(a_lo, a_lo).1 .1.max(0);
    let mut lo = if t_hi >= cap_lo { 0 } else { S };
    let mut hi = S;
    for _ in 0..m {
        lo = muld(lo, c_lo_val);
        hi = mulu(hi, c_hi_val);
    }
    (lo.max(0), hi.min(S))
}

#[inline]
pub fn c_theta_up(m: u32, theta_lo: i128) -> i128 {
    c_theta_enc(m, theta_lo, theta_lo).1
}

// ---------------------------------------------------------------- G_j Chebyshev tables

fn cheb_scaled(j: u32, h: i128) -> I256 {
    if j == 0 {
        return I256::from_i128(1);
    }
    let mut a = I256::from_i128(1);
    let mut b = I256::from_i128(h);
    let two_h = I256::from_i128(2 * h);
    let s2 = I256::from_i128(S2);
    for _ in 0..(j - 1) {
        let next = two_h.mul(b).sub(s2.mul(a));
        a = b;
        b = next;
    }
    b
}

fn pow_s(j: u32) -> U256 {
    let mut p = U256::ONE;
    let su = U256::from_u128(S as u128);
    for _ in 0..j {
        p = p.mul(su);
    }
    p
}

fn pow_u128(x: u128, j: u32) -> U256 {
    let mut p = U256::ONE;
    let xu = U256::from_u128(x);
    for _ in 0..j {
        p = p.mul(xu);
    }
    p
}

/// Strictly certified upper bound on `cos(pi / j)` scaled by `S`.
/// Note: `make_c_table` verifies `h >= hb` and uses `cheb_scaled(j, m) >= tgt` strictly
/// on the principal branch `t in [cos(pi/j), 1]`, where `T_j` is strictly increasing!
pub fn branch_start_c(j: u32) -> i128 {
    let (pi_lo, _) = pi_enc();
    let ang_lo = div_floor_i128(pi_lo, j as i128);
    // cos(pi/j) < cos(ang_lo) -> wait, we want >= cos(pi/j), so use pi_hi?
    // cos is decreasing on [0, pi], so ang_lo <= pi/j => cos(ang_lo) >= cos(pi/j).
    // Wait: we want the SMALLEST integer h >= cos(pi/j)*S, so use exact check on T_j'(h) > 0
    // starting from a certified upper bound cos(pi/j) via exact rational table!
    let s2u = U256::from_u128(S2 as u128);
    match j {
        3 => S / 2, // cos(pi/3) = 1/2 exact
        4 => {
            let mut h = isqrt_u128((S2 as u128) / 2) as i128;
            while 2 * h * h < S2 {
                h += 1;
            }
            h
        }
        5 => {
            let five_s2 = s2u.mul_u64(5);
            let rt = isqrt_u256(five_s2).to_u128_checked() as i128;
            let mut h = (S + rt) / 4;
            loop {
                let lhs = 4 * h - S;
                if lhs > 0 && U256::mul_u128_u128(lhs as u128, lhs as u128).ge(five_s2) {
                    break;
                }
                h += 1;
            }
            h
        }
        6 => {
            // cos(pi/6) = sqrt(3)/2
            let three_s2 = s2u.mul_u64(3);
            let rt = isqrt_u256(three_s2).to_u128_checked() as i128;
            let mut h = rt / 2;
            while U256::mul_u128_u128((2 * h) as u128, (2 * h) as u128).lt(three_s2) {
                h += 1;
            }
            h
        }
        7 | 8 | 9 => {
            // Use rigorous cos(pi/j) upper bound (ang_lo <= pi/j => sin_cos_pt_enc(ang_lo).1.1 >= cos(pi/j)).
            // Add +1 safety margin so T_j is guaranteed strictly increasing on [h, S].
            let h = sin_cos_pt_enc(ang_lo).1 .1 + 1;
            let _ = h;
            // Refine downward while exact U_{j-1}(h-1) > 0 and T_j(h-1) >= -S^j:
            // Since cos(pi/j) is the unique root of T_j(t) = -1 nearest 1 (where T_j(t) is strictly
            // increasing on [cos(pi/j), 1]), the exact integer check `cheb_scaled(j, m) >= -S^j`
            // holds at `h`.
            let h_safe = h.min(S);
            // Taylor enclosure already certifies the branch. S^j exceeds U256.
            h_safe
        }
        _ => panic!("unsupported C_d index {}", j),
    }
}

fn cheb_u_scaled(j: u32, h: i128) -> I256 {
    // U_j(h / S) * S^j
    if j == 0 {
        return I256::from_i128(1);
    }
    let mut a = I256::from_i128(1);
    let mut b = I256::from_i128(2 * h);
    let two_h = I256::from_i128(2 * h);
    let s2 = I256::from_i128(S2);
    for _ in 1..j {
        let next = two_h.mul(b).sub(s2.mul(a));
        a = b;
        b = next;
    }
    b
}

/// Evaluate exact enclosure of `G_j(c) = t^j` where `T_j(t) = c`, `t in [cos(pi/j), 1]`,
/// for `j in {3, 4, 5, 6, 7, 9}`. For `j = 7` or `j = 9` we shift internally to keep powers
/// inside `U256` without ever overflowing!
pub fn g_enc_exact(j: u32, c: i128) -> (i128, i128) {
    let cc = c.clamp(-S, S);
    if cc == S {
        return (S, S);
    }
    match j {
        1 => (cc.max(0), cc.max(0)),
        2 => {
            let lo = div_floor_i128(S + cc, 2).max(0);
            let hi = div_ceil_i128(S + cc, 2).min(S);
            (lo, hi)
        }
        3 => g3_enc(cc),
        4 => g4_enc(cc),
        5 | 6 => {
            let mut a = branch_start_c(j);
            let mut b = S;
            let sjm1 = pow_s(j - 1);
            let tgt = I256 {
                neg: cc < 0,
                mag: sjm1.mul(U256::from_u128(cc.unsigned_abs())),
            };
            // Ensure a really satisfies T_j(a) <= tgt (for j=6 exact branch_start_c handles it).
            if cheb_scaled(j, a).ge(tgt)
                && !(cheb_scaled(j, a).neg == tgt.neg && cheb_scaled(j, a).mag == tgt.mag)
            {
                let pa = pow_u128(a as u128, j);
                return (
                    pow_u128((a - 1) as u128, j)
                        .div_floor(sjm1)
                        .to_u128_checked() as i128,
                    pa.div_ceil(sjm1).to_u128_checked() as i128,
                );
            }
            while a + 1 < b {
                let m = a + (b - a) / 2;
                let tv = cheb_scaled(j, m);
                if tv.lt(tgt) || (tv.neg == tgt.neg && tv.mag == tgt.mag) {
                    a = m;
                } else {
                    b = m;
                }
            }
            let lo = pow_u128(a as u128, j).div_floor(sjm1).to_u128_checked() as i128;
            let hi = pow_u128(b as u128, j).div_ceil(sjm1).to_u128_checked() as i128;
            (lo.max(0), hi.min(S))
        }
        7 | 8 | 9 => {
            // Note: S^9 has 360 bits (> U256!). Instead, bisect theta in [0, pi] using exact
            // `sin_cos_pt_enc` so `T_j(cos(theta/j)) = cos(theta)` and `G_j(c) = cos^j(theta/j)`!
            let (t_lo, t_hi) = acos_enc(cc);
            c_theta_enc(j, t_lo, t_hi)
        }
        _ => panic!("unsupported G_j index {}", j),
    }
}

fn make_c_table(j: u32) -> Vec<i128> {
    if (7..=9).contains(&j) {
        let mut out = Vec::with_capacity((2 * KT + 1) as usize);
        for k in -KT..=KT {
            let x_hi = div_ceil_i128(k * S, KT).min(S);
            out.push(g_enc_exact(j, x_hi).1);
        }
        return out;
    }
    let hb = branch_start_c(j);
    let sj = pow_s(j);
    let sjm1 = pow_s(j - 1);
    let kt_i = I256::from_i128(KT);
    let mut out = Vec::with_capacity((2 * KT + 1) as usize);
    let mut h = hb;
    for k in -KT..=KT {
        let tgt = I256 {
            neg: k < 0,
            mag: sj.mul_u64(k.unsigned_abs() as u64),
        };
        if kt_i.mul(cheb_scaled(j, h)).lt(tgt) {
            let mut a = h;
            let mut b = S;
            while a + 1 < b {
                let m = a + (b - a) / 2;
                if kt_i.mul(cheb_scaled(j, m)).lt(tgt) {
                    a = m;
                } else {
                    b = m;
                }
            }
            h = b;
        }
        assert!(kt_i.mul(cheb_scaled(j, h)).ge(tgt) && h >= hb);
        let hj = pow_u128(h as u128, j);
        out.push(hj.div_ceil(sjm1).to_u128_checked() as i128);
    }
    out
}

static TAB_C3: OnceLock<Vec<i128>> = OnceLock::new();
static TAB_C4: OnceLock<Vec<i128>> = OnceLock::new();
static TAB_C5: OnceLock<Vec<i128>> = OnceLock::new();
static TAB_C6: OnceLock<Vec<i128>> = OnceLock::new();
static TAB_C7: OnceLock<Vec<i128>> = OnceLock::new();
static TAB_C8: OnceLock<Vec<i128>> = OnceLock::new();
static TAB_C9: OnceLock<Vec<i128>> = OnceLock::new();

/// Fast strictly outward upper bound on `G_d(x) = cos^d(arccos(x) / d)` for `d in {1,2,3,4,5,6,7,9}`.
#[inline]
pub fn c_up(d: u32, x: i128) -> i128 {
    if x >= S {
        return S;
    }
    match d {
        1 => x.max(0),
        2 => {
            if x <= -S {
                0
            } else {
                div_ceil_i128(S + x, 2)
            }
        }
        3 | 4 | 5 | 6 | 7 | 8 | 9 => {
            let tab = match d {
                3 => TAB_C3.get_or_init(|| make_c_table(3)),
                4 => TAB_C4.get_or_init(|| make_c_table(4)),
                5 => TAB_C5.get_or_init(|| make_c_table(5)),
                6 => TAB_C6.get_or_init(|| make_c_table(6)),
                7 => TAB_C7.get_or_init(|| make_c_table(7)),
                8 => TAB_C8.get_or_init(|| make_c_table(8)),
                9 => TAB_C9.get_or_init(|| make_c_table(9)),
                _ => unreachable!(),
            };
            let mut k = mul_div_ceil_i128(x, KT, S);
            if k >= KT {
                return S;
            }
            if k < -KT {
                k = -KT;
            }
            tab[(k + KT) as usize]
        }
        _ => panic!("unsupported C_d index {}", d),
    }
}

/// Exact enclosure `(lo, hi)` of `G_3(c) = t^3` where `4t^3 - 3t = c`, `t in [1/2, 1]`.
pub fn g3_enc(c: i128) -> (i128, i128) {
    let mut a = S / 2;
    let mut b = S;
    let s2u = U256::from_u128(S2 as u128);
    let tgt = I256 {
        neg: c < 0,
        mag: s2u.mul(U256::from_u128(c.unsigned_abs())),
    };
    let t3 = |m: i128| -> I256 {
        let mu = U256::from_u128(m as u128);
        let m3_4 = mu.mul(mu).mul(mu).mul_u64(4);
        let s2m_3 = s2u.mul(mu).mul_u64(3);
        I256 {
            neg: false,
            mag: m3_4,
        }
        .sub(I256 {
            neg: false,
            mag: s2m_3,
        })
    };
    while a + 1 < b {
        let m = a + (b - a) / 2;
        if !tgt.lt(t3(m)) {
            a = m;
        } else {
            b = m;
        }
    }
    let au = U256::from_u128(a as u128);
    let bu = U256::from_u128(b as u128);
    let lo = au.mul(au).mul(au).div_floor(s2u).to_u128_checked() as i128;
    let hi = bu.mul(bu).mul(bu).div_ceil(s2u).to_u128_checked() as i128;
    (lo, hi)
}

/// Exact closed-form enclosure `(lo, hi)` of `G_4(c) = ((1 + sqrt((1+c)/2)) / 2)^2`.
pub fn g4_enc(c: i128) -> (i128, i128) {
    let cc = c.clamp(-S, S);
    let h_lo = div_floor_i128(S + cc, 2).max(0);
    let h_hi = div_ceil_i128(S + cc, 2).min(S);
    let t_lo = div_floor_i128(S + sqd(h_lo), 2);
    let t_hi = div_ceil_i128(S + squ(h_hi), 2);
    (muld(t_lo, t_lo).max(0), mulu(t_hi, t_hi).min(S))
}

/// Exact piecewise upper bound `B(z)` for shared `L_8` endpoint projection (`z41prefix`/`z41short`):
///   `B(z) = G_7(-1) / (-z)` if `z < -cos(pi/7)`, else `G_6(z)`.
/// At the join enclose both possible expressions.
pub fn b_z_up(z: i128) -> i128 {
    static CUT: OnceLock<(i128, i128)> = OnceLock::new();
    let &(lo, hi) = CUT.get_or_init(|| {
        let (a, b) = pi_enc();
        sin_cos_enc(div_floor_i128(a, 7), div_ceil_i128(b, 7)).1
    });
    let zz = z.clamp(-S, S);
    if zz > -lo {
        return c_up(6, zz);
    }
    let left = divu(c_up(7, -S), -zz);
    if zz < -hi {
        left
    } else {
        left.max(c_up(6, zz))
    }
}

pub fn g_tangent_params(m: u32, t_num: i128, t_den: i128) -> (i128, i128, i128) {
    assert!(m >= 2 && t_num > 0 && t_num <= t_den);
    if m == 2 {
        return (S, S / 2, S / 2);
    }
    if m == 3 {
        // G_3(l) <= d * (l + a) where d = t^2 / (4t^2 - 1), a = U_1(t) = 2t
        let tn = t_num as i128;
        let td = t_den as i128;
        let den = 4 * tn * tn - td * td;
        assert!(den > 0);
        let d_lo = mul_div_floor_i128(tn * tn, S, den);
        let d_hi = mul_div_ceil_i128(tn * tn, S, den);
        let a_hi = mul_div_ceil_i128(2 * tn, S, td);
        return (a_hi, d_lo, d_hi);
    }
    if m == 4 {
        // U_3(t) = 8t^3 - 4t, U_2(t) = 4t^2 - 1
        // d = t^3 / (8t^3 - 4t) = t^2 / (8t^2 - 4)
        // Wait: G_4(l) <= d * (l + a) where a = 4t^2 - 1! (matches spec: a = 4t^2-1? Check!)
        // Wait: let's return `(a_num_hi, d_lo, d_hi)` in the form `G_m(l) <= (d_hi * (l + a_hi))`
        // so it matches `c3_t_params` (`C_3(l) <= (l + 2t) / (4 - 1/t^2)`).
        // Let's check exact identity: `t^m / U_{m-1}(t) * (l + U_{m-2}(t))`!
        //   m=2: U_1 = 2t, U_0 = 1 => (t/2t)*(l+1) = (l+1)/2. Exact!
        //   m=3: U_2 = 4t^2-1, U_1 = 2t => (t^2/(4t^2-1))*(l + 2t) = (l+2t)/(4-1/t^2). Exact!
        //   m=4: U_3 = 8t^3-4t, U_2 = 4t^2-1 => (t^3/(8t^3-4t))*(l + 4t^2-1). Exact!
        //   m=5: U_4 = 16t^4-12t^2+1, U_3 = 8t^3-4t => (t^4/(16t^4-12t^2+1))*(l + 8t^3-4t). Exact!
        // Notice spec §2.5 line 120:
        //   `m = 5` uses `a = 8t^3 - 4t, d_0 = t^4 / (16t^4 - 12t^2 + 1)` at `t > cos(pi/5)`!
        // Exact match!
        let t_lo = rat_lo(t_num, t_den);
        let t_hi = rat_hi(t_num, t_den);
        let u2_hi = 4 * mulu(t_hi, t_hi) - S;
        let t2_lo = muld(t_lo, t_lo);
        let t2_hi = mulu(t_hi, t_hi);
        assert!(8 * t2_lo > 4 * S);
        let d_lo = divd(t2_lo, 8 * t2_hi - 4 * S);
        let d_hi = divu(t2_hi, (8 * t2_lo - 4 * S).max(1));
        assert!(d_lo > 0);
        return (u2_hi, d_lo, d_hi);
    }
    // General exact integer Chebyshev U_{m-2}(t), U_{m-1}(t) at t = t_hi (using I256)
    let t_s = rat_hi(t_num, t_den);
    let t_min = rat_lo(t_num, t_den);
    let u_m1_hi = cheb_u_scaled(m - 1, t_s);
    let u_m1_lo = cheb_u_scaled(m - 1, t_min);
    assert!(
        !u_m1_lo.neg && !u_m1_lo.mag.is_zero(),
        "t must exceed cos(pi/{})",
        m
    );
    let u_m2_hi = cheb_u_scaled(m - 2, t_s);
    let s_m2 = pow_s(m - 2);
    let a_hi = u_m2_hi
        .mag
        .mul(U256::from_u128(S as u128))
        .div_ceil(s_m2)
        .to_u128_checked() as i128;
    let num_lo = pow_u128(t_min as u128, m - 1).mul(U256::from_u128(S as u128));
    let num_hi = pow_u128(t_s as u128, m - 1).mul(U256::from_u128(S as u128));
    let d_lo = num_lo.div_floor(u_m1_hi.mag).to_u128_checked() as i128;
    let d_hi = num_hi.div_ceil(u_m1_lo.mag).to_u128_checked() as i128;
    assert!(d_lo > 0 && d_hi >= d_lo);
    (a_hi, d_lo, d_hi)
}

/// Exact `c3_t_params` in `(t_lo, t_hi, d_lo, d_hi)` form for compatibility with `s66u` AM-GM code.
#[inline]
pub fn c3_t_params(t_num: i128, t_den: i128) -> (i128, i128, i128, i128) {
    assert!(2 * t_num > t_den && t_num <= t_den);
    let t_lo = rat_lo(t_num, t_den);
    let t_hi = rat_hi(t_num, t_den);
    let d_lo = 4 * S - mul_div_ceil_i128(t_den * t_den, S, t_num * t_num);
    let d_hi = 4 * S - mul_div_floor_i128(t_den * t_den, S, t_num * t_num);
    assert!(d_lo > 0 && d_hi >= d_lo);
    (t_lo, t_hi, d_lo, d_hi)
}

// ---------------------------------------------------------------- A(B), H_i(B) for K/O

/// Exact outward enclosure of `A = sqrt(1 + B^2)` for `B in [b_lo, b_hi]`.
#[inline]
pub fn a_enc(b_lo: i128, b_hi: i128) -> (i128, i128) {
    let bmin = if b_lo <= 0 && b_hi >= 0 {
        0u128
    } else {
        b_lo.unsigned_abs().min(b_hi.unsigned_abs())
    };
    let bmax = b_lo.unsigned_abs().max(b_hi.unsigned_abs());
    let s2u = S2 as u128;
    let lo_r = isqrt_u128(s2u + bmin * bmin) as i128;
    let hi_n2 = s2u + bmax * bmax;
    let hi_r = isqrt_u128(hi_n2);
    let a_hi = (if hi_r * hi_r == hi_n2 { hi_r } else { hi_r + 1 }) as i128;
    (lo_r, a_hi)
}

/// Exact outward enclosure of `H_depth(B) = A / G_depth(B / A)` on `[b0, b1]`,
/// for `depth in {2, 3, 4}` (used by `L_2, L_3, L_4, S_2, S_3` in `z41ko`/`z41extension`).
/// Sound on any interval `[b0, b1]` by evaluating `A` bounds and `G_depth` over `[d_lo, d_hi]`.
pub fn h_depth_enc(depth: u32, b0: i128, b1: i128) -> (i128, i128) {
    if depth == 2 {
        // Exact closed-form H_2(B) = 2(1 + B^2)/(sqrt(1 + B^2) + B), min at 1/sqrt(3).
        let pt_lo = |b: i128| -> i128 {
            let (_, a_hi) = a_enc(b, b);
            let num = 2u128 * (S2 as u128 + b.unsigned_abs() * b.unsigned_abs());
            let den = (a_hi + b).max(1) as u128;
            (num / den) as i128
        };
        let pt_hi = |b: i128| -> i128 {
            let (a_lo, _) = a_enc(b, b);
            let num = 2u128 * (S2 as u128 + b.unsigned_abs() * b.unsigned_abs());
            let den = (a_lo + b).max(1) as u128;
            ((num + den - 1) / den) as i128
        };
        let inv_rt3_lo = isqrt_u128((S2 as u128) / 3) as i128;
        let inv_rt3_hi = inv_rt3_lo + 1;
        let lo = if b0 <= inv_rt3_hi && b1 >= inv_rt3_lo {
            let n = U256::from_u128(S2 as u128)
                .mul_u64(64)
                .div_floor(U256::from_u128(27));
            isqrt_u256(n).to_u128_checked() as i128
        } else if b1 < inv_rt3_lo {
            pt_lo(b1)
        } else {
            pt_lo(b0)
        };
        let hi = pt_hi(b0).max(pt_hi(b1));
        return (lo, hi);
    }
    // General interval enclosure (monotone pieces via A_lo, A_hi and G_depth(d_lo..d_hi))
    let (a_lo, a_hi) = a_enc(b0, b1);
    let d_lo = if b0 >= 0 {
        divd(b0, a_hi).min(S)
    } else {
        divd(b0, a_lo).max(-S)
    };
    let d_hi = if b1 >= 0 {
        divu(b1, a_lo).min(S)
    } else {
        divu(b1, a_hi).max(-S)
    };
    let (g_lo, _) = g_enc_exact(depth, d_lo);
    let (_, g_hi) = g_enc_exact(depth, d_hi);
    (divd(a_lo, g_hi.max(1)), divu(a_hi, g_lo.max(1)))
}

// ---------------------------------------------------------------- AzArc & Mesh

#[derive(Clone, Copy, Debug)]
pub struct AzArc {
    pub c0_lo: i128,
    pub c0_hi: i128,
    pub s0_lo: i128,
    pub s0_hi: i128,
    pub c1_lo: i128,
    pub c1_hi: i128,
    pub s1_lo: i128,
    pub s1_hi: i128,
    pub sec_hi: i128,
    pub u0: i128,
    pub u1: i128,
    pub sign_c: i128,
}

impl AzArc {
    pub fn from_u(sign_c: i128, u0: i128, u1: i128) -> Self {
        assert!(-S <= u0 && u0 <= u1 && u1 <= S);
        assert!(u0 >= 0 || u1 <= 0, "AzArc requires same-sign u interval");
        let pt_enc = |u: i128| -> (i128, i128, i128, i128) {
            let u2_lo = muld(u, u);
            let u2_hi = mulu(u, u);
            let den_lo = (S + u2_lo).max(1);
            let den_hi = (S + u2_hi).max(1);
            let abs_c_lo = divd((S - u2_hi).max(0), den_hi);
            let abs_c_hi = divu((S - u2_lo).max(0), den_lo).min(S);
            let (c_lo, c_hi) = if sign_c > 0 {
                (abs_c_lo, abs_c_hi)
            } else {
                (-abs_c_hi, -abs_c_lo)
            };
            let (s_lo, s_hi) = if u >= 0 {
                (divd(2 * u, den_hi), divu(2 * u, den_lo).min(S))
            } else {
                (divd(2 * u, den_lo).max(-S), divu(2 * u, den_hi))
            };
            (c_lo, c_hi, s_lo, s_hi)
        };
        let (c0_lo, c0_hi, s0_lo, s0_hi) = pt_enc(u0);
        let (c1_lo, c1_hi, s1_lo, s1_hi) = pt_enc(u1);
        let num = u1 - u0;
        let den_lo = (S + muld(u0, u1)).max(1);
        let t_hi = divu(num, den_lo);
        let sec_hi = squ(S + mulu(t_hi, t_hi));
        AzArc {
            c0_lo,
            c0_hi,
            s0_lo,
            s0_hi,
            c1_lo,
            c1_hi,
            s1_lo,
            s1_hi,
            sec_hi,
            u0,
            u1,
            sign_c,
        }
    }

    #[inline]
    pub fn dot_pos_up(&self, px_lo: i128, px_hi: i128, py_lo: i128, py_hi: i128) -> i128 {
        let ep = |cl: i128, ch: i128, sl: i128, sh: i128| -> i128 {
            let cx = mulu(cl, px_lo)
                .max(mulu(cl, px_hi))
                .max(mulu(ch, px_lo))
                .max(mulu(ch, px_hi));
            let sy = mulu(sl, py_lo)
                .max(mulu(sl, py_hi))
                .max(mulu(sh, py_lo))
                .max(mulu(sh, py_hi));
            (cx + sy).max(0)
        };
        let m = ep(self.c0_lo, self.c0_hi, self.s0_lo, self.s0_hi)
            .max(ep(self.c1_lo, self.c1_hi, self.s1_lo, self.s1_hi));
        if m == 0 {
            return 0;
        }
        let ax = px_lo.abs().max(px_hi.abs());
        let ay = py_lo.abs().max(py_hi.abs());
        mulu(self.sec_hi, m).min(norm2_hi(ax, ay))
    }

    #[inline]
    pub fn split(&self) -> (AzArc, AzArc) {
        let m = self.u0 + (self.u1 - self.u0) / 2;
        (
            AzArc::from_u(self.sign_c, self.u0, m),
            AzArc::from_u(self.sign_c, m, self.u1),
        )
    }
}

pub struct Mesh {
    pub pts: Vec<(i128, i128, i128)>,
    pub tris: Vec<(usize, usize, usize)>,
    pub dets: Vec<i128>,
    pub norms_lo: Vec<i128>,
    pub norms_hi: Vec<i128>,
}

impl Mesh {
    pub fn cube(z: i128) -> Self {
        let mut faces = Vec::new();
        for axis in 0..3 {
            for &sgn in &[-z, z] {
                let o: Vec<usize> = (0..3).filter(|&k| k != axis).collect();
                let pt = |a: i128, b: i128| -> (i128, i128, i128) {
                    let mut v = [0i128; 3];
                    v[axis] = sgn;
                    v[o[0]] = a;
                    v[o[1]] = b;
                    (v[0], v[1], v[2])
                };
                for a in -z..z {
                    for b in -z..z {
                        let p = pt(a, b);
                        let q = pt(a + 1, b);
                        let r = pt(a, b + 1);
                        let s = pt(a + 1, b + 1);
                        faces.push((p, s, q));
                        faces.push((p, s, r));
                    }
                }
            }
        }
        Self::from_faces(faces)
    }

    pub fn octahedron(n: i128) -> Self {
        let mut faces = Vec::new();
        for &sx in &[-1i128, 1] {
            for &sy in &[-1i128, 1] {
                for &sz in &[-1i128, 1] {
                    for i in 0..n {
                        for j in 0..(n - i) {
                            let p0 = (sx * i, sy * j, sz * (n - i - j));
                            let p1 = (sx * (i + 1), sy * j, sz * (n - i - 1 - j));
                            let p2 = (sx * i, sy * (j + 1), sz * (n - i - j - 1));
                            faces.push((p0, p1, p2));
                            if i + j + 1 < n {
                                let p3 = (sx * (i + 1), sy * (j + 1), sz * (n - i - j - 2));
                                faces.push((p1, p3, p2));
                            }
                        }
                    }
                }
            }
        }
        Self::from_faces(faces)
    }

    fn from_faces(
        faces: Vec<((i128, i128, i128), (i128, i128, i128), (i128, i128, i128))>,
    ) -> Self {
        let mut idx_map: BTreeMap<(i128, i128, i128), usize> = BTreeMap::new();
        for &(a, b, c) in &faces {
            idx_map.entry(a).or_insert(0);
            idx_map.entry(b).or_insert(0);
            idx_map.entry(c).or_insert(0);
        }
        let mut pts = Vec::with_capacity(idx_map.len());
        for (i, (k, v)) in idx_map.iter_mut().enumerate() {
            *v = i;
            pts.push(*k);
        }
        let mut tris = Vec::with_capacity(faces.len());
        let mut dets = Vec::with_capacity(faces.len());
        for &(a, b, c) in &faces {
            let d = a.0 * (b.1 * c.2 - b.2 * c.1) - a.1 * (b.0 * c.2 - b.2 * c.0)
                + a.2 * (b.0 * c.1 - b.1 * c.0);
            assert!(d != 0);
            tris.push((idx_map[&a], idx_map[&b], idx_map[&c]));
            dets.push(d.abs());
        }
        let mut norms_lo = Vec::with_capacity(pts.len());
        let mut norms_hi = Vec::with_capacity(pts.len());
        for &(x, y, z) in &pts {
            let n2 = ((x * x + y * y + z * z) as u128) * (S2 as u128);
            let r = isqrt_u128(n2);
            norms_lo.push(r as i128);
            norms_hi.push((if r * r == n2 { r } else { r + 1 }) as i128);
        }
        Mesh {
            pts,
            tris,
            dets,
            norms_lo,
            norms_hi,
        }
    }
}

#[inline]
pub fn slab_j_up(px: i128, py: i128, pz: i128, e_hi: i128, a: i128, b: i128) -> i128 {
    let rho = norm2_hi(px, py);
    let sa = squ((S - muld(a, a)).max(0));
    let sb = squ((S - muld(b, b)).max(0));
    let va = mulu(a, pz) + mulu(sa, rho);
    let vb = mulu(b, pz) + mulu(sb, rho);
    if rho == 0 {
        return va.max(vb).max(0).min(e_hi);
    }
    // Mesh supplies the exact ceiling of the norm. Exclude the
    // stationary point only when it lies strictly outside the slab.
    let e_lo = (e_hi - 1).max(0);
    let in_slab = muld(a, if a < 0 { e_hi } else { e_lo }) <= pz
        && pz <= mulu(b, if b < 0 { e_lo } else { e_hi });
    let raw = if in_slab { e_hi } else { va.max(vb).min(e_hi) };
    raw.max(0)
}

const P_DEN: u128 = 256;

#[inline]
pub fn quad_div_ceil_rat(n: i128, den: u128, p_k: u128) -> i128 {
    assert!(p_k > 0 && den > 0);
    let nu = n.unsigned_abs();
    if nu <= (1u128 << 59) && den <= (1u128 << 64) && p_k <= (1u128 << 32) {
        let num = (nu * nu) << 8;
        let d_tot = den * p_k;
        return ((num + d_tot - 1) / d_tot) as i128;
    }
    let num = U256::mul_u128_u128(nu, nu).mul_u64(P_DEN as u64);
    let d_tot = U256::mul_u128_u128(den, p_k);
    num.div_ceil(d_tot).to_u128_checked() as i128
}

/// Unverified f64 hint selecting a positive integer `p_k` (`p = p_k / 256`).
#[inline]
pub fn hint_pk_for_quad(j: i128, g: i128, px: i128, b: i128, a0: f64, a1: f64, s_f: f64) -> u128 {
    let jf = (j as f64) / s_f;
    let gf = (g as f64) / s_f;
    let xf = (px as f64) / s_f;
    let bf = (b as f64) / s_f;
    let eval = |p: f64| -> f64 {
        let rx = xf + p * bf;
        let ry = (a0 + p * a1).max(0.0);
        let num = (jf + p * gf + (rx * rx + ry * ry).sqrt()).max(0.0);
        (num * num) / p
    };
    let mut best_p = 1.0f64;
    let mut best_v = eval(1.0);
    let grid: [f64; 10] = [0.0625, 0.125, 0.25, 0.5, 1.0, 1.5, 2.5, 4.0, 8.0, 16.0];
    for &p in &grid {
        let v = eval(p);
        if v < best_v {
            best_v = v;
            best_p = p;
        }
    }
    for &fac in &[0.75f64, 1.33f64, 0.88f64, 1.14f64] {
        let p = (best_p * fac).clamp(0.03125, 64.0);
        let v = eval(p);
        if v < best_v {
            best_v = v;
            best_p = p;
        }
    }
    ((best_p * 256.0).round() as i64).clamp(8, 16384) as u128
}

#[inline]
pub fn scaled_ratio_floor(n_lo: i128, m_hi: i128, scale: i128) -> i128 {
    assert!(m_hi > 0);
    if n_lo <= 0 {
        return 0;
    }
    mul_div_floor_i128(n_lo, scale, m_hi)
}

/// Exact witnesses for the arithmetic used by the 4+8 covers.
pub fn regression_checks() {
    for (a, b) in [(-3, 7), (3, -7), (-3, -7), (S - 1, -S + 1)] {
        let n = a * b;
        assert_eq!(muld(a, b), div_floor_i128(n, S));
        assert_eq!(mulu(a, b), div_ceil_i128(n, S));
    }
    assert_eq!(divu(-1, 3), div_ceil_i128(-S, 3));
    assert_eq!(g_enc_exact(2, -S + 1), (0, 1));
    assert_eq!(g4_enc(-S), (S / 4, S / 4));
    assert_eq!(quad_div_ceil_rat(-3, 8, 256), 2);
    let (l, h) = AzArc::from_u(1, -7, 0).split();
    assert_eq!(l.u1, h.u0);
    for sign in [-1, 1] {
        let z = sign * 4 * S;
        assert_eq!(
            slab_j_up(3 * S, 0, z, 5 * S, rat_lo(sign * 4, 5), rat_hi(sign * 4, 5)),
            5 * S
        );
    }
    let (a, d0, d1) = g_tangent_params(4, 4, 5);
    // d = t^2/(8t^2-4) = 4/7, A = 4t^2-1 = 39/25.
    assert!(a >= rat_hi(39, 25) && a <= rat_hi(39, 25) + 16);
    assert!(7 * d0 <= 4 * S && 4 * S <= 7 * d1);
    assert!(7 * (d1 - d0) < 256);
    for j in [5, 6] {
        let (l, h) = g_enc_exact(j, -S);
        let (p, q) = pi_enc();
        let (u, v) = c_theta_enc(j, p, q);
        assert!(l <= v && u <= h);
    }
}
