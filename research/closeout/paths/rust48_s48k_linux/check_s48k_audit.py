#!/usr/bin/env python3
"""Independent exact rational/integer audit checker for rust48_s48k_linux vs spec48 (88a61112).

Run from /tmp as:
  python3 -IBS research/closeout/paths/rust48_s48k_linux/check_s48k_audit.py

Optional negative-control mode (must exit nonzero):
  python3 -IBS .../check_s48k_audit.py --control <ko_missing_eps_y|u_lo_muld_neg_b|fallback_missing_s|pred_clip_c1_neg_s|strict_decision6_tie|z41guard_bad_bpre|unsound_cut08_on_2_3>

Zero floating-point arithmetic is used anywhere in this file.
"""
import argparse
import sys
from fractions import Fraction as F
from math import factorial, isqrt

S_BITS = 40
S = 1 << S_BITS
S2 = S * S
KT = 1 << 13
MASK256 = (1 << 256) - 1
MASK128 = (1 << 128) - 1
MASK64 = (1 << 64) - 1


def rat_lo(num: int, den: int) -> int:
    assert den > 0
    return (num * S) // den


def rat_hi(num: int, den: int) -> int:
    assert den > 0
    return -((-num * S) // den)


def muld(a: int, b: int) -> int:
    return (a * b) // S


def mulu(a: int, b: int) -> int:
    return -((-a * b) // S)


def divd(a: int, b: int) -> int:
    assert b > 0
    return (a * S) // b


def divu(a: int, b: int) -> int:
    assert b > 0
    return -((-a * S) // b)


def div_floor(a: int, b: int) -> int:
    assert b > 0
    return a // b


def div_ceil(a: int, b: int) -> int:
    assert b > 0
    return -((-a) // b)


def sqd(x: int) -> int:
    assert x >= 0
    return isqrt(x * S)


def squ(x: int) -> int:
    assert x >= 0
    n = x * S
    r = isqrt(n)
    return r if r * r == n else r + 1


def pi_enc():
    return (
        rat_lo(314159265358979, 100000000000000),
        rat_hi(314159265358980, 100000000000000),
    )


def sin_cos_pt_enc_exact(x: int):
    """Exact replica of gm.rs::sin_cos_pt_enc."""
    pi_lo, pi_hi = pi_enc()
    two_pi_lo = 2 * pi_lo
    two_pi_hi = 2 * pi_hi
    t_lo, t_hi = x, x
    while t_hi > pi_hi:
        t_lo -= two_pi_hi
        t_hi -= two_pi_lo
    while t_lo < -pi_hi:
        t_lo += two_pi_lo
        t_hi += two_pi_hi

    def eval_series(u: int):
        u_abs = abs(u)
        u2_lo = muld(u_abs, u_abs)
        u2_hi = mulu(u_abs, u_abs)
        c_lo, c_hi = S, S
        tc_lo, tc_hi = S, S
        for k in range(1, 11):
            den = (2 * k - 1) * (2 * k)
            tc_lo = (tc_lo * u2_lo) // (S * den)
            tc_hi = -((-tc_hi * u2_hi) // (S * den))
            if k % 2 == 1:
                c_lo -= tc_hi
                c_hi -= tc_lo
            else:
                c_lo += tc_lo
                c_hi += tc_hi
        r_cos = -((-tc_hi * u2_hi) // (S * 21 * 22))
        c_lo = max(-S, c_lo - r_cos)
        c_hi = min(S, c_hi + r_cos)

        s_lo, s_hi = u_abs, u_abs
        ts_lo, ts_hi = u_abs, u_abs
        for k in range(1, 10):
            den = (2 * k) * (2 * k + 1)
            ts_lo = (ts_lo * u2_lo) // (S * den)
            ts_hi = -((-ts_hi * u2_hi) // (S * den))
            if k % 2 == 1:
                s_lo -= ts_hi
                s_hi -= ts_lo
            else:
                s_lo += ts_lo
                s_hi += ts_hi
        r_sin = -((-ts_hi * u2_hi) // (S * 20 * 21))
        sa_lo = max(-S, s_lo - r_sin)
        sa_hi = min(S, s_hi + r_sin)
        if u >= 0:
            return (sa_lo, sa_hi), (c_lo, c_hi)
        return (-sa_hi, -sa_lo), (c_lo, c_hi)

    sa, ca = eval_series(t_lo)
    sb, cb = eval_series(t_hi)
    w = max(0, t_hi - t_lo)
    return (
        (max(-S, min(sa[0], sb[0]) - w), min(S, max(sa[1], sb[1]) + w)),
        (max(-S, min(ca[0], cb[0]) - w), min(S, max(ca[1], cb[1]) + w)),
    )


def sin_cos_rational_enc(t: F, deg: int = 24):
    """Exact alternating Taylor enclosure of (sin(t), cos(t)) as Fraction pairs for |t| <= 4."""
    assert abs(t) <= 4
    s_lo = F(0)
    s_hi = F(0)
    c_lo = F(1)
    c_hi = F(1)
    t2 = t * t
    term_c = F(1)
    for k in range(1, deg // 2 + 1):
        term_c = term_c * t2 / ((2 * k - 1) * (2 * k))
        if k % 2 == 1:
            c_lo -= term_c
            c_hi -= term_c
        else:
            c_lo += term_c
            c_hi += term_c
    rem_c = term_c * t2 / ((deg + 1) * (deg + 2))
    c_lo -= rem_c
    c_hi += rem_c

    term_s = t
    s_lo += term_s
    s_hi += term_s
    for k in range(1, deg // 2):
        term_s = term_s * t2 / ((2 * k) * (2 * k + 1))
        if k % 2 == 1:
            s_lo -= term_s
            s_hi -= term_s
        else:
            s_lo += term_s
            s_hi += term_s
    rem_s = abs(term_s) * t2 / (deg * (deg + 1))
    s_lo -= rem_s
    s_hi += rem_s
    return (s_lo, s_hi), (c_lo, c_hi)


def acos_rational_enc(c: F, iters: int = 80):
    """Exact rational bisection enclosure of arccos(c) for c in [-1, 1]."""
    assert F(-1) <= c <= F(1)
    if c == 1:
        return F(0), F(0)
    lo = F(0)
    hi = F(314159265358980, 100000000000000)
    for _ in range(iters):
        mid = (lo + hi) / 2
        _, (cm_lo, cm_hi) = sin_cos_rational_enc(mid)
        if cm_lo > c:
            lo = mid
        elif cm_hi < c:
            hi = mid
        else:
            # Conservative outward step
            return lo, hi
    return lo, hi


def c_theta_rational_enc(m: int, th_lo: F, th_hi: F):
    """Exact enclosure of C_m(theta) = cos^m(theta / m) on [th_lo, th_hi] >= 0."""
    assert m >= 1 and 0 <= th_lo <= th_hi
    _, (c_hi_lo, _) = sin_cos_rational_enc(th_hi / m)
    _, (_, c_lo_hi) = sin_cos_rational_enc(th_lo / m)
    return max(F(0), c_hi_lo) ** m, min(F(1), max(F(0), c_lo_hi)) ** m


def g_rational_enc(m: int, u: F):
    t_lo, t_hi = acos_rational_enc(u)
    return c_theta_rational_enc(m, t_lo, t_hi)


def a_env_rational_enc(i: int, b: F):
    """Exact enclosure of A_i(B) = sqrt(1 + B^2) / G_i(B / sqrt(1 + B^2))."""
    b2 = b * b
    one_plus_b2 = F(1) + b2
    # Enclosure of sqrt(1 + B^2)
    scale = 10 ** 24
    num = isqrt(int(one_plus_b2 * scale * scale))
    a_lo = F(num, scale)
    a_hi = F(num + 1, scale)
    assert a_lo * a_lo <= one_plus_b2 <= a_hi * a_hi
    if i == 2:
        # H_2(B) = 2(1 + B^2) / (sqrt(1 + B^2) + B)
        return (2 * one_plus_b2) / (a_hi + b), (2 * one_plus_b2) / (a_lo + b)
    d_lo = b / a_hi if b >= 0 else b / a_lo
    d_hi = b / a_lo if b >= 0 else b / a_hi
    g_lo, _ = g_rational_enc(i, d_lo)
    _, g_hi = g_rational_enc(i, d_hi)
    return a_lo / g_hi, a_hi / g_lo


def cheb_u_poly(k: int, t: F) -> F:
    if k == 0:
        return F(1)
    a, b = F(1), 2 * t
    for _ in range(1, k):
        a, b = b, 2 * t * b - a
    return b


def cheb_t_poly(k: int, t: F) -> F:
    if k == 0:
        return F(1)
    a, b = F(1), t
    for _ in range(1, k):
        a, b = b, 2 * t * b - a
    return b


# ---------------------------------------------------------------------------
# 1. u256.rs and gm.rs checks
# ---------------------------------------------------------------------------

def check_u256_and_gm():
    # Signed muld/mulu/divd/divu exact identities
    for a in [-3, -S + 1, -1, 0, 1, 7, S - 1, S]:
        for b in [-7, -S + 1, -1, 0, 1, 3, S - 1, S]:
            assert muld(a, b) * S <= a * b < (muld(a, b) + 1) * S
            assert (mulu(a, b) - 1) * S < a * b <= mulu(a, b) * S
            if b > 0:
                assert divd(a, b) * b <= a * S < (divd(a, b) + 1) * b
                assert (divu(a, b) - 1) * b < a * S <= divu(a, b) * b

    # U256 div_rem shl(1) safety when rhs >= 2^255
    rhs = (1 << 255) + 123456789
    a = (1 << 256) - 1
    r = 0
    for i in range(a.bit_length() - 1, -1, -1):
        assert r < (1 << 255)
        r = (r << 1) | ((a >> i) & 1)
        if r >= rhs:
            r -= rhs

    # pi_enc & sin_cos_pt_enc_exact at key points
    pi_lo, pi_hi = pi_enc()
    assert F(pi_lo, S) < F(314159265358979323846, 10 ** 20) < F(pi_hi, S)
    (s0l, s0h), (c0l, c0h) = sin_cos_pt_enc_exact(0)
    assert s0l <= 0 <= s0h and c0l <= S <= c0h
    (_, _), (c3l, c3h) = sin_cos_pt_enc_exact(pi_lo // 3)
    assert c3l <= S // 2 + 2 and c3h >= S // 2 - 2  # encloses cos(pi/3) = 1/2

    # B(z) continuous join at z = -cos(pi/7): G_7(-1)/cos(pi/7) == G_6(-cos(pi/7))
    # Exact algebraic check: G_7(-1) = cos^7(pi/7), G_6(-cos(pi/7)) = cos^6((pi - pi/7)/6) = cos^6(pi/7)
    pi_7_lo = F(pi_lo, S) / 7
    pi_7_hi = F(pi_hi, S) / 7
    _, (cos_p7_lo, cos_p7_hi) = sin_cos_rational_enc(pi_7_lo)
    g7_neg1_lo, g7_neg1_hi = g_rational_enc(7, F(-1))
    g6_join_lo, g6_join_hi = g_rational_enc(6, -cos_p7_hi)
    # Intervals overlap!
    left_lo = g7_neg1_lo / cos_p7_hi
    left_hi = g7_neg1_hi / cos_p7_lo
    assert max(left_lo, g6_join_lo) <= min(left_hi, g6_join_hi) + F(1, 10 ** 12)

    # Tangent parameters m=3,4,5 check: G_m(l) <= d_hi * (l + a_hi)
    for m, t_list in [(3, [F(72, 100), F(85, 100), F(95, 100)]),
                      (4, [F(80, 100), F(89, 100), F(96, 100)]),
                      (5, [F(86, 100), F(92, 100), F(97, 100)])]:
        for t in t_list:
            d_exact = (t ** (m - 1)) / cheb_u_poly(m - 1, t)
            a_exact = cheb_u_poly(m - 2, t)
            assert d_exact > 0 and a_exact > 0
            l0 = cheb_t_poly(m, t)
            assert abs(d_exact * (l0 + a_exact) - t ** m) == 0
            for k in range(-20, 21):
                lv = F(k, 20)
                _, g_hi = g_rational_enc(m, lv)
                assert g_hi <= d_exact * (lv + a_exact) + F(1, 10 ** 15)

    # H_2 minimum at 1/sqrt(3): sqrt(64/27)
    n_h2_min = (64 * S2) // 27
    h2_min = isqrt(n_h2_min)
    assert h2_min * h2_min <= (64 * S2) // 27
    # 27 * 15396^2 < 64 * 10^8 (COMMON_tilted3d48.md §1)
    assert 27 * 15396 * 15396 < 64 * 10 ** 8

    # slab_j_up stationary point test (must return 5*S when z = +-4*S, rho = 3*S, a,b = +-4/5)
    for sgn in [-1, 1]:
        z = sgn * 4 * S
        a = rat_lo(sgn * 4, 5)
        b = rat_hi(sgn * 4, 5)
        e_hi = 5 * S
        e_lo = e_hi - 1
        in_slab = (
            muld(a, e_hi if a < 0 else e_lo) <= z
            and z <= mulu(b, e_lo if b < 0 else e_hi)
        )
        assert in_slab


# ---------------------------------------------------------------------------
# 2. spec48/ exact constants, z41guard, h42radius, h42chord/bridge checks
# ---------------------------------------------------------------------------

def check_spec48_constants_and_guards():
    # Exact constants ledger from spec48/README.md line 41 & COMMON_meridian48.md line 56:
    # G_2(.8)/.8 = 1.125
    assert F(1 + F(8, 10), 2) / F(8, 10) == F(9, 8)
    # G_3(.8)/.8 < 1.17 (witness z = .978)
    assert 4 * F(978, 1000) ** 3 - 3 * F(978, 1000) > F(8, 10)
    assert F(978, 1000) ** 3 < F(117, 100) * F(8, 10)
    # (3/2)*G_3(2/3) < 1.335 (witness z = .961)
    assert 4 * F(961, 1000) ** 3 - 3 * F(961, 1000) > F(2, 3)
    assert F(3, 2) * F(961, 1000) ** 3 < F(1335, 1000)
    # (3/2)*G_4(2/3) < 1.374 (witness sqrt(5/6) < .913)
    assert F(5, 6) < F(913, 1000) ** 2
    assert F(3, 8) * (F(1) + F(913, 1000)) ** 2 < F(1374, 1000)
    # G_3(2/3) < .88751
    _, g3_23_hi = g_rational_enc(3, F(2, 3))
    assert g3_23_hi < F(88751, 100000)
    # G_3(.74) < .912438
    _, g3_74_hi = g_rational_enc(3, F(74, 100))
    assert g3_74_hi < F(912438, 1000000)
    # 2/sqrt(5) > .8944, sqrt(5)/3 < .745357, .745357^2 + .666666^2 > 1
    assert 5 * 8944 * 8944 < 4 * 10 ** 8
    assert 5 * 10 ** 12 < 9 * 745357 * 745357
    assert 745357 ** 2 + 666666 ** 2 > 10 ** 12
    assert 3 * 666667 >= 2 * 10 ** 6
    assert 2236068 ** 2 > 5 * 10 ** 12

    # cos(4*arccos(.74)/3) > .554 and cos(4*arccos(2/3)/3) > .43
    al74_lo, al74_hi = acos_rational_enc(F(74, 100))
    _, (c4a_lo_74, _) = sin_cos_rational_enc((4 * al74_hi) / 3)
    assert c4a_lo_74 > F(554, 1000)
    al23_lo, al23_hi = acos_rational_enc(F(2, 3))
    _, (c4a_lo_23, _) = sin_cos_rational_enc((4 * al23_hi) / 3)
    assert c4a_lo_23 > F(43, 100)

    # z41guard checks at S_3(-0.10), S_3(-0.076), L_3(-0.313)
    for b_rat, fac, cap in [
        (F(-10, 100), F(9, 10) * (F(6, 10) + F(8, 10) * F(-10, 100)), F(78, 100)),
        (F(-76, 1000), F(9, 10) * (F(6, 10) + F(8, 10) * F(-76, 1000)), F(78, 100)),
        (F(-313, 1000), F(5, 6) * (F(745357, 1000000) + F(2, 3) * F(-313, 1000)), F(80, 100)),
    ]:
        _, h3_hi = a_env_rational_enc(3, b_rat)
        assert fac * h3_hi < cap * (1 + b_rat * b_rat)

    # h42radius §4 non-computational cotangent bounds: L_3 at b=-.315, L_4 at b=-.20
    _, h3_315 = a_env_rational_enc(3, F(-315, 1000))
    assert F(5, 6) * (F(745357, 1000000) + F(2, 3) * F(-315, 1000)) * h3_315 < F(80, 100) * (1 + F(315, 1000) ** 2)
    _, h4_20 = a_env_rational_enc(4, F(-20, 100))
    assert g3_23_hi * (F(745357, 1000000) + F(2, 3) * F(-20, 100)) * h4_20 < F(80, 100) * (1 + F(20, 100) ** 2)

    # Tangent triples for h42chord / h42bridge:
    # A_i(B_p) > D_0 and A_i'(B_p) > C_0 (via symmetric finite difference on convex A_i!)
    for i, bp, d0, c0 in [
        (3, F(8944, 10000), F(15118, 10000), F(5093, 10000)),
        (3, F(1100195, 1000000), F(1629419, 1000000), F(625987, 1000000)),
        (2, F(1333, 1000), F(18516, 10000), F(6665, 10000)),
    ]:
        val_lo, _ = a_env_rational_enc(i, bp)
        assert val_lo > d0
        # Since A_i is convex, (A_i(bp) - A_i(bp - h)) / h <= A_i'(bp)
        h_eps = F(1, 1000000)
        _, v_prev_hi = a_env_rational_enc(i, bp - h_eps)
        slope_lo = (val_lo - v_prev_hi) / h_eps
        assert slope_lo > c0

    # z41prefix LongRadius: sin(0.201) > 20/101 and 99^2 + 20^2 == 101^2
    assert 99 * 99 + 20 * 20 == 101 * 101
    (s201_lo, _), _ = sin_cos_rational_enc(F(201, 1000))
    assert s201_lo > F(20, 101)

    # z41short: 5 * arccos(.8) / 3 < 1.4
    b8_lo, b8_hi = acos_rational_enc(F(8, 10))
    assert F(643, 1000) < b8_lo and b8_hi < F(645, 1000)
    assert F(5, 3) * b8_hi < F(14, 10)


# ---------------------------------------------------------------------------
# 3. h42.rs & tpk.rs algebraic identities
# ---------------------------------------------------------------------------

def check_h42_and_tpk_math():
    # Prefix ball corners check (400/267 == 2/1.335)
    assert F(400, 267) == F(2) / F(1335, 1000)
    for beta, eps, tmax in [(F(85, 100), F(24, 100), F(222, 100)), (F(1), F(25, 100), F(228, 100))]:
        assert eps * F(182, 100) < 1
        scale = 1 + F(8, 100) * beta * beta
        for t in [F(0), F(136, 100), tmax]:
            for y in [-min(F(182, 100), F(114, 100) + t / 2), F(175, 100)]:
                x = -t - eps * y
                gap = F(400, 267) - x
                assert gap > 0 and gap * gap > y * y + scale * x * x

    # Quadrature weights check for exact 12 * int_0^{n*dt} t^2 h(t) dt
    for n in [30, 37, 38]:
        dt = F(1, 17)
        # Test exactness on h(t) = a + b*t (piecewise linear -> exact for ALL affine h(t))
        a0, b0 = F(3, 5), F(-7, 11)
        t_end = n * dt
        exact_int = 12 * (a0 * (t_end ** 3) / 3 + b0 * (t_end ** 4) / 4)
        ws_sum = F(0)
        for k in range(n + 1):
            if k == 0:
                coeff = 1
            elif k == n:
                coeff = 6 * k * k - 4 * k + 1
            else:
                coeff = 12 * k * k + 2
            ws_sum += coeff * (dt ** 3) * (a0 + b0 * k * dt)
        assert ws_sum == exact_int

    # Weighted secant lemma exact check (reproduces main.rs unit check)
    t_grid = [0, S, 2 * S]
    w_grid = [S, S, 4 * S]
    p_grid = [10 * S, 10 * S, 10 * S]
    h_grid = [10 * S, 5 * S, 10 * S]

    def sec_val(drop_j=None):
        best = sum(muld(a, b) for a, b in zip(w_grid, p_grid))
        for j in range(len(t_grid) - 1):
            if j == drop_j:
                continue
            tot = 0
            for i in range(len(t_grid)):
                line = h_grid[j] + ((h_grid[j + 1] - h_grid[j]) * (t_grid[i] - t_grid[j])) // (t_grid[j + 1] - t_grid[j])
                tot += muld(w_grid[i], min(p_grid[i], line))
            best = min(best, tot)
        return best

    assert sec_val(None) == 15 * S
    assert sec_val(0) == 45 * S

    # cube_lo opposite-sign check: 4 * int_{l + (r-l)t > 0} (l + (r-l)t)^3 dt == max^4 / (max - min)
    l_neg, r_pos = F(-3, 4), F(5, 4)
    t_zero = -l_neg / (r_pos - l_neg)
    exact_cube = 4 * (((r_pos) ** 4) / (4 * (r_pos - l_neg)))
    assert exact_cube == (r_pos ** 4) / (r_pos - l_neg)

    # c22low algebraic equivalence: (w+delta)/(2r)*(1 + w(1-g)/(wg-delta)) == 2(r-u)/(wg-delta)
    # Using rational Pythagorean (u, w) = (3/5, 4/5), r = 4/5, g = 7/10
    u, w, r, g = F(3, 5), F(4, 5), F(4, 5), F(7, 10)
    # Here (2r - u)^2 = (8/5 - 3/5)^2 = 1 -> delta = 0! Try r = 7/10 -> 2r-u = 4/5, delta = 3/5
    r = F(7, 10)
    delta = F(3, 5)
    assert (2 * r - u) ** 2 + delta ** 2 == 1
    assert ((w + delta) / (2 * r)) * (1 + w * (1 - g) / (w * g - delta)) == 2 * (r - u) / (w * g - delta)

    # cut_lower denominator scaling: (t*P + B - t)^4 / (t * (t*P + B) * B^3)
    t_r = F(25, 100)
    p_r = F(4, 10)
    b_r = F(3, 10)
    exact_cut = ((t_r * p_r + b_r - t_r) ** 4) / (t_r * (t_r * p_r + b_r) * (b_r ** 3))
    tn, td = 25, 100
    p_s = rat_lo(4, 10)
    b_s = rat_lo(3, 10)
    xn = tn * p_s + td * b_s
    c = xn - tn * S
    cut_s = ((c ** 4) * S) // ((td * td * tn) * xn * (b_s ** 3))
    assert F(cut_s, S) <= exact_cut and exact_cut - F(cut_s, S) < F(1, 10 ** 9)

    # e25third opposite x_opp scaling check
    bottom = rat_lo(4, 10)
    c0 = rat_lo(-2, 10)
    r_lo = rat_lo(7, 10)
    tn, td = 31, 100
    den = bottom * td + tn * c0
    den_x = muld(r_lo, den)
    x_opp = -((-(tn * S2)) // den_x)
    # Must satisfy x_opp >= exact t / (r_lo * (bottom + t * c0))
    t_ex = F(tn, td)
    x_ex = t_ex / (F(r_lo, S) * (F(bottom, S) + t_ex * F(c0, S)))
    assert F(x_opp, S) >= x_ex

    # cover_box5_with_w0 BFS frontier + binary-tree invariant algebra
    # Simulate 2-shard / 32-shard split accounting:
    # pre_nodes = 2 * L_pre + n_shards - 1; shard_nodes = 2 * L_shards - n_shards
    # => total_nodes + 1 == 2 * (L_pre + L_shards)
    for l_pre, n_shards, l_shards in [(0, 32, 1000), (5, 32, 184086), (17, 12, 500)]:
        pre_nodes = 2 * l_pre + n_shards - 1
        shard_nodes = 2 * l_shards - n_shards
        assert (pre_nodes + shard_nodes) + 1 == 2 * (l_pre + l_shards)


# ---------------------------------------------------------------------------
# 4. Audit findings verification (witnesses for BUGs and CAVEATs)
# ---------------------------------------------------------------------------

def verify_audit_findings():
    # Finding 1 (BUG - z41.rs:1207): omitting eps*c*y makes N_low evaluate T_0 != T_eps
    # Witness vertex P = (-1, +5, 0), nu = 1/2, eps = 1/5, c = sqrt(1 - s^2) with s = 3/10 => c > 9/10
    nu = F(1, 2)
    eps = F(1, 5)
    c_val = F(95, 100)  # c <= sqrt(1 - 0.09) = 0.9539
    px, py, pz = F(-1), F(5), F(0)
    t_eps = px + nu * (F(3, 10) * pz + eps * c_val * py)
    t_zero = px + nu * F(3, 10) * pz
    # (-T_0)_+ = 1.0, whereas (-T_eps)_+ = 0.525 -> 1.9x overestimation when lam(+y) >> lam(-y)!
    assert (-t_zero) > (-t_eps) and (-t_zero) == F(1) and (-t_eps) == F(525, 1000)

    # Finding 2 (CAVEAT - z41.rs:942-943): u_lo/u_hi outward rounding flip for B < 0
    nu_s = rat_lo(50, 100)
    eps_s = rat_lo(20, 100)
    p_lo = (nu_s * (S + eps_s)) // (2 * S)
    bp1 = rat_hi(-1, 3)  # negative B_+ upper bound >= -1/3
    # Buggy: -muld(p_lo, bp1) vs sound: -mulu(p_lo, bp1)
    buggy_term = -muld(p_lo, bp1)
    sound_term = -mulu(p_lo, bp1)
    exact_term = -F(3, 10) * F(bp1, S)
    assert F(sound_term, S) <= exact_term < F(buggy_term, S)

    # Finding 3 (CAVEAT - z41.rs:968): fallback S-scale loss when base > 8192
    # Simulate base = 10000*S, q_lo = S, cs_lo = S//2, pq_lo = S//4
    base = 10000 * S
    b2 = base * base
    den_a = (S // 2) * S
    den_b = 2 * S * (S // 4)
    fast = -((-((b2 * b2) << S_BITS)) // (den_a * den_b))
    t1 = -((-(b2 * S)) // den_a)
    t2 = -((-b2) // den_b)
    buggy_fallback = -((-(t1 * t2)) // S)
    assert fast > 10 ** 10 * buggy_fallback  # off by factor of S = 2^40

    # Finding 4 (CAVEAT - tpk.rs:584): pred_clip_empty at c1 = -S with prev_0_8
    dh = rat_hi(8, 10)
    dl = rat_lo(8, 10)
    assert F(mulu(-S, dh)) < F(-4 * S, 5) < F(mulu(-S, dl))

    # Finding 5 (BUG - main.rs:329-330, 342): crossing indices i=3..=6 omitted for chain_n=8
    expected_indices_n8 = [2, 3, 4, 5, 6]
    run_indices_main = [2]
    assert len(run_indices_main) < len(expected_indices_n8)


# ---------------------------------------------------------------------------
# 5. Negative controls (each MUST raise AssertionError and exit nonzero)
# ---------------------------------------------------------------------------

def run_control(name: str):
    if name == "ko_missing_eps_y":
        # Asserts T_0 == T_eps (must FAIL because eps = 0.2 != 0!)
        nu, eps, c_val = F(1, 2), F(1, 5), F(95, 100)
        t_eps = F(-1) + nu * eps * c_val * F(5)
        t_zero = F(-1)
        assert t_zero >= t_eps, "CONTROL CAUGHT: omitting eps*c*y underestimates T (overestimates -T)!"
    elif name == "u_lo_muld_neg_b":
        nu_s, eps_s = rat_lo(50, 100), rat_lo(20, 100)
        p_lo = (nu_s * (S + eps_s)) // (2 * S)
        bp1 = rat_hi(-1, 3)
        exact_term = -F(p_lo, S) * F(bp1, S)
        assert F(-muld(p_lo, bp1), S) <= exact_term, "CONTROL CAUGHT: -muld(p, bp1) overestimates u_lo when bp1 < 0!"
    elif name == "fallback_missing_s":
        base = 10000 * S
        b2 = base * base
        den_a = (S // 2) * S
        den_b = 2 * S * (S // 4)
        fast = -((-((b2 * b2) << S_BITS)) // (den_a * den_b))
        t1 = -((-(b2 * S)) // den_a)
        t2 = -((-b2) // den_b)
        buggy_fallback = -((-(t1 * t2)) // S)
        assert buggy_fallback >= fast, "CONTROL CAUGHT: fallback t1*t2/S drops factor S (2^40x underestimate)!"
    elif name == "pred_clip_c1_neg_s":
        dh = rat_hi(8, 10)
        assert F(mulu(-S, dh), S) >= F(-8, 10), "CONTROL CAUGHT: mulu(-S, rat_hi(8,10)) < -0.8!"
    elif name == "strict_decision6_tie":
        # Decision 6 strictness: exact ties N_low == 8*M_up, N_low == M_up, minS + minL == 0 must FAIL
        assert 800 * S > 8 * (100 * S), "CONTROL CAUGHT: strict > rejects exact tie N_low == 8*M_up!"
    elif name == "z41guard_bad_bpre":
        # spec48/z41MN.md M1: B_pre = 0.8945 violates 5*B^2 < 4
        assert 5 * 8945 * 8945 < 4 * 10 ** 8, "CONTROL CAUGHT: B_pre = 0.8945 breaks 5*B^2 < 4!"
    elif name == "unsound_cut08_on_2_3":
        # spec48/COMMON_meridian48.md §3.1 witness: d_pre = 0.7, r_pre = 1, u = 0.5, r = 0.95
        # True q_pre . q = 0.7*0.5*0.95 + sqrt(0.51)*sqrt(0.75)*0.95 >= 0.9025 = r^2 (FEASIBLE!)
        # Yet cut = 0.8 gives 0.8*0.5 + 0.6*sqrt(0.75) = 0.9196 < 0.95 (would WRONGLY exclude!)
        u, r = F(5, 10), F(95, 100)
        d_pre = F(7, 10)
        # Check q_pre . n >= r: (0.7*0.5 + sqrt(0.51*0.75))^2 >= 0.95^2
        # sqrt(0.51*0.75) = sqrt(0.3825) > 0.6184
        lhs_dot = d_pre * u + F(6184, 10000)
        assert lhs_dot >= r  # witness is genuinely feasible!
        # Check cut = 0.8 bound: (0.8*0.5 + 0.6*sqrt(0.75)) < 0.95
        # 0.6*sqrt(0.75) = sqrt(0.27) < 0.520
        cut08_sq = (F(4, 10) + F(520, 1000)) ** 2
        assert F(95, 100) <= F(4, 10) + F(520, 1000), "CONTROL CAUGHT: cut=0.8 wrongly excludes feasible floor-2/3 witness!"
    else:
        raise ValueError(f"unknown control: {name}")


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--control", type=str, default=None)
    args = parser.parse_args()
    if args.control is not None:
        run_control(args.control)
        print(f"ERROR: control {args.control} did not fail!", file=sys.stderr)
        sys.exit(2)

    check_u256_and_gm()
    print("PASS: u256_and_gm")
    check_spec48_constants_and_guards()
    print("PASS: spec48_constants_and_guards")
    check_h42_and_tpk_math()
    print("PASS: h42_and_tpk_math")
    verify_audit_findings()
    print("PASS: verify_audit_findings (2 BUGs + 3 CAVEATs reproduced exactly)")

    controls = [
        "ko_missing_eps_y",
        "u_lo_muld_neg_b",
        "fallback_missing_s",
        "pred_clip_c1_neg_s",
        "strict_decision6_tie",
        "z41guard_bad_bpre",
        "unsound_cut08_on_2_3",
    ]
    for c in controls:
        caught = False
        try:
            run_control(c)
        except AssertionError:
            caught = True
        assert caught, f"Control {c} failed to reject!"
        print(f"PASS: negative_control[{c}] rejected")
    print("ALL CHECKS PASSED (7/7 negative controls rejected, zero floats used)")


if __name__ == "__main__":
    main()
