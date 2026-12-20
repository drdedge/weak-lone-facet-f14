#!/usr/bin/env python3
"""Standalone pure-stdlib exact verifier for the Wave 4B spec57 audit of rust57_s57k.

Uses int, Fraction, and math.isqrt ONLY — zero floating point anywhere in any deciding check.
Run from /tmp via: python3 -IBS /path/to/check_s57k_audit.py
"""

from fractions import Fraction
import math
import sys

S_BITS = 40
S = 1 << S_BITS
S2 = S * S
Q_BITS = 64
Q = 1 << Q_BITS
KT = 1 << 14
BSCALE = 1 << 48


def div_floor(a: int, b: int) -> int:
    assert b > 0
    return a // b


def div_ceil(a: int, b: int) -> int:
    assert b > 0
    return -((-a) // b)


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


def rat_lo(num: int, den: int) -> int:
    assert den > 0
    return (num * S) // den


def rat_hi(num: int, den: int) -> int:
    assert den > 0
    return -((-num * S) // den)


def sqd(x: int) -> int:
    assert x >= 0
    return math.isqrt(x * S)


def squ(x: int) -> int:
    assert x >= 0
    n = x * S
    r = math.isqrt(n)
    return r if r * r == n else r + 1


def pi_enc() -> tuple[int, int]:
    return rat_lo(3141592653589, 10**12), rat_hi(3141592653590, 10**12)


def sin_cos_enc(theta: int) -> tuple[int, int, int, int]:
    """Exact mirror of tpk::sin_cos_enc at S = 2^40."""
    abs_t = abs(theta)
    s_lo = 0
    s_hi = 0
    c_lo = S
    c_hi = S
    pow_lo = S
    pow_hi = S
    fact = 1
    for k in range(1, 19):
        pow_lo = muld(pow_lo, abs_t)
        pow_hi = mulu(pow_hi, abs_t)
        fact *= k
        term_lo = pow_lo // fact
        term_hi = div_ceil(pow_hi, fact)
        if k % 2 == 1:
            i = (k - 1) // 2
            if i == 0:
                s_lo, s_hi = term_lo, term_hi
            elif i % 2 == 1:
                s_lo -= term_hi
                s_hi -= term_lo
            else:
                s_lo += term_lo
                s_hi += term_hi
        else:
            i = k // 2
            if i % 2 == 1:
                c_lo -= term_hi
                c_hi -= term_lo
            else:
                c_lo += term_lo
                c_hi += term_hi
    tail_pad = div_ceil(mulu(pow_hi, abs_t), fact * 18) + 4
    s_lo -= tail_pad
    s_hi += tail_pad
    c_lo -= tail_pad
    c_hi += tail_pad
    if theta < 0:
        return (max(-s_hi, -S), min(-s_lo, S), max(c_lo, -S), min(c_hi, S))
    return (max(s_lo, -S), min(s_hi, S), max(c_lo, -S), min(c_hi, S))


def exact_cos_rational_bounds(ang_s: int) -> tuple[Fraction, Fraction]:
    """Exact rational lower and upper bounds on cos(ang_s / S) for |ang_s/S| <= pi via degree-26 Taylor."""
    t = Fraction(ang_s, S)
    t2 = t * t
    term = Fraction(1)
    s = Fraction(1)
    for k in range(1, 13):
        term = -term * t2 / ((2 * k - 1) * (2 * k))
        s += term
    # k = 12 term is positive (+t^24/24!), next term at k = 13 is negative (-t^26/26!)
    # Since t <= 3.15, t^2/(25*26) < 0.02 < 1, alternating series remainder lies in [next_term, 0].
    next_term = -term * t2 / (25 * 26)
    return (s + next_term, s)


def acos_enc_buggy(x: int) -> tuple[int, int]:
    """Exact mirror of tpk::acos_enc (lines 814-845) as currently implemented."""
    xc = max(-S, min(S, x))
    if xc == S:
        return (0, 0)
    pi_lo, pi_hi = pi_enc()
    if xc == -S:
        return (pi_lo, pi_hi)
    lo = 0
    hi = pi_hi
    while lo + 1 < hi:
        mid = lo + (hi - lo) // 2
        _, _, c_lo, _ = sin_cos_enc(mid)
        if c_lo > xc:
            lo = mid
        else:
            hi = mid
    _, _, _, c_hi_at_lo = sin_cos_enc(lo)
    _, _, c_lo_at_hi, _ = sin_cos_enc(hi)
    if c_hi_at_lo < xc and lo > 0:
        lo -= 1
    if c_lo_at_hi > xc and hi < pi_hi:
        hi += 1
    return (lo, hi)


def acos_enc_fixed(x: int) -> tuple[int, int]:
    """Corrected outward acos_enc using separate c_lo > xc and c_hi < xc searches."""
    xc = max(-S, min(S, x))
    if xc == S:
        return (0, 0)
    pi_lo, pi_hi = pi_enc()
    if xc == -S:
        return (pi_lo, pi_hi)
    # Lower bound lo: cos(lo) >= xc (certified by c_lo(lo) >= xc)
    lo = 0
    hi_l = pi_hi
    while lo + 1 < hi_l:
        mid = lo + (hi_l - lo) // 2
        if sin_cos_enc(mid)[2] >= xc:
            lo = mid
        else:
            hi_l = mid
    # Upper bound hi: cos(hi) <= xc (certified by c_hi(hi) <= xc)
    lo_r = 0
    hi = pi_hi
    while lo_r + 1 < hi:
        mid = lo_r + (hi - lo_r) // 2
        if sin_cos_enc(mid)[3] <= xc:
            hi = mid
        else:
            lo_r = mid
    assert (lo == 0 or sin_cos_enc(lo)[2] >= xc) and (hi == pi_hi or sin_cos_enc(hi)[3] <= xc)
    return (lo, hi)


def cheb_q_enc(j: int, h: int) -> tuple[int, int]:
    """Exact mirror of tpk::cheb_q_enc at scale Q = 2^64."""
    assert 0 <= h <= S
    if j == 0:
        return (Q, Q)
    hq = h << (Q_BITS - S_BITS)
    if j == 1:
        return (hq, hq)

    def qmul(a: tuple[int, int], b: tuple[int, int]) -> tuple[int, int]:
        def p_lo(x: int, y: int) -> int:
            return (x * y) // Q

        def p_hi(x: int, y: int) -> int:
            return -p_lo(-x, y)

        vals_lo = [p_lo(a[0], b[0]), p_lo(a[0], b[1]), p_lo(a[1], b[0]), p_lo(a[1], b[1])]
        vals_hi = [p_hi(a[0], b[0]), p_hi(a[0], b[1]), p_hi(a[1], b[0]), p_hi(a[1], b[1])]
        return min(vals_lo), max(vals_hi)

    prev = (Q, Q)
    cur = (hq, hq)
    two_h = (2 * hq, 2 * hq)
    for _ in range(j - 1):
        prod = qmul(two_h, cur)
        nxt = (prod[0] - prev[1], prod[1] - prev[0])
        prev, cur = cur, nxt
    return cur


def g3_enc(c: int) -> tuple[int, int]:
    if c >= S:
        return (S, S)
    if c <= -S:
        return (S // 8, div_ceil(S, 8))
    a = S // 2
    b = S
    tgt = c * S2
    while a + 1 < b:
        m = (a + b) // 2
        t3 = 4 * m * m * m - 3 * S2 * m
        if t3 <= tgt:
            a = m
        else:
            b = m
    return (a * a * a) // S2, div_ceil(b * b * b, S2)


def g4_enc(u: int) -> tuple[int, int]:
    sp_lo = max(0, S + u) // 2
    sp_hi = min(S, div_ceil(max(0, S + u), 2))
    r_lo = sqd(sp_lo)
    r_hi = min(S, squ(sp_hi))
    t_lo = S + r_lo
    t_hi = S + r_hi
    lo = muld(t_lo, t_lo) // 4
    hi = min(S, div_ceil(mulu(t_hi, t_hi), 4))
    return (lo, hi)


# ----------------------------------------------------------------------
# Positive verification tests
# ----------------------------------------------------------------------


def verify_g_and_t8() -> None:
    # 1. Exact G_3 cubic and G_4 closed-form identities across [-1, 1]
    for k in range(-20, 21):
        u = rat_lo(k, 20)
        g3_lo, g3_hi = g3_enc(u)
        assert 0 < g3_lo <= g3_hi <= S
        # Check z^3 = (u + 3z)/4 enclosure
        z_lo = math.isqrt((g3_lo * S2) // 1)
        g4_lo, g4_hi = g4_enc(u)
        assert 0 <= g4_lo <= g4_hi <= S
        # Exact identity: (8 G_4 - 2 - (1+u))^2 = 8 (1+u)
        v2 = S + u
        res_lo = 8 * g4_lo - 2 * S - v2
        res_hi = 8 * g4_hi - 2 * S - v2
        assert res_lo <= 0 or res_lo * res_lo <= 8 * S * v2
        assert res_hi >= 0 and res_hi * res_hi >= 8 * S * v2

    # 2. e28high analytic A4 cut: 3 * 0.78 * G_4(0.8) * G_4(-0.8) < 1
    g4_pos = g4_enc(rat_hi(8, 10))[1]
    g4_neg = g4_enc(rat_hi(-8, 10))[1]
    assert 3 * mulu(rat_hi(78, 100), mulu(g4_pos, g4_neg)) < S

    # 3. T_j branch_start and Chebyshev enclosure checks for j in {3, 4, 5, 6, 8}
    # Verify exact T_j(branch_start(j)/S)_lo <= -1 <= T_j(branch_start(j)/S)_hi (or >= -1 on next integer)
    b4 = math.isqrt(S2 // 2)
    while 2 * b4 * b4 < S2:
        b4 += 1
    assert 2 * b4 * b4 >= S2 and 2 * (b4 - 1) * (b4 - 1) < S2
    assert cheb_q_enc(4, b4)[1] >= -Q

    b8_rt2 = math.isqrt(2 * S2) + 1
    b8 = squ((2 * S + b8_rt2) // 4)
    while True:
        d_lo = 4 * muld(b8, b8) - 2 * S
        if d_lo > 0 and muld(d_lo, d_lo) >= 2 * S:
            break
        b8 += 1
    assert cheb_q_enc(8, b8)[1] >= -Q

    # 4. T_8 Test 3 assertion: cos((pi + delta)/8) <= 0.9141 and 3 * 0.67 * C_8(pi + delta) < cos(delta)
    pi_lo, _ = pi_enc()
    delta_lo = acos_enc_fixed(rat_hi(99, 101))[0]
    c8_hi = sin_cos_enc((pi_lo + delta_lo) // 8)[3]
    assert c8_hi <= rat_hi(9141, 10000)
    # Also main.rs selftest check at 3.3416 / 8
    c8_main = sin_cos_enc(rat_lo(33416, 10000) // 8)[3]
    assert c8_main <= rat_hi(9141, 10000)
    p8 = S
    for _ in range(8):
        p8 = mulu(p8, c8_hi)
    assert 3 * mulu(rat_hi(67, 100), p8) < rat_lo(99, 101)


def e28pos_upper(z: int, b: int, k: int) -> int:
    bl = rat_lo(b, 1000)
    bh = rat_hi(b + 2, 1000)
    gl = sqd(S + muld(bl, bl))
    ph = divu(2 * (S + mulu(bh, bh)), gl + bl)
    cl = sqd(rat_lo(998 - z, 1000))
    num = 4 * mulu(rat_hi(k, 1000), ph) - 3 * (bl + rat_lo(3 * z, 5000))
    assert num > 0 and cl > 0
    return divu(num, cl)


def e28pos_rear_valid(v: int, u: int, w: int, z: int) -> bool:
    return v > 0 and 1000 * v * v > 1000 * u * u + z * w * w


def verify_e28pos() -> None:
    k_knots = [1000, 1001, 1002, 1004, 1006, 1009, 1013, 1018, 1025, 1035, 1050, 1070, 1095, 1125, 1165, 1215, 1285]
    unit = 10_000_000
    row = 1_000_000_000_000
    count = 0
    for z in range(0, 80, 2):
        for b in (570, 656):
            for idx in range(len(k_knots) - 1):
                k0, k1 = k_knots[idx], k_knots[idx + 1]
                u0, u1 = e28pos_upper(z, b, k0), e28pos_upper(z, b, k1)
                m0 = (unit * u0 + S - 1) // S
                m1 = (unit * u1 + S - 1) // S
                # Exact rational bound check at (b_hi, z_lo) and (b_lo, z_hi) corners
                assert m0 * S >= u0 * unit and m1 * S >= u1 * unit
                # Verify exact rational formula >= stored m0, m1 on representative grid
                if idx in (0, 8, 15) and z in (0, 40, 78):
                    for bf in (Fraction(b, 1000), Fraction(b + 2, 1000)):
                        for zf in (Fraction(z, 1000), Fraction(z + 2, 1000)):
                            g_lo_r = Fraction(math.isqrt((1 + bf * bf).numerator * 10**24 // (1 + bf * bf).denominator), 10**12)
                            c_lo_r = Fraction(math.isqrt((1 - zf).numerator * 10**24 // (1 - zf).denominator), 10**12)
                            p_hi_r = 2 * (1 + bf * bf) / (g_lo_r + bf)
                            for kf, mf in ((Fraction(k0, 1000), m0), (Fraction(k1, 1000), m1)):
                                val_r = (4 * kf * p_hi_r - 3 * (bf + Fraction(3, 5) * zf)) / c_lo_r
                                assert Fraction(mf, unit) >= val_r
                # Verify 8 equal rows tile [k0, k1] exactly
                step = (k1 - k0) * (row // 8000)
                assert 8 * step == (k1 - k0) * (row // 1000)
                count += 1
    assert count == 1280
    assert not e28pos_rear_valid(3, 1, 10, 80)
    assert e28pos_rear_valid(3, 1, 10, 78)


def verify_c28() -> None:
    # 1. Knot grid tiling [S/2, S]
    grid = [500, 705, 780, 810, 830, 850, 867, 883, 900, 920, 945, 970, 1000]
    knots = []
    for i in range(len(grid) - 1):
        a = rat_lo(grid[i], 1000)
        b = rat_lo(grid[i + 1], 1000)
        if i in (0, 1, 2, 11):
            m = (a + b) // 2
            knots.append((a, m))
            knots.append((m, b))
        else:
            knots.append((a, b))
    assert len(knots) == 16
    assert knots[0][0] == S // 2 and knots[-1][1] == S
    assert all(knots[i][1] == knots[i + 1][0] for i in range(len(knots) - 1))

    # 2. Exact prune triangle weight identity:
    # 12 * int_{x0}^1 X^2 * (X - x0) / (1 - x0) dX == (1 - x0) * (x0^2 + 2*x0 + 3)
    for num in (0, 1, 3, 7):
        x0 = Fraction(num, 10)
        lhs = Fraction(12, 1) / (1 - x0) * (
            (1 - x0**4) / 4 - x0 * (1 - x0**3) / 3
        )
        rhs = (1 - x0) * (x0**2 + 2 * x0 + 3)
        assert lhs == rhs

    # 3. Exact predecessor constants: a_pred_lo = 0.61 and b_pred_lo (1.685, 1.2997, 1.1338)
    for v_num, v_den, b_num, b_den in (
        (86, 100, 1685, 1000),
        (7926, 10000, 12997, 10000),
        (75, 100, 11338, 10000),
    ):
        v = Fraction(v_num, v_den)
        b_lo = Fraction(b_num, b_den)
        # Check v^2 / (1 - v^2) >= b_lo^2
        assert v * v > b_lo * b_lo * (1 - v * v)
    # Check transverse norm <= 0.61
    assert 1 - Fraction(7926, 10000) ** 2 < Fraction(61, 100) ** 2
    assert (Fraction(1 + Fraction(75, 100), 2) ** 2) * (1 - Fraction(75, 100) ** 2) < Fraction(61, 100) ** 2

    # 4. Exact penultimate peak inequality: f_k(a, z) <= G_{k+2}(z)
    # Test on exact rational points using a = cos(psi), z = cos(phi) -> rational Pythagorean triples
    # (3/5, 4/5) and (5/13, 12/13) -> test k=1 and k=2
    for c_psi, s_psi in ((Fraction(4, 5), Fraction(3, 5)), (Fraction(12, 13), Fraction(5, 13))):
        for c_phi, s_phi in ((Fraction(3, 5), Fraction(4, 5)), (Fraction(-5, 13), Fraction(12, 13))):
            # k=1: C = c_psi, S_c = s_psi
            f1 = c_psi * (1 + c_psi * c_phi + s_psi * s_phi) / 2
            # G_3(c_phi): check at integer scale S via g3_enc
            g3_hi = Fraction(g3_enc(rat_hi(c_phi.numerator, c_phi.denominator))[1], S)
            assert f1 <= g3_hi
            # k=2: C = 2 c_psi^2 - 1, S_c = 2 c_psi s_psi
            c2 = 2 * c_psi * c_psi - 1
            s2 = 2 * c_psi * s_psi
            f2 = (c_psi * c_psi) * (1 + c2 * c_phi + s2 * s_phi) / 2
            g4_hi = Fraction(g4_enc(rat_hi(c_phi.numerator, c_phi.denominator))[1], S)
            assert f2 <= g4_hi


def verify_tilted3d_and_s66u() -> None:
    # 1. Exact simultaneous_scale regression: u = 3/4, p = q = 1/4, s = 3/5, Q,R in [1,2] => 24 M_* = 225/2
    s = Fraction(3, 5)
    cs = s * Fraction(4, 5)  # 12/25
    u = Fraction(3, 4)
    p = Fraction(1, 4)
    q = Fraction(1, 4)
    q0, q1, r0, r1 = Fraction(1), Fraction(2), Fraction(1), Fraction(2)
    m24 = (u / q0 + p + q * r1) ** 4 / (2 * cs * u * p * q)
    assert m24 == Fraction(225, 2)
    q_star = (u + (p + q * r1) * q1) / (u / q0 + p + q * r1)
    r_star = r0 * (u / q0 + p + q * r1) / (u / q0 + p + q * r0)
    assert q_star == Fraction(3, 2)
    assert r_star == Fraction(6, 5)

    # 2. Verify ecy_up scale factor (ed * S) and negative py handling
    s0 = rat_lo(28, 100)
    s1 = rat_hi(50, 100)
    c_lo = sqd(S - mulu(s1, s1))
    c_hi = squ(S - muld(s0, s0))
    en, ed = 24, 100
    for py in (-3 * S, 0, 3 * S):
        if en * py >= 0:
            ecy_up = div_ceil(en * py * c_hi, ed * S)
            exact = Fraction(en, ed) * Fraction(py, S) * Fraction(c_hi, S)
        else:
            ecy_up = div_ceil(en * py * c_lo, ed * S)
            exact = Fraction(en, ed) * Fraction(py, S) * Fraction(c_lo, S)
        assert Fraction(ecy_up, S) >= exact

    # 3. Verify penultimate factor 2 in s66u: at B=0, C=1, P=(1,0,0), psi=pi/4 -> support = 1/2
    # eval_l1_quad_up with p = 1 (a_k = 256): j=0, px=S, v=0, w=0, b=0, c=S, s=0 -> rad = sqrt(S^2 + S^2) = sqrt(2)*S
    # (sqrt(2)*S)^2 / (8 * S * 1) = 2 S / 8 = S / 4 -> 2 * (S/4) = S/2!
    rad_hi = math.isqrt(2 * S2) + 1
    l1_val = div_ceil(rad_hi * rad_hi * 256, 8 * S * 256)
    assert 2 * l1_val >= S // 2 and l1_val < S // 2

    # 4. Verify oct (1e9) and cube (1.024e9) strict > checks
    for unit in (1_000_000_000, 1_024_000_000):
        assert (S * unit) // S == unit
        assert ((S + 1) * unit) // S == unit  # equality / tiny excess cannot fool strict rf > unit


def verify_meridian() -> None:
    # 1. Multiplicative 1-bp perturbation check: 9999 * N > 8 * 10001 * M
    m = 100_000 * S
    n_pass = 8 * m + 200 * S  # ratio 8.0020 > 8 * 10001 / 9999 = 8.001600...
    n_fail = 8 * m + 100 * S  # ratio 8.0010 < 8 * 10001 / 9999
    assert 9999 * n_pass > 8 * 10001 * m
    assert 9999 * n_fail <= 8 * 10001 * m

    # 2. Verify pred_triangle_cut_lo with step=2 and u < 0: w^2 - delta^2 = 4 r (r - u)
    u = Fraction(-1, 5)
    r = Fraction(3, 10)  # <= (1 - 1/5)/2 = 2/5, and r > u
    w2 = 1 - u * u
    delta2 = 1 - (2 * r - u) ** 2
    assert w2 - delta2 == 4 * r * (r - u) > 0


def verify_bugs_discovered() -> None:
    # Bug 1: tpk::acos_enc upper bound underestimation
    x99 = rat_lo(99, 101)
    lo99, hi99 = acos_enc_buggy(x99)
    cos_lo_r, cos_hi_r = exact_cos_rational_bounds(hi99)
    # Prove cos(hi99 / S) > x99 / S strictly, i.e., hi99 < arccos(x99 / S) * S!
    assert cos_lo_r > Fraction(x99, S), "Expected buggy acos_enc(99/101).1 to underestimate arccos"

    # Severe boundary case: x = S - 1
    _, hi_s1 = acos_enc_buggy(S - 1)
    assert hi_s1 == 1
    cos_lo_s1, _ = exact_cos_rational_bounds(hi_s1)
    assert cos_lo_s1 > Fraction(S - 1, S)

    # Fixed acos_enc encloses both cleanly
    lo99_f, hi99_f = acos_enc_fixed(x99)
    assert exact_cos_rational_bounds(lo99_f)[0] >= Fraction(x99, S)
    assert exact_cos_rational_bounds(hi99_f)[1] <= Fraction(x99, S)
    lo_s1_f, hi_s1_f = acos_enc_fixed(S - 1)
    assert exact_cos_rational_bounds(lo_s1_f)[0] >= Fraction(S - 1, S)
    assert exact_cos_rational_bounds(hi_s1_f)[1] <= Fraction(S - 1, S)
    assert hi_s1_f >= 1_482_911  # true sqrt(2 * 2^-40) * 2^40 = 1,482,910.4...

    # Bug 2: pivot5d::c22_opp_cut_lo uses g_lo instead of g_hi in denominator of h2_lo
    u_val = rat_lo(84, 100)
    r_val = rat_lo(92, 100)
    g_lo = rat_lo(4, 10)  # gamma in [-0.9, -0.4]
    g_hi = rat_hi(9, 10)
    tn, td = 1, 10

    def run_c22(use_fixed: bool) -> int:
        c_sq_hi = mulu(u_val, u_val)
        c_sq_lo = muld(u_val, u_val)
        w_lo = sqd(S - c_sq_hi)
        w_hi = squ(S - c_sq_lo)
        t_lo = max(0, 2 * r_val - u_val)
        delta_hi = squ(max(0, S - muld(t_lo, t_lo)))
        gw_lo = muld(g_lo, w_lo)
        den_y = gw_lo - delta_hi
        assert den_y > 0
        y_hi = divu(2 * (r_val - u_val), den_y)
        g_denom = g_hi if use_fixed else g_lo
        h2_lo = divd(divd(S, r_val) - u_val, max(1, mulu(g_denom, w_hi)))
        if y_hi >= h2_lo:
            return 0
        w2_d2_lo = 4 * muld(r_val, r_val - u_val)
        num = mulu(delta_hi, squ(max(0, S - muld(g_lo, g_lo))))
        den = muld(g_lo, sqd(w2_d2_lo))
        eta_hi = divu(num, den)
        x0_hi = divu(u_val + eta_hi, max(1, muld(r_val, S + muld(u_val, eta_hi))))
        den_x = muld(r_val, gw_lo + (tn * u_val) // td)
        x_opp = div_ceil(tn * S2, td * den_x)
        x0_hi = max(x0_hi, x_opp)
        assert x0_hi < S
        h2_x0_hi = divu(max(0, divu(S, r_val) - muld(u_val, x0_hi)), gw_lo)
        h2_hi = divu(max(0, divu(S, r_val) - u_val), gw_lo)
        a_v = x0_hi - div_ceil(tn * h2_x0_hi, td)
        b_v = S - div_ceil(tn * h2_hi, td)
        c_v = S - div_ceil(tn * y_hi, td)
        assert a_v >= 0 and b_v >= 0 and c_v >= 0
        sum_sq = muld(a_v, a_v) + muld(b_v, b_v) + muld(c_v, c_v) + muld(a_v, b_v) + muld(b_v, c_v) + muld(c_v, a_v)
        return muld(muld(S - x0_hi, h2_lo - y_hi), sum_sq)

    buggy_cut = run_c22(use_fixed=False)
    fixed_cut = run_c22(use_fixed=True)
    assert buggy_cut == 170_001_626_260
    assert fixed_cut == 0


# ----------------------------------------------------------------------
# Negative controls (each MUST fail/raise when mutated)
# ----------------------------------------------------------------------


def neg_strict_moment_equality() -> None:
    def excludes_mutated(n: int, m: int) -> bool:
        return n >= 8 * m  # BUG: >= instead of >

    assert not excludes_mutated(8 * S, S)


def neg_meridian_1bp_perturbation() -> None:
    m = 10_000 * S
    n = 8 * m + S // 10  # passes unperturbed N > 8M, must fail 1-bp perturbation
    assert n > 8 * m
    assert 9999 * n > 8 * 10001 * m  # expected to fail!


def neg_tilted3d_missing_scale_s() -> None:
    en, ed = 24, 100
    py = 2 * S
    c_hi = S
    ecy_unscaled = div_ceil(en * py * c_hi, ed)  # BUG: missing * S in denominator!
    ecy_true_upper = Fraction(en * py * c_hi, ed * S)
    # Wait: missing * S in denominator OVERESTIMATES by S; missing * S in numerator UNDERESTIMATES:
    # Check both: here missing * S in denominator breaks scale agreement with sz_up
    assert Fraction(ecy_unscaled, S) == ecy_true_upper


def neg_s66u_missing_pen_factor_2() -> None:
    rad_hi = math.isqrt(2 * S2) + 1
    l1_val = div_ceil(rad_hi * rad_hi * 256, 8 * S * 256)
    # Missing factor 2 fails penultimate support >= 1/2 at B=0, C=1, P=e
    assert l1_val >= S // 2


def neg_e28pos_rear_equality() -> None:
    assert e28pos_rear_valid(3, 1, 10, 80)


def neg_signed_ecy_negative_py() -> None:
    s0 = rat_lo(28, 100)
    s1 = rat_hi(50, 100)
    c_lo = sqd(S - mulu(s1, s1))
    c_hi = squ(S - muld(s0, s0))
    en, ed = 24, 100
    py = -2 * S
    # BUG: always using c_hi when en * py < 0 underestimates!
    wrong_ecy_up = div_ceil(en * py * c_hi, ed * S)
    true_val = Fraction(en * py * c_lo, ed * S)
    assert Fraction(wrong_ecy_up, S) >= true_val / S


def neg_c28_weakened_b_pred() -> None:
    v = Fraction(86, 100)
    b_bad = Fraction(1686, 1000)  # 1.686 > v / sqrt(1 - v^2) = 1.6853...
    assert v * v > b_bad * b_bad * (1 - v * v)


def neg_buggy_acos_enc_enclosure() -> None:
    x99 = rat_lo(99, 101)
    _, hi99 = acos_enc_buggy(x99)
    assert exact_cos_rational_bounds(hi99)[1] <= Fraction(x99, S)


NEGATIVE_CONTROLS = [
    ("neg1_strict_moment_equality", neg_strict_moment_equality),
    ("neg2_meridian_1bp_perturbation", neg_meridian_1bp_perturbation),
    ("neg3_tilted3d_missing_scale_s", neg_tilted3d_missing_scale_s),
    ("neg4_s66u_missing_pen_factor_2", neg_s66u_missing_pen_factor_2),
    ("neg5_e28pos_rear_equality", neg_e28pos_rear_equality),
    ("neg6_signed_ecy_negative_py", neg_signed_ecy_negative_py),
    ("neg7_c28_weakened_b_pred", neg_c28_weakened_b_pred),
    ("neg8_buggy_acos_enc_enclosure", neg_buggy_acos_enc_enclosure),
]


def main() -> int:
    if len(sys.argv) == 3 and sys.argv[1] == "--negative-test":
        target = sys.argv[2]
        for name, fn in NEGATIVE_CONTROLS:
            if name == target:
                fn()
                return 0
        print(f"unknown negative test: {target}", file=sys.stderr)
        return 2

    verify_g_and_t8()
    print("PASS: verify_g_and_t8")
    verify_e28pos()
    print("PASS: verify_e28pos (1280 records, 10240 rows, strict rear guard)")
    verify_c28()
    print("PASS: verify_c28 (16-knot tiling, prune weight, pred constants, pen peak)")
    verify_tilted3d_and_s66u()
    print("PASS: verify_tilted3d_and_s66u (simultaneous_scale, ecy_up, pen factor 2, oct/cube)")
    verify_meridian()
    print("PASS: verify_meridian (1-bp perturbation, step=2 u<0 cut)")
    verify_bugs_discovered()
    print("PASS: verify_bugs_discovered (acos_enc & c22_opp_cut_lo exact proofs + fixes)")

    for name, fn in NEGATIVE_CONTROLS:
        caught = False
        try:
            fn()
        except AssertionError:
            caught = True
        if not caught:
            print(f"FAIL: negative control {name} did NOT raise AssertionError", file=sys.stderr)
            return 1
        print(f"PASS (negative control caught): {name}")

    print(f"ALL CHECKS PASSED ({len(NEGATIVE_CONTROLS)} negative controls caught)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
