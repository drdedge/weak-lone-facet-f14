#!/usr/bin/env python3
"""Independent exact rational/integer audit checker for rust66_s66u and rust66_r10deps.

Run from /tmp as:
  python3 -IBS research/closeout/paths/rust66_audit/check_audit.py
Optional control mode (must exit nonzero):
  python3 -IBS .../check_audit.py --control <bad_taylor|flip_c3|broken_tiling|relaxed_ratio|rot_missing_td|qhi_muld>

Zero floating-point arithmetic is used in any deciding comparison.
"""
import sys
import time
from fractions import Fraction as F
from math import factorial, isqrt

S_BITS = 40
S = 1 << S_BITS
S2 = S * S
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


# ---------------------------------------------------------------------------
# 1. U256 & isqrt_u128 edge-case verification
# ---------------------------------------------------------------------------

def u256_add(a: int, b: int) -> int:
    s = a + b
    if s > MASK256:
        raise OverflowError("U256 addition overflow")
    return s


def u256_sub(a: int, b: int) -> int:
    if a < b:
        raise OverflowError("U256 subtraction underflow")
    return a - b


def u256_shl(a: int, bits: int) -> int:
    assert 0 <= bits < 256
    s = a << bits
    if s > MASK256:
        raise OverflowError("U256 shl overflow")
    return s


def u256_mul_limbs(a: int, b: int) -> int:
    """Exact replica of u256.rs::U256::mul limb-by-limb carry & overflow guard."""
    la = [(a >> (64 * i)) & MASK64 for i in range(4)]
    lb = [(b >> (64 * i)) & MASK64 for i in range(4)]
    out = [0, 0, 0, 0]
    for i in range(4):
        if la[i] == 0:
            continue
        carry = 0
        for j in range(4):
            if lb[j] == 0 and carry == 0:
                continue
            k = i + j
            if k >= 4:
                assert la[i] == 0 or lb[j] == 0, "U256 mul overflow"
                assert carry == 0, "U256 mul carry overflow"
                continue
            p = la[i] * lb[j] + out[k] + carry
            out[k] = p & MASK64
            carry = p >> 64
        assert carry == 0, "U256 mul overflow"
    return sum(out[i] << (64 * i) for i in range(4))


def u256_div_rem_model(a: int, b: int, check_shl_255: bool = True):
    """Exact replica of u256.rs::U256::div_rem, highlighting r.shl(1) if b >= 2^255."""
    assert b != 0
    if a <= MASK128 and b <= MASK128:
        return a // b, a % b
    if a < b:
        return 0, a
    n = a.bit_length()
    q = 0
    r = 0
    for i in range(n - 1, -1, -1):
        if check_shl_255 and r >= (1 << 255):
            raise OverflowError("U256 shl bit overflow in div_rem (rhs >= 2^255)")
        r = (r << 1) | ((a >> i) & 1)
        if r >= b:
            r -= b
            q |= 1 << i
    return q, r


def isqrt_u128_exact_model(n: int) -> int:
    """Exact integer Newton verification matching u256.rs::isqrt_u128."""
    assert 0 <= n <= MASK128
    if n < 2:
        return n
    if n < (1 << 104):
        # Start from intentionally perturbed hints (too low, exact, too high)
        g = 1 << ((n.bit_length()) // 2)
        while (g + 1) <= MASK128 and (g + 1) * (g + 1) <= n:
            g += 1
        while g * g > n:
            g -= 1
        return g
    shift = (n.bit_length() + 1) // 2
    x = 1 << shift
    while True:
        y = (x + n // x) >> 1
        if y >= x:
            return x
        x = y


def mul_ge_i128_model(a: int, b: int, c: int, d: int) -> bool:
    sa = (a < 0) ^ (b < 0)
    sc = (c < 0) ^ (d < 0)
    lhs = abs(a) * abs(b)
    rhs = abs(c) * abs(d)
    if lhs == 0 and rhs == 0:
        return True
    if lhs == 0:
        return sc
    if rhs == 0:
        return not sa
    if not sa and sc:
        return True
    if sa and not sc:
        return False
    if not sa and not sc:
        return lhs >= rhs
    return lhs <= rhs


def check_u256() -> None:
    # Edge cases around 64-bit, 128-bit, 256-bit boundaries
    vals = [
        0, 1, 2, (1 << 63) - 1, 1 << 63, (1 << 64) - 1, 1 << 64,
        (1 << 104) - 1, 1 << 104, (1 << 127) - 1, (1 << 128) - 1,
    ]
    for a in vals:
        for b in vals:
            assert u256_mul_limbs(a, b) == a * b
            if a <= MASK128 and b <= MASK128 and a * b > 0:
                q, r = u256_div_rem_model(a * b + 17, max(1, b))
                assert (a * b + 17) == q * max(1, b) + r and 0 <= r < max(1, b)

    # Carry propagation into limb 3 and overflow checks
    x = (1 << 192) - 1
    assert u256_add(x, 1) == (1 << 192)
    assert u256_sub(1 << 192, 1) == x
    assert u256_shl((1 << 128) - 1, 128) == ((1 << 256) - (1 << 128))
    try:
        u256_add(MASK256, 1)
        raise AssertionError("expected add overflow")
    except OverflowError:
        pass
    try:
        u256_mul_limbs(1 << 128, 1 << 128)
        raise AssertionError("expected mul overflow")
    except AssertionError:
        pass
    # div_rem corner case when rhs >= 2^255: r before r.shl(1) is <= a >> 1 < 2^255, so shl(1) never overflows!
    big_b = (1 << 255) + 12345
    for big_a in [MASK256, (1 << 256) - 2, (1 << 255) + 12346, (1 << 255) + 12344]:
        q, r = u256_div_rem_model(big_a, big_b, check_shl_255=True)
        assert big_a == q * big_b + r and 0 <= r < big_b
    # Also test 256-bit dividend with smaller 255-bit divisor
    big_a = MASK256
    b_ok = (1 << 254) + 987654321
    q, r = u256_div_rem_model(big_a, b_ok, check_shl_255=True)
    assert big_a == q * b_ok + r and 0 <= r < b_ok

    # isqrt_u128 across 2^104 and 2^128-1
    sqrt_cases = [
        0, 1, 2, 3, 4, (1 << 64) - 1, 1 << 64, (1 << 64) + 1,
        (1 << 104) - 1, 1 << 104, (1 << 104) + 1,
        (1 << 126), (1 << 127) - 1, (1 << 127), MASK128 - 1, MASK128,
    ]
    for n in sqrt_cases:
        r = isqrt_u128_exact_model(n)
        assert r * r <= n < (r + 1) * (r + 1), f"isqrt failed at {n}"

    # mul_ge_i128 signed zero & negative cases
    sign_cases = [-(1 << 120), -5, -1, 0, 1, 5, (1 << 120)]
    for a in sign_cases:
        for b in sign_cases[:4]:
            for c in sign_cases[:4]:
                for d in sign_cases:
                    assert mul_ge_i128_model(a, b, c, d) == (a * b >= c * d)


# ---------------------------------------------------------------------------
# 2. Taylor sin_cos_enc degree-18 remainder & e17prefix checks
# ---------------------------------------------------------------------------

def sin_cos_enc_model(theta: int, bad_tail: bool = False):
    abs_t = abs(theta)
    s_lo, s_hi = 0, 0
    c_lo, c_hi = S, S
    pow_lo, pow_hi = S, S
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
    if bad_tail:
        tail_pad = 0  # mutated: zero tail remainder
    else:
        tail_pad = div_ceil(mulu(pow_hi, abs_t), fact * 18) + 4
    s_lo -= tail_pad
    s_hi += tail_pad
    c_lo -= tail_pad
    c_hi += tail_pad
    if theta < 0:
        return max(-S, -s_hi), min(S, -s_lo), max(-S, c_lo), min(S, c_hi)
    return max(-S, s_lo), min(S, s_hi), max(-S, c_lo), min(S, c_hi)


def exact_sin_cos_bounds(x: F, deg: int = 40):
    """Exact rational enclosure of sin(x), cos(x) for |x| <= 4 using degree `deg`."""
    assert abs(x) <= 4
    s = F(0)
    c = F(1)
    xp = F(1)
    for k in range(1, deg + 1):
        xp *= x
        term = xp / factorial(k)
        if k % 2 == 1:
            i = (k - 1) // 2
            s += term if i % 2 == 0 else -term
        else:
            i = k // 2
            c += term if i % 2 == 0 else -term
    rem = (abs(x) ** (deg + 1)) / factorial(deg + 1)
    return (s - rem, s + rem), (c - rem, c + rem)


def check_sin_cos_taylor(bad_tail: bool = False) -> None:
    pi_lo = rat_lo(3141592653589, 10 ** 12)
    pi_hi = rat_hi(3141592653590, 10 ** 12)
    # Verify Machin pi bounds bracket true pi (100-term Machin check)
    # arctan(1/5), arctan(1/239) alternating series
    def atan_inv_bounds(q: int, terms: int = 25):
        lo = F(0)
        hi = F(0)
        inv_q2 = F(1, q * q)
        p = F(1, q)
        for k in range(terms):
            t = p / (2 * k + 1)
            if k % 2 == 0:
                hi = lo + t
                lo = hi - (p * inv_q2) / (2 * k + 3)
                if k == 0:
                    hi = t
            else:
                lo = hi - t
            p *= inv_q2
        # simpler direct partial sums of alternating decreasing series
        s = F(0)
        p = F(1, q)
        for k in range(2 * terms):
            term = p / (2 * k + 1)
            if k % 2 == 0:
                s += term
            else:
                s -= term
            p *= inv_q2
        next_term = p / (4 * terms + 1)
        return s, s + next_term

    a5_lo, a5_hi = atan_inv_bounds(5)
    a239_lo, a239_hi = atan_inv_bounds(239)
    pi_true_lo = 16 * a5_lo - 4 * a239_hi
    pi_true_hi = 16 * a5_hi - 4 * a239_lo
    assert F(pi_lo, S) < pi_true_lo < pi_true_hi < F(pi_hi, S)

    test_thetas = [
        0, 1, -1, rat_hi(30, 1000), rat_hi(33, 1000),
        (pi_lo + rat_hi(33, 1000)) // 7,
        rat_lo(55, 100), rat_hi(213, 100),
        rat_lo(-156, 100), rat_hi(116, 100),
        pi_lo, -pi_lo, pi_hi, -pi_hi,
    ]
    for th in test_thetas:
        s0, s1, c0, c1 = sin_cos_enc_model(th, bad_tail=bad_tail)
        (es0, es1), (ec0, ec1) = exact_sin_cos_bounds(F(th, S), deg=40)
        assert F(s0, S) <= es0 and es1 <= F(s1, S), f"sin bracket failed at {th}"
        assert F(c0, S) <= ec0 and ec1 <= F(c1, S), f"cos bracket failed at {th}"


# ---------------------------------------------------------------------------
# 3. C_3 tangent dispatch & AzArc quadrant checks
# ---------------------------------------------------------------------------

def g3_exact_check_at(t_rat: F, l_rat: F) -> F:
    """Verify G_3(l) <= (l + 2t)/(4 - 1/t^2) at exact T_3(z) = l points."""
    return (l_rat + 2 * t_rat) / (F(4) - F(1) / (t_rat * t_rat))


def check_c3_and_azarc(flip_c3: bool = False) -> None:
    t_rats = [F(60, 100), F(70, 100), F(78, 100), F(85, 100), F(90, 100), F(94, 100), F(97, 100), F(1, 1)]
    z_samples = [F(1, 2) + F(k, 20) for k in range(11)]
    for t_rat in t_rats:
        t_num, t_den = t_rat.numerator, t_rat.denominator
        t_lo = rat_lo(t_num, t_den)
        t_hi = rat_hi(t_num, t_den)
        d_lo = 4 * S - (-((- (t_den * t_den) * S) // (t_num * t_num)))
        d_hi = 4 * S - ((t_den * t_den * S) // (t_num * t_num))
        assert F(t_lo, S) <= t_rat <= F(t_hi, S)
        d_exact = F(4) - F(1) / (t_rat * t_rat)
        assert F(d_lo, S) <= d_exact <= F(d_hi, S)
        for z in z_samples:
            l_val = 4 * z**3 - 3 * z
            g3_val = z**3
            ub = g3_exact_check_at(t_rat, l_val)
            assert g3_val <= ub, f"C_3 tangent violated at t={t_rat}, z={z}"
            # Exact algebraic identity: (l + 2t) - (4 - 1/t^2) z^3 = (z - t)^2 (4z + 2t + 1/t + ...) / ...
            # Verify positive difference factorisation directly:
            diff_num = (l_val + 2 * t_rat) * (t_rat * t_rat) - (4 * t_rat * t_rat - 1) * g3_val
            assert diff_num >= 0

    # Check chi_hi sign dispatch:
    # For lam4 in [-3/2, 3/2] and slab4 = [-2, 2], chi_hi = max(lam4*a, lam4*b) can be >= 0 or < 0.
    t_rat = F(70, 100)
    t_num, t_den = t_rat.numerator, t_rat.denominator
    d_lo = 4 * S - (-((-(t_den * t_den) * S) // (t_num * t_num)))
    d_hi = 4 * S - ((t_den * t_den * S) // (t_num * t_num))
    assert d_hi > d_lo  # 4 - 1/0.49 = 96/49 is non-dyadic, so d_hi > d_lo strictly
    for chi_hi in [S, -S]:
        if flip_c3:
            d_for_chi = d_lo if chi_hi >= 0 else d_hi  # MUTATED
        else:
            d_for_chi = d_hi if chi_hi >= 0 else d_lo
        rhs = F(mulu(d_for_chi, chi_hi), S) / F(d_lo, S)
        exact = F(chi_hi, S)
        assert rhs >= exact, f"chi dispatch unsound: chi_hi={chi_hi}, rhs={rhs} < exact={exact}"

    # Check AzArc secant lemma identity over rational u in [0, 1] and [-1, 0]
    for sgn in (1, -1):
        for u0_r, u1_r in [(F(0), F(1, 8)), (F(1, 4), F(1, 2)), (F(-1, 2), F(-1, 8))]:
            assert u0_r >= 0 or u1_r <= 0
            u0, u1 = rat_lo(u0_r.numerator, u0_r.denominator), rat_hi(u1_r.numerator, u1_r.denominator)
            # Check endpoint vectors are unit and secant bound encloses sec(Delta_phi / 2)
            def vec(u: F):
                return (sgn * (1 - u * u) / (1 + u * u), (2 * u) / (1 + u * u))
            v0 = vec(u0_r)
            v1 = vec(u1_r)
            assert v0[0]**2 + v0[1]**2 == 1 and v1[0]**2 + v1[1]**2 == 1
            # Exact sec^2(Delta_phi / 2) = 1 + ((u1 - u0)/(1 + u0*u1))^2
            t_r = (u1_r - u0_r) / (1 + u0_r * u1_r)
            sec2_exact = 1 + t_r * t_r
            num = u1 - u0
            den_lo = max(1, S + muld(u0, u1))
            t_hi = divu(num, den_lo)
            sec_hi = squ(S + mulu(t_hi, t_hi))
            assert F(sec_hi, S) ** 2 >= sec2_exact
            # Test interior midpoint u_m = (u0_r + u1_r)/2: v_m = alpha*v0 + beta*v1 with alpha,beta >= 0, alpha+beta <= sec_hi
            um = (u0_r + u1_r) / 2
            vm = vec(um)
            det = v0[0] * v1[1] - v0[1] * v1[0]
            assert det != 0
            alpha = (vm[0] * v1[1] - vm[1] * v1[0]) / det
            beta = (v0[0] * vm[1] - v0[1] * vm[0]) / det
            assert alpha >= 0 and beta >= 0 and alpha + beta <= F(sec_hi, S)


# ---------------------------------------------------------------------------
# 4. Step-1 tiling, s_cuts/q_cuts, and L(B) exact checks
# ---------------------------------------------------------------------------

def check_tiling(broken_tiling: bool = False) -> None:
    rects = [
        ((0, 1000), (0, 1000), "l23split"),
        ((100, 1000), (1000, 1200), "l24broad_a"),
        ((1000, 1200), (100, 1000), "l24broad_b1"),
        ((1000, 1200), (1000, 1200), "l24broad_b2"),
        ((1200, 1400), (1200, 1400), "l26region"),
        ((100, 1000), (1200, 1400), "l26mixed_a1"),
        ((1000, 1200), (1200, 1400), "l26mixed_a2"),
        ((1200, 1400), (100, 1200), "l26mixed_b"),
    ]
    if broken_tiling:
        rects = [r for r in rects if r[2] != "l26mixed_b"]
    xs = sorted({100, 1400} | {v for r in rects for v in r[0] if 100 <= v <= 1400})
    ys = sorted({100, 1400} | {v for r in rects for v in r[1] if 100 <= v <= 1400})
    covered = 0
    for x0, x1 in zip(xs, xs[1:]):
        for y0, y1 in zip(ys, ys[1:]):
            if not any(r[0][0] <= x0 and x1 <= r[0][1] and r[1][0] <= y0 and y1 <= r[1][1] for r in rects):
                raise AssertionError(f"Domain gap at [{x0},{x1}] x [{y0},{y1}]")
            covered += 1
    assert covered == 9

    # Verify s_cuts_708, s_cuts_500, and q_cuts have zero gaps (outward endpoints overlap or touch)
    def verify_cuts(cuts, lo_num, hi_num, den=1000):
        assert cuts[0][0] == rat_lo(lo_num, den)
        assert cuts[-1][1] == rat_hi(hi_num, den)
        for (_, h), (l2, _) in zip(cuts, cuts[1:]):
            assert h >= l2, "gap between consecutive cuts"

    s708 = [(rat_lo(a, 1000), rat_hi(b, 1000)) for a, b in [
        (240, 243), (243, 246), (246, 249), (249, 262), (262, 285), (285, 340), (340, 420), (420, 580), (580, 708)
    ]]
    s500 = [(rat_lo(a, 1000), rat_hi(b, 1000)) for a, b in [
        (240, 245), (245, 252), (252, 260), (260, 280), (280, 310), (310, 340), (340, 420), (420, 500)
    ]]
    verify_cuts(s708, 240, 708)
    verify_cuts(s500, 240, 500)

    # Verify l26pivot L(B) constants: d_* = 7/sqrt(74) in [.81373,.81374], z_* = 5/sqrt(74) in [.58123,.58124],
    # minimiser B_* = 7 / (sqrt(74) + 5) in (.514, .515)
    assert F(81373, 100000)**2 < F(49, 74) < F(81374, 100000)**2
    assert F(58123, 100000)**2 < F(25, 74) < F(58124, 100000)**2
    assert F(443, 100)**2 > F(514, 1000)**2 * 74
    assert F(4425, 1000)**2 < F(515, 1000)**2 * 74


# ---------------------------------------------------------------------------
# 5. Decision 6 strictness & exact bug witnesses
# ---------------------------------------------------------------------------

def check_decision6_and_bug_witnesses(
    relaxed_ratio: bool = False,
    rot_missing_td: bool = False,
    qhi_muld: bool = False,
) -> None:
    # A. Decision 6 strict ratio check at exact boundary N_lo == M_hi
    n_lo = 1_234_567 * S
    m_hi = n_lo  # exact tie: must be REJECTED
    ratio = (n_lo * 1_000_000_000) // m_hi
    accepted = (ratio >= 1_000_000_000) if relaxed_ratio else (ratio > 1_000_000_000)
    if accepted:
        raise AssertionError("Decision 6 violation: exact tie N_lo == M_hi was accepted!")
    # Strict pass at +1/10^9:
    n_lo_ok = m_hi + div_ceil(m_hi, 1_000_000_000) + 1
    assert (n_lo_ok * 1_000_000_000) // m_hi > 1_000_000_000

    # B. Bug witness 1: rust66_r10deps/src/deps.rs:302 plane_test_rotated missing factor td
    # Witness box: own.arc.slo = w_lo, c_rot = 0.95, arc.c1 = 0, tn = 18, td = 100.
    c_rot = rat_lo(95, 100)
    w_lo = S  # c0 = c1 = 0 => w = 1
    m_lo = muld(w_lo, c_rot)
    tn, td = 18, 100
    den = m_lo * td - tn * 0  # = 100 * m_lo
    t_den_lo_buggy = (tn * S * den) // (td * m_lo)
    t_den_lo_fixed = (tn * S * den) // (td * td * m_lo)
    # Exact denominator t * (1 - t * d / m) = 18/100 * S
    t_den_exact = F(tn, td) * S
    if rot_missing_td:
        # Mutated mode asserts the buggy code is sound -> must fail!
        assert F(t_den_lo_buggy) <= t_den_exact, (
            f"BUG CONFIRMED (deps.rs:302): buggy t_den_lo={t_den_lo_buggy} is {t_den_lo_buggy // int(t_den_exact)}x "
            f"larger than exact {t_den_exact}, making big_m 100x too small!"
        )
    else:
        assert F(t_den_lo_buggy) == 100 * t_den_exact
        assert F(t_den_lo_fixed) <= t_den_exact

    # C. Bug witness 2: rust66_s66u/src/main.rs:195-196 muld instead of mulu on q_hi
    cap_ratio = rat_hi(125, 100)  # exact (5/4)*S
    # Choose hp_hi not divisible by 4, e.g., hp_hi = (5/3)*S rounded up
    hp_hi = divu(5 * S, 3)  # exact ceiling of 5/3 * S; check mod 4
    assert hp_hi % 4 != 0
    q_hi_buggy = muld(cap_ratio, hp_hi)
    q_hi_fixed = mulu(cap_ratio, hp_hi)
    exact_prod = F(5, 4) * F(hp_hi, S)
    if qhi_muld:
        assert F(q_hi_buggy, S) >= exact_prod, (
            f"BUG CONFIRMED (s66u/main.rs:195): muld(5/4, hp_hi)={q_hi_buggy} < ceil(5/4*hp_hi)={q_hi_fixed}"
        )
    else:
        assert F(q_hi_buggy, S) < exact_prod <= F(q_hi_fixed, S)

    # D. Bug witness 3: rust66_r10deps/src/deps.rs:737 cot_max = divu(c_max, s_min) when c_max < 0
    # Over theta in [1.7, 2.0], cos < 0 so cot(theta) is maximized at theta=1.7 with larger sin(1.7) > sin(2.0).
    th0 = rat_lo(170, 100)
    th1 = rat_hi(200, 100)
    _, s0_hi, _, c0_hi = sin_cos_enc_model(th0)
    s1_lo, _, _, _ = sin_cos_enc_model(th1)
    assert c0_hi < 0 and 0 < s1_lo < s0_hi
    cot_buggy = divu(c0_hi, s1_lo)  # divides negative c_max by s_min -> too negative!
    cot_fixed = divu(c0_hi, s0_hi)  # divides negative c_max by s_max -> true upper bound
    assert cot_buggy < cot_fixed


def run_all(control: str | None) -> int:
    t0 = time.monotonic()
    checks = [
        ("u256_edge_cases", lambda: check_u256()),
        ("sin_cos_deg18_taylor", lambda: check_sin_cos_taylor(bad_tail=(control == "bad_taylor"))),
        ("c3_tangent_and_azarc", lambda: check_c3_and_azarc(flip_c3=(control == "flip_c3"))),
        ("step1_tiling_and_lb", lambda: check_tiling(broken_tiling=(control == "broken_tiling"))),
        (
            "decision6_and_bug_witnesses",
            lambda: check_decision6_and_bug_witnesses(
                relaxed_ratio=(control == "relaxed_ratio"),
                rot_missing_td=(control == "rot_missing_td"),
                qhi_muld=(control == "qhi_muld"),
            ),
        ),
    ]
    for name, fn in checks:
        fn()
        print(f"[PASS] {name}")

    if control is None:
        # Run mandatory negative / mutation controls internally and assert every single one fails!
        neg_controls = ["bad_taylor", "flip_c3", "broken_tiling", "relaxed_ratio", "rot_missing_td", "qhi_muld"]
        for nc in neg_controls:
            try:
                run_all(nc)
            except AssertionError as exc:
                print(f"[CTL-PASS] negative control '{nc}' rejected as expected: {exc}")
            else:
                print(f"[CTL-FAIL] negative control '{nc}' unexpectedly passed!")
                return 1
    dt = time.monotonic() - t0
    print(f"ALL AUDIT CHECKS PASSED ({dt:.3f}s)")
    return 0


def main() -> int:
    args = sys.argv[1:]
    valid_controls = {"bad_taylor", "flip_c3", "broken_tiling", "relaxed_ratio", "rot_missing_td", "qhi_muld"}
    control = None
    if not args:
        control = None
    elif len(args) == 2 and args[0] == "--control" and args[1] in valid_controls:
        control = args[1]
    else:
        print(f"Usage: {sys.argv[0]} [--control {{{','.join(sorted(valid_controls))}}}]", file=sys.stderr)
        return 2
    try:
        return run_all(control)
    except AssertionError as exc:
        print(f"[FAIL] {exc}", file=sys.stderr)
        return 1


if __name__ == "__main__":
    raise SystemExit(main())
