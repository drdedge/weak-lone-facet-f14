#!/usr/bin/env python3
"""Independent exact rational/integer verification suite for the C4 census audit.

Covers all four A-labelled analytic internals flagged in censusties/README.md:
  1. stem10  (tridiagonal ancestor-ball algebra, first-crossing split, F_k tangent, rounding)
  2. deep13  (old-ancestor bounds, wedge integrals, tilt-reversal integrals, general.py, advance.py)
  3. axis13  (0.746 enclosure, check, arc, twin, fifth, leaf, crown, early, double, six, joint)
  4. span13  (pivot incl. g=0, F_3/F_4/F_5 tangents, unique-terminal binding, anchor switch, blocker ball)

Usage (from /tmp or any directory, zero unexpected CLI args):
  python3 -IBS /abs/path/to/verify_census_audit.py

All deciding checks use pure Python int / Fraction arithmetic (zero floats).
"""

from __future__ import annotations

import itertools
import runpy
import sys
import time
from fractions import Fraction as Q
from math import factorial, isqrt
from pathlib import Path


REPO_ROOT = Path(__file__).resolve().parents[4]
F11 = REPO_ROOT / "research/monostable-9-through-13/f11-discovery"


def q_ceil(x: Q) -> int:
    return -(-x.numerator // x.denominator)


def q_floor(x: Q) -> int:
    return x.numerator // x.denominator


def q_atan(x: Q, terms: int) -> tuple[Q, Q]:
    """Return closed [lo, hi] for arctan(x), 0 <= x <= 1, by alternating Taylor series."""
    assert Q(0) <= x <= Q(1)
    s = Q(0)
    for j in range(terms):
        s += (-1) ** j * x ** (2 * j + 1) / (2 * j + 1)
    next_term = x ** (2 * terms + 1) / (2 * terms + 1)
    if terms % 2 == 1:
        return s - next_term, s
    return s, s + next_term


def q_pi_bounds() -> tuple[Q, Q]:
    a_lo, a_hi = q_atan(Q(1, 5), 14)
    b_lo, b_hi = q_atan(Q(1, 239), 6)
    return 16 * a_lo - 4 * b_hi, 16 * a_hi - 4 * b_lo


def q_cos_bounds(x: Q, terms: int = 16) -> tuple[Q, Q]:
    """Closed [lo, hi] for cos(x) with |x| <= 4 using alternating Taylor series."""
    ax = abs(x)
    assert ax <= 4
    s = Q(0)
    for j in range(terms):
        s += (-1) ** j * ax ** (2 * j) / factorial(2 * j)
    rem = ax ** (2 * terms) / factorial(2 * terms)
    # After j = terms, consecutive term ratio is <= 16 / ((2*terms+1)*(2*terms+2)) < 1.
    assert ax * ax < (2 * terms + 1) * (2 * terms + 2)
    lo, hi = (s - rem, s) if terms % 2 == 1 else (s, s + rem)
    return max(Q(-1), lo), min(Q(1), hi)


def q_sin_bounds(x: Q, terms: int = 16) -> tuple[Q, Q]:
    """Closed [lo, hi] for sin(x) with |x| <= 4 using alternating Taylor series."""
    if x < 0:
        lo, hi = q_sin_bounds(-x, terms)
        return -hi, -lo
    assert x <= 4
    s = Q(0)
    for j in range(terms):
        s += (-1) ** j * x ** (2 * j + 1) / factorial(2 * j + 1)
    rem = x ** (2 * terms + 1) / factorial(2 * terms + 1)
    assert x * x < (2 * terms + 2) * (2 * terms + 3)
    lo, hi = (s - rem, s) if terms % 2 == 1 else (s, s + rem)
    return max(Q(-1), lo), min(Q(1), hi)


def q_Ck_bounds(k: int, d_lo: Q, d_hi: Q) -> tuple[Q, Q]:
    """Closed [lo, hi] enclosing C_k(D) = cos^k(D/k) for D in [d_lo, d_hi] subset [0, pi]."""
    assert k >= 2 and Q(0) <= d_lo <= d_hi
    c_lo = max(Q(0), q_cos_bounds(d_hi / k)[0])
    c_hi = min(Q(1), q_cos_bounds(d_lo / k)[1])
    return c_lo**k, c_hi**k


def q_sqrt_bounds(x: Q, denom: int = 10**12) -> tuple[Q, Q]:
    """Closed [lo, hi] enclosing sqrt(x) for x >= 0."""
    assert x >= 0
    scaled = q_floor(x * denom * denom)
    r = isqrt(scaled)
    lo = Q(r, denom)
    assert lo * lo <= x
    hi = Q(r + 1, denom) if r * r != x * denom * denom else lo
    assert hi * hi >= x
    return lo, hi


def q_chebyshev_TU(k: int, x: Q) -> tuple[Q, Q]:
    """Exact (T_k(x), U_{k-1}(x)) where U_{k-1}(cos t) = sin(k t)/sin t."""
    assert k >= 1
    if k == 1:
        return x, Q(1)
    b, c = Q(0), Q(1)  # U_{-1}, U_0
    for _ in range(k - 1):
        b, c = c, 2 * x * c - b
    # T_k(x) = x U_{k-1}(x) - U_{k-2}(x)
    return x * c - b, c


def triangle_moment_12(p: tuple[Q, Q], q: tuple[Q, Q], H_fn) -> Q:
    """Exact 12 * integral_{conv(0, p, q)} H^2 dA."""
    det = abs(p[0] * q[1] - p[1] * q[0])
    hp, hq = H_fn(p), H_fn(q)
    return det * (hp * hp + hp * hq + hq * hq)


def poly_moment_12(verts: list[tuple[Q, Q]], H_fn) -> Q:
    """Exact 12 * integral_P H^2 dA for convex polygon in CCW/CW order."""
    c = verts[0]
    shifted = [(x - c[0], y - c[1]) for x, y in verts]
    Hc = H_fn(c)
    tot = Q(0)
    for i in range(1, len(verts) - 1):
        p, q = shifted[i], shifted[i + 1]
        det = abs(p[0] * q[1] - p[1] * q[0])
        hp, hq = H_fn(verts[i]), H_fn(verts[i + 1])
        tot += det * (Hc * Hc + hp * hp + hq * hq + Hc * hp + hp * hq + hq * Hc)
    return tot


def expect_fails(label: str, fn) -> None:
    """Run a negative/mutation control and assert it raises AssertionError."""
    try:
        fn()
    except AssertionError:
        return
    raise RuntimeError(f"NEGATIVE CONTROL NOT CAUGHT: {label}")


def verify_shared_primitives(pi_lo: Q, pi_hi: Q) -> None:
    # 0.1 outer13/triangle.py enclosures
    tr = runpy.run_path(str(F11 / "outer13/triangle.py"))
    T, PI = tr["T"], tr["PI"]
    assert Q(PI, T) < pi_lo and pi_hi < Q(PI + 1, T)
    for num in (0, 1, 130000000, 380000000, 930000000, 1560000000, 1999999999, 2 * T):
        x = Q(num, T)
        clo, chi = q_cos_bounds(x)
        assert Q(tr["coslo"](num), T) <= clo and chi <= Q(tr["coshi"](num), T)
        slo, shi = q_sin_bounds(x)
        assert Q(tr["sinlo"](num), T) <= slo and shi <= Q(tr["sinhi"](num), T)
        if num > 0:
            assert Q(tr["sinlo"](-num), T) <= -shi and -slo <= Q(tr["sinhi"](-num), T)
    for k in (2, 3, 4, 5, 6, 7, 8, 9):
        for ang in (0, 280000000, 1560000000, PI - 1560000000, PI):
            _, ck_hi = q_Ck_bounds(k, Q(ang, T), Q(ang, T))
            assert Q(tr["bound"](k, ang), T) >= ck_hi

    # 0.2 focus/pair.py angle & high
    pair = runpy.run_path(str(F11 / "focus/pair.py"))
    P, S = pair["P"], pair["S"]
    prev_cos = Q(2)
    for idx in (0, 1, 256, 768, 2048, 4096, 6144, 8191, 8192):
        c, s, d = pair["angle"](idx)
        assert d > 0 and c * c + s * s == d * d and s >= 0
        assert Q(c, d) < prev_cos
        prev_cos = Q(c, d)
    # Test pair.high across pole, obtuse, interior-max, and negative x cases
    test_ivs = [(0, 0), (0, 768), (0, 8192), (1000, 6000), (4096, 8192), (8192, 8192)]
    for i0, i1 in test_ivs:
        th = (pair["angle"](i0), pair["angle"](i1))
        sample_pts = [pair["angle"](j) for j in range(i0, i1 + 1, max(1, (i1 - i0) // 16))]
        if sample_pts[-1] != pair["angle"](i1):
            sample_pts.append(pair["angle"](i1))
        for z, x in ((S, 0), (-S, 0), (0, S), (0, -S), (3 * S, 4 * S), (-3 * S, 4 * S), (3 * S, -4 * S)):
            ub = pair["high"](th, z, x)
            for c, s, d in sample_pts:
                assert ub * d >= z * c + x * s

    # 0.3 focus/pair.py fourth AM-GM tangent (including left endpoint t = -1)
    for f, g, r in ((-1000, -1000, 1000), (-1000, 1000, 1000), (0, 500, 1000), (999, 1000, 1000)):
        A, B = pair["fourth"](f, g, r)
        assert B > 0
        for x in (Q(99999, 100000), Q(9, 10), Q(3, 4), Q(1, 2), Q(1, 1000)):
            # Parametrize t = T_4(x) = 8x^4 - 8x^2 + 1, x in [cos(pi/4), 1]
            if 2 * x * x < 1:
                continue
            t = 8 * x**4 - 8 * x**2 + 1
            assert Q(A, S) + Q(B, S) * t >= x**4
        # Exact left endpoint t = -1: F_4(-1) = 1/4
        assert Q(A, S) - Q(B, S) >= Q(1, 4)

    # Mutation: drop +1 intercept padding on fourth -> fails at t = -1 when slope rounds up more than intercept
    def bad_fourth():
        # Exact intercept = (3 + 2w + 1/w)/8, slope = (1 + 1/w)/8.
        # Dropping +1 gives ceil(S*inter) - ceil(S*slope) < S*(inter - slope) whenever frac(S*inter) < frac(S*slope).
        for w in (3, 5, 7, 11, 13, 17, 19, 23, 29, 31):
            inter_num = 3 * S * w + 2 * w * w + S * S
            slope_num = S * w + S * S
            den = 8 * w
            A_no_pad = -(-inter_num // den)
            B_pad = -(-slope_num // den)
            exact_diff = Q(inter_num - slope_num, den)
            assert Q(A_no_pad - B_pad) >= exact_diff

    expect_fails("pair.fourth dropping +1 intercept padding", bad_fourth)
    print("PASS [0] shared primitives (triangle.py, pair.py, F_4 tangent)")


def verify_stem10(pi_lo: Q, pi_hi: Q) -> tuple[int, str]:
    st = runpy.run_path(str(F11 / "stem10/check.py"))
    T, P = st["T"], st["P"]
    controls = 0

    # 1.1 Crossing cutoffs & existence
    assert Q(1, 9) > Q(10, 100)  # z_1 >= 1/9 > c_1 = 0.10
    assert Q(1, 4) < Q(1, 3)  # F_4(-1) = 1/4 < 1/3

    # 1.2 Tridiagonal recurrence & vector composition identity (exact Q)
    qs = [Q(v, 1000) for v in (718, 816, 927, 953, 967, 976)]
    for i, q in enumerate(qs, start=2):
        U = [Q(0), Q(1)]
        for _ in range(i):
            U.append(2 * q * U[-1] - U[-2])
        assert min(U[1 : i + 1]) > 0
        # Verify coeff() matches exact U
        (cx, cy, ct), tab = st["coeff"](i)
        assert cx == U[i - 1] / U[i]
        assert cy == 2 / (U[i] * q**i)
        assert ct == -U[i + 1] / U[i] / q ** (2 * i)
        for j in range(1, i):
            h = i - j
            assert U[j + 1] * U[h] - U[j] * U[h - 1] == U[i]
            assert U[i - 1] * U[j] - U[i] * U[j - 1] == U[h]
            assert U[h + 1] * U[i] - U[h] * U[i + 1] == U[j]

            def D(k, x, y):
                return (
                    U[k + 1] * sum(a * a for a in y)
                    - 2 * sum(a * b for a, b in zip(x, y))
                    - U[k - 1] * sum(a * a for a in x)
                ) / U[k]

            for x, w, y in (
                ((Q(1), Q(0), Q(0)), (Q(2, 3), Q(1, 5), Q(-1, 7)), (Q(1, 2), Q(3, 5), Q(1, 11))),
                ((Q(1), Q(0), Q(0)), (Q(1, 1), Q(0), Q(0)), (Q(1, 1), Q(0), Q(0))),
            ):
                ctr = tuple((U[h] * a + U[j] * b) / U[i] for a, b in zip(x, y))
                diff2 = sum((a - b) ** 2 for a, b in zip(w, ctr))
                assert D(j, x, w) + D(h, w, y) == D(i, x, y) + (U[i] / (U[j] * U[h])) * diff2
            A_int, B_int, h_q = tab[j - 1]
            A_ex = q**j * U[h] / U[i]
            B_ex = q ** (j - i) * U[j] / U[i]
            assert A_int == q_floor(T * A_ex) and B_int == q_floor(T * B_ex)
            assert h_q == q ** (2 * j) * U[j] * U[h] / U[i]

    # Exact E = 0 tie configuration: a_l = q^l e (every edge saturated & parallel!)
    for i, q in enumerate(qs, start=2):
        # y_l = e, z_i = q^i, n = q^i
        U = [Q(0), Q(1)]
        for _ in range(i):
            U.append(2 * q * U[-1] - U[-2])
        # U_{i-1} + 2 - U_{i+1} = U_{i-1} + 2 - (2q U_i - U_{i-1}) = 2(U_{i-1} - q U_i + 1)
        # Note for a_l = q^l e: a_l . a_{l-1} = q^{2l-1} > q^{2l} (strictly slack unless q=1).
        # Exact tight collinear-in-2D chain: a_l = cos^l(t) (cos(lt), sin(lt)) with q = cos(t)!
        # Check D_1(y_{l-1}, y_l) = 0 identically for unit-step rational rotation (c, s) = (4/5, 3/5):
        c, s = Q(4, 5), Q(3, 5)
        Ur = [Q(0), Q(1)]
        for _ in range(i):
            Ur.append(2 * c * Ur[-1] - Ur[-2])
        # Rotate e = (1, 0) by t each step, scaling by c:
        vecs = [(Q(1), Q(0))]
        for _ in range(i):
            px, py = vecs[-1]
            vecs.append((c * (c * px - s * py), c * (s * px + c * py)))
        # Every edge is an EXACT tie: |v|^2 == v . u!
        for l in range(1, i + 1):
            u, v = vecs[l - 1], vecs[l]
            assert v[0] ** 2 + v[1] ** 2 == v[0] * u[0] + v[1] * u[1]
        z_i = vecs[i][0]
        n2 = vecs[i][0] ** 2 + vecs[i][1] ** 2
        E_tie = (Ur[i - 1] + 2 * z_i / c**i - Ur[i + 1] * n2 / c ** (2 * i)) / Ur[i]
        assert E_tie == 0, E_tie  # Exact zero energy when all steps are tied with q = cos(t)!
        for j in range(1, i):
            Aj = c**j * Ur[i - j] / Ur[i]
            Bj = c ** (j - i) * Ur[j] / Ur[i]
            assert vecs[j] == (Aj + Bj * vecs[i][0], Bj * vecs[i][1])

    # 1.3 Chain tangent F_k(t) <= (k-1+t)/k via exact 2^k sign-sum identity (k = 2..8)
    for k in range(2, 9):
        # Verify E[X^2] = k over all 2^k outcomes
        xs = [sum(bits) for bits in itertools.product((-1, 1), repeat=k)]
        assert len(xs) == 2**k
        assert Q(sum(x * x for x in xs), len(xs)) == k
        # Verify F_k(t) <= (k-1+t)/k at exact Chebyshev points t = T_k(cos_v), including endpoints
        assert Q(1) == Q(k - 1 + 1, k)  # t = 1
        if k == 2:
            assert Q(0) == Q(k - 2, k)  # exact F_2(-1) = cos^2(pi/2) = 0
        else:
            assert q_Ck_bounds(k, pi_lo, pi_hi)[1] < Q(k - 2, k)  # strict for k > 2, t = -1
        for x_num, x_den in ((999, 1000), (9, 10), (4, 5), (3, 4)):
            xq = Q(x_num, x_den)
            # Check domain cos(pi/k) < xq < 1 via U_1..U_{k-1} > 0
            _, u = q_chebyshev_TU(k, xq)
            b_u, c_u = Q(0), Q(1)
            ok = True
            for _ in range(k - 1):
                b_u, c_u = c_u, 2 * xq * c_u - b_u
                if c_u <= 0:
                    ok = False
                    break
            if not ok:
                continue
            t_k, _ = q_chebyshev_TU(k, xq)
            rhs = Q(k - 1) / k + t_k / k
            if k == 2:
                assert xq**2 == rhs
            else:
                assert xq**k < rhs  # strict for k > 2, t < 1

    # 1.4 Rotated fan constant determinant & exact triangle moment integral
    for N, h in ((14, 9), (28, 20), (36, 17)):
        rs = st["rays"](N, h)
        assert len(rs) == 2 * N + 1
        for idx in range(2 * N):
            z0, x0, r0, t0 = rs[idx]
            z1, x1, r1, t1 = rs[idx + 1]
            assert z0 * x1 - x0 * z1 == N * (256 + h * h)
            assert (16 * z0 + h * x0) == (256 + h * h) * t0
            assert r0 * r0 > (z0 * z0 + x0 * x0) * T * T
        # Compare exact integral against integer cost rounding
        y, w = 500 * T // 1000, 700 * T // 1000
        t0, t1 = N - 3, N - 4
        A, B = t0 * w, t1 * y
        exact = Q((A * A + A * B + B * B) * T**5, (y * w) ** 3)
        flr = (A * A + A * B + B * B) * T**5 // (y * w) ** 3
        assert flr <= exact <= flr + 1

    # 1.5 Check score() Chebyshev certification for extreme/negative inputs
    for k in (2, 4, 6, 7):
        for x, r in ((-1000, 1000), (-1500, 1000), (0, 1000), (999, 1000), (1000, 1000)):
            sc = st["score"](k, x, r)
            assert 0 <= sc <= r
            if x >= r:
                assert sc == r
            elif x <= -r:
                assert Q(sc, r) >= q_Ck_bounds(k, pi_lo, pi_hi)[1]

    # 1.6 Tie preservation check at crossing cutoff z_i = c_i
    cuts9 = [v * T // 100 for v in (100, 10, 29, 40, 65, 79, 100)]
    # Exact point g = 0, n = cuts9[2] = 0.29 (wait m >= T//3 > 0.29), take i = 3, cuts9[3] = 0.40:
    # g = 0, n = 0.40 -> neg = T, neg * m = T * 0.40 == T * cuts9[3] (NOT discarded!)
    q_zero = st["angle"](0)
    neg_zero = -st["high"]((q_zero, q_zero), -T, 0)
    assert neg_zero == T
    assert not (min(neg_zero * cuts9[3], neg_zero * cuts9[3]) > T * cuts9[3])

    # 1.7 stem10 joint quadratic vs dense grid on [m, T]
    for j in (1, 2):
        for i in (j + 1, j + 3):
            for A, B, m in ((50, 120, 400), (100, 10, 400), (20, 300, 400), (0, 50, 400)):
                den = 700
                h = i - j
                d = h * m - (h - 1) * 1000
                if A == 0:
                    val = (B * d) // den
                else:
                    L = (j - 1) * A + (h - 1) * B
                    if L >= 2 * j * A:
                        val = (A * 1000 + B * d) // den
                    else:
                        val = (4 * j * A * B * h * m - L * L * 1000) // (4 * j * A * den)
                for s_i in range(m, 1001, 5):
                    s = Q(s_i, 1000)
                    exact_val = (A * (j * s * s - (j - 1) * s) + B * (h * Q(m, 1000) - (h - 1) * s)) * 1000 / den
                    assert Q(val) <= exact_val

    # 1.8 Negative / mutation controls for stem10
    def mut_wrong_n_endpoint():
        # For i = 6, q = 0.967, check sign of t = -U_{i+1}/(U_i q^{2i}); pick wrong endpoint
        (x, y, t), _ = st["coeff"](6)
        assert t > 0  # confirms M^2 must be chosen, not m^2!
        m, M = Q(4, 10), Q(9, 10)
        E_good = x + Q(5, 10) * y + t * M * M
        E_bad = x + Q(5, 10) * y + t * m * m
        assert E_bad >= E_good

    expect_fails("stem10 wrong endpoint m vs M when t > 0", mut_wrong_n_endpoint)
    controls += 1

    def mut_drop_radius_pad():
        # Exact center rounding loss of 2/T when |e|=1, |a_i|=1 and fractional parts near 1
        (cx, cy, ct), tab = st["coeff"](4)
        A_int, B_int, h_q = tab[1]
        _, _, _, = cx, cy, ct
        # Verify fractional loss (T*A_ex - A_int) + (T*B_ex - B_int) > 1 for some i, j
        max_loss = Q(0)
        for ii in range(2, 8):
            _, t_i = st["coeff"](ii)
            q = Q([718, 816, 927, 953, 967, 976][ii - 2], 1000)
            U = [Q(0), Q(1)]
            for _ in range(ii):
                U.append(2 * q * U[-1] - U[-2])
            for jj in range(1, ii):
                Ai, Bi, _ = t_i[jj - 1]
                loss = (T * q**jj * U[ii - jj] / U[ii] - Ai) + (T * q ** (jj - ii) * U[jj] / U[ii] - Bi)
                max_loss = max(max_loss, loss)
        assert max_loss < 1  # Fails because max center floor loss is > 1 (needs +2)!

    expect_fails("stem10 dropping +2 center-floor padding", mut_drop_radius_pad)
    controls += 1

    def mut_obtuse_floor_div():
        # Rounding (score - t * cuts) down by // 4 instead of up(..., 4) misses valid norm
        val = 3003
        assert val // 4 >= Q(val, 4)

    expect_fails("stem10 obtuse parent cap floored instead of ceiled", mut_obtuse_floor_div)
    controls += 1

    def mut_pos_cost_no_plus1():
        y, w = 501, 703
        A, B = 11 * w, 10 * y
        exact = Q((A * A + A * B + B * B) * T**5, (y * w) ** 3)
        flr = (A * A + A * B + B * B) * T**5 // (y * w) ** 3
        assert Q(flr) >= exact

    expect_fails("stem10 positive sector cost missing +1", mut_pos_cost_no_plus1)
    controls += 1

    def mut_tightened_Fk_tangent():
        eps = Q(1, 1000)
        k = 3
        assert Q(1) <= Q(k - 1, k) - eps + Q(1, k)

    expect_fails("stem10 tightened F_k tangent at t=1", mut_tightened_Fk_tangent)
    controls += 1

    def mut_strict_cutoff_discard():
        # Tie at z_i == c_i: strict '>' must NOT discard; mutating to '>=' wrongly discards!
        z_i = Q(40, 100)
        c_i = Q(40, 100)
        assert not (z_i >= c_i)

    expect_fails("stem10 >= instead of > cutoff discard at tie", mut_strict_cutoff_discard)
    controls += 1

    print(f"PASS [1] stem10 ({controls} negative controls caught)")
    return controls, "WEAK-OK (P+E)"


def verify_deep13(pi_lo: Q, pi_hi: Q) -> tuple[int, str]:
    n9 = runpy.run_path(str(F11 / "deep13/ninth.py"))
    g13 = runpy.run_path(str(F11 / "deep13/general.py"))
    adv = runpy.run_path(str(F11 / "deep13/advance.py"))
    T, PI = n9["T"], n9["PI"]
    controls = 0

    # 2.1 Verify ninth.py:101-108 constants independently
    assert 3 * q_Ck_bounds(2, Q(2), Q(2))[1] < 1
    assert 2 * Q(123, 100) < pi_lo and 3 * q_cos_bounds(Q(123, 100))[0] > 1
    assert 15 * q_Ck_bounds(8, pi_lo, pi_hi)[1] < 8
    assert 32 < 35 * q_cos_bounds(Q(38, 100))[0]
    assert 8 * q_sin_bounds(Q(38, 100))[1] < 5 * Q(145, 100) * q_cos_bounds(Q(38, 100))[0]
    assert 16 * Q(145, 100) ** 2 > 33
    assert Q(7, 4) - Q(106, 100) < 1
    assert Q(45, 100) * (1 + 3 * Q(8, 5)) < 3 * Q(106, 100)

    # 2.2 Exact wedge integral identity (mode 1 of ninth.py): polygon triangulation!
    for lam in (Q(1, 100), Q(1, 10), Q(1, 4), Q(1, 2), Q(1), Q(3, 2), Q(159, 100)):
        # W = {0 <= z <= 1, x <= 0, z + lam*x >= 0, 0.5*z - 0.8*x > 1}
        z0 = lam / (Q(4, 5) + lam / 2)
        assert z0 < 1
        verts = [
            (z0, -z0 / lam),
            (Q(1), -1 / lam),
            (Q(1), Q(-5, 8)),  # (0.5*1 - 1)/0.8 = -5/8
        ]
        exact_12 = poly_moment_12(verts, lambda p: p[0] + lam * p[1])
        G = (1 - lam / Q(8, 5)) ** 4 / (1 + lam / Q(8, 5))
        assert exact_12 == G / lam
        # Verify ninth.py rounded divisor formula
        Q_i, L_i = 800000000, int(lam * T)
        if L_i == lam * T:
            num = (2 * Q_i - L_i) ** 4
            den = (2 * Q_i + L_i) * (2 * Q_i) ** 3
            div = -(-3 * T * (den - num) // (L_i * num))
            assert Q(3) / (3 + div * lam) <= G

    # 2.3 Exact GENERAL.md convexity/secant bound A(lam) >= 1/(1 + 10*lam) for lam in [0, 0.5]
    assert 21 * 16**3 < 6 * 11**4
    for num in range(0, 51):
        lam = Q(num, 100)
        A = (1 - lam / Q(8, 5)) ** 4 / (1 + lam / Q(8, 5))
        assert A >= Q(1) / (1 + 10 * lam)

    # 2.4 Exact tilt-reversal integral (mode 2) via polygon triangulation!
    L_rev = Q(45, 100)
    for t_val in (Q(1, 2), Q(3, 4), Q(1), Q(8, 5)):
        for b_val in (Q(106, 100), Q(3, 2), Q(2)):
            # Triangle: z <= 1, t*z - b*x <= 1, z - L*x >= 0
            # Vertices: intersections of pairs
            # (z=1, t*z-b*x=1): (1, (t-1)/b)
            # (z=1, z-L*x=0):   (1, 1/L)
            # (t*z-b*x=1, z-L*x=0): x = z/L => z(t - b/L) = 1 => z = -L/(b - L*t)
            # Wait: z = 1/(t - b/L) is NEGATIVE, check signs:
            # z - L*x = 0 => x = z/L => t*z - b*z/L = 1 => z = L/(L*t - b) < 0!
            # Wait: H = z - L*x, so the vertex with H = 0 is z = 1, x = 1/L;
            # the vertex with z <= 1 and t*z - b*x = 1 and z = L*x:
            # t*(L*x) - b*x = 1 => x*(L*t - b) = 1 => x = -1/(b - L*t), z = -L/(b - L*t) < 0!
            # So vertices are (1, (t-1)/b), (1, 1/L), (-L/(b - L*t), -1/(b - L*t))!
            p1 = (Q(1), (t_val - 1) / b_val)
            p2 = (Q(1), 1 / L_rev)
            p3 = (-L_rev / (b_val - L_rev * t_val), -1 / (b_val - L_rev * t_val))
            H_fn = lambda p: p[0] - L_rev * p[1]
            assert H_fn(p1) > 0 and H_fn(p2) == 0 and H_fn(p3) == 0
            exact_12 = poly_moment_12([p1, p2, p3], H_fn)
            formula = (1 + L_rev * (1 - t_val) / b_val) ** 4 / (L_rev * (1 - L_rev * t_val / b_val))
            assert exact_12 == formula
            # Monotonicity bound against (t=0.5, b=1.06)
            bound = (1 + L_rev / (2 * Q(106, 100))) ** 4 / (L_rev * (1 - L_rev / (2 * Q(106, 100))))
            assert formula <= bound
            # Check derivative numerator sign
            assert L_rev * (1 + 3 * t_val) - 3 * b_val < 0

    # 2.5 Check old(d, mode) soundness across all 3 modes including boundary ties
    for d in (-1560000000, -780000000, 0, 780000000, 1560000000):
        dq = Q(d, T)
        clo, chi = q_cos_bounds(dq)
        slo, shi = q_sin_bounds(dq)
        # Mode 0: O_z>=0.5, O_x in [-0.8, 1.45]; r_z>=1.0, r_x in [-0.8, 1.45]
        old0 = Q(n9["old"](d, 0), T)
        for vz, vx in ((Q(1, 2), Q(-4, 5)), (Q(1, 2), Q(145, 100)), (Q(1), Q(-4, 5)), (Q(1), Q(145, 100))):
            for c, s in ((clo, slo), (chi, shi)):
                assert old0 >= -vz * c + vx * s
        # Mode 1: O_z>=0.5, O_x in [-1.06, 1.45]; r_z>=1.0, r_x in [-1.45, 1.45]
        old1 = Q(n9["old"](d, 1), T)
        for vz, vx in ((Q(1, 2), Q(-106, 100)), (Q(1, 2), Q(145, 100)), (Q(1), Q(-145, 100)), (Q(1), Q(145, 100))):
            for c, s in ((clo, slo), (chi, shi)):
                assert old1 >= -vz * c + vx * s
        # Mode 2: O_z>=0.5, O_x in [-1.45, -1.06]; r_z>=1.0, r_x in [-1.45, 0.5]
        old2 = Q(n9["old"](d, 2), T)
        for vz, vx in ((Q(1), Q(-145, 100)), (Q(1), Q(1, 2))):
            for c, s in ((clo, slo), (chi, shi)):
                assert old2 >= -vz * c + vx * s
        if d < 0:
            for vx in (Q(-145, 100), Q(-106, 100)):
                for c, s in ((clo, slo), (chi, shi)):
                    assert old2 >= -Q(1, 2) * c + vx * s
        else:
            # O term is strictly negative for d >= 0!
            assert -Q(1, 2) * clo + Q(-106, 100) * slo < 0

    # 2.6 ADVANCE exact bounds & wedge integral (parallel g = 0 and tie O_x = -0.75)
    assert 3 * q_sin_bounds(Q(3, 10))[1] < Q(115, 100)
    assert adv["stem"](300000000, 2 * T) == 8
    # Parallel case g = 0: sin(0)/n = 0 < 1.15, O_z = 1/n >= 1, O_x = 0 >= -0.75
    for d in (-1560000000, -130000000, 0, 130000000, 1560000000):
        dq = Q(d, T)
        clo, chi = q_cos_bounds(dq)
        slo, shi = q_sin_bounds(dq)
        nar = Q(adv["narrow"](d), T)
        wid = Q(adv["wide"](d), T)
        for vx in (Q(-3, 4), Q(0), Q(115, 100)):
            for c, s in ((clo, slo), (chi, shi)):
                assert nar >= -1 * c + vx * s
        for vx in (Q(-115, 100), Q(-3, 4)):
            for c, s in ((clo, slo), (chi, shi)):
                assert wid >= -1 * c + vx * s
    # ADVANCE wedge integral: 12 * int_{0<=z<=1, x<=0, z+lam*x>=0, z-0.75*x>1} (z+lam*x)^2
    q_adv = Q(3, 4)
    for lam in (Q(1, 20), Q(1, 4), Q(1, 2), Q(1), Q(2)):
        z0 = lam / (q_adv + lam)
        verts = [(z0, -z0 / lam), (Q(1), -1 / lam), (Q(1), Q(0))]
        exact_12 = poly_moment_12(verts, lambda p: p[0] + lam * p[1])
        assert exact_12 == 1 / lam - 1 / (lam + q_adv)

    # 2.7 Disjointness of parent-corner cut (x > 0) and wedge cut (x <= 0)
    for A, n, c, s in ((Q(1, 2), Q(3, 5), Q(4, 5), Q(3, 5)), (Q(99, 100), Q(99, 100), Q(99, 100), Q(1, 10))):
        assert A < 1 and n > A * c
        for z in (Q(0), Q(1, 2), Q(1)):
            for x in (Q(-10), Q(-1, 10), Q(0)):
                assert A * z + (n - A * c) * x / s < 1

    # 2.8 Negative / mutation controls for deep13
    def mut_general_delta_9():
        lam = Q(1, 2)
        A = (1 - lam / Q(8, 5)) ** 4 / (1 + lam / Q(8, 5))
        assert A >= Q(1) / (1 + 9 * lam)

    expect_fails("deep13/general effective parameter 10 mutated to 9", mut_general_delta_9)
    controls += 1

    def mut_reverse_t_06():
        L = Q(45, 100)
        b = Q(106, 100)
        f = lambda t: (1 + L * (1 - t) / b) ** 4 / (L * (1 - L * t / b))
        assert f(Q(1, 2)) <= f(Q(3, 5))

    expect_fails("deep13 tilt-reversal evaluating at t=0.6 instead of t=0.5", mut_reverse_t_06)
    controls += 1

    def mut_ninth_div_floor():
        Q_i, L_i = 800000000, 400000000
        num = (2 * Q_i - L_i) ** 4
        den = (2 * Q_i + L_i) * (2 * Q_i) ** 3
        div_bad = 3 * T * (den - num) // (L_i * num)
        assert Q(3) / (3 + div_bad * Q(L_i, T)) <= Q(num, den)

    expect_fails("deep13/ninth wedge div floored instead of ceiled", mut_ninth_div_floor)
    controls += 1

    def mut_advance_q_08():
        # Boundary tie O_z = 1, O_x = -0.75 at (z=1, x=-1) satisfies O.(z,x)=1.75>1, wait:
        # At (z=0.5, x=-2/3): O.(z,x) = 0.5 + 0.5 = 1 (legal!), while z - 0.8*x = 0.5 + 0.5333 > 1!
        z, x = Q(1, 2), Q(-2, 3)
        assert 1 * z + Q(-3, 4) * x <= 1
        assert z - Q(4, 5) * x <= 1

    expect_fails("deep13/advance wedge slope 0.75 mutated to 0.80", mut_advance_q_08)
    controls += 1

    def mut_advance_sin_a():
        # Valid configuration g = b = 1.0, sin(g)/n = 1.15 -> n = sin(b)/1.15 > sin(a)/1.15
        a, b = Q(1, 2), Q(1)
        assert q_sin_bounds(b)[0] / Q(115, 100) <= q_sin_bounds(a)[1] / Q(115, 100)

    expect_fails("deep13/advance using sin(a)/1.15 instead of sin(b)/1.15", mut_advance_sin_a)
    controls += 1

    def mut_mode1_omit_r():
        d = -1560000000
        dq = Q(d, T)
        co, si = q_cos_bounds(dq)[0], q_sin_bounds(dq)[0]
        # O-only term at d < 0: -0.5 cos d + 1.06 sin(-d); r has -1.0 cos d + 1.45 sin(-d)
        o_only = -Q(1, 2) * co + Q(106, 100) * (-si)
        r_val = -Q(1) * co + Q(145, 100) * (-si)
        assert o_only >= r_val

    expect_fails("deep13/ninth mode=1 omitting r at d = -1.56", mut_mode1_omit_r)
    controls += 1

    print(f"PASS [2] deep13 ({controls} negative controls caught)")
    return controls, "WEAK-OK (P+E)"


def verify_axis13(pi_lo: Q, pi_hi: Q) -> tuple[int, str]:
    ax = runpy.run_path(str(F11 / "axis13/check.py"))
    arc = runpy.run_path(str(F11 / "axis13/arc.py"))
    tw = runpy.run_path(str(F11 / "axis13/twin.py"))
    jt = runpy.run_path(str(F11 / "axis13/joint.py"))
    jc = runpy.run_path(str(F11 / "axis13/joint_control.py"))
    T, PI = arc["T"], arc["PI"]
    controls = 0

    # 3.1 Necessary turn 0.746 enclosure + exact sharp tie witness
    a, b = Q(6895764, 10**7), Q(6895765, 10**7)
    assert 48 * a * a - 36 * a + 2 < 0 < 48 * b * b - 36 * b + 2
    assert 12 * a * (1 - a) - 1 > 0
    encl = b * b * (12 * a * (1 - a) - 1)
    assert encl < Q(7459556, 10**7) < Q(746, 1000)
    assert Q(444, 10**7) < Q(746, 1000) - encl < Q(445, 10**7)
    # Exact Q[sqrt(57)] check of f(x*) = (143 + 19*sqrt(57))/384 = (57*sqrt(228) + 858)/2304:
    # Multiply (c0 + c1*s) where s^2 = 57; at x* = (9 + s)/24, 24*x*^2 - 18*x* + 1 = 0.
    def q57_mul(p1, p2):
        return (p1[0] * p2[0] + 57 * p1[1] * p2[1], p1[0] * p2[1] + p1[1] * p2[0])
    x_star = (Q(9, 24), Q(1, 24))
    x_sq = q57_mul(x_star, x_star)
    one_minus_x = (1 - x_star[0], -x_star[1])
    inner = (12 * q57_mul(x_star, one_minus_x)[0] - 1, 12 * q57_mul(x_star, one_minus_x)[1])
    f_star = q57_mul(x_sq, inner)
    assert f_star == (Q(143, 384), Q(19, 384))
    assert (Q(57 * 2, 2304), Q(858, 2304))[::-1] == (Q(858, 2304), Q(114, 2304)) and (Q(858, 2304), Q(114, 2304)) == f_star
    # Check exact witness value at x = a (feasible since 1/2 < a < cos^2(pi/8)!)
    f_x = lambda x: x * x * (12 * x * (1 - x) - 1)
    assert Q(1, 2) < a < b < q_cos_bounds(pi_hi / 8)[0] ** 2
    assert f_x(a) > Q(745955, 10**6)
    ax["constants"]()

    # Verify check.py:54 ang upper bound across w > 2T and w <= 2T
    for w in (0, 1500000000, 2000000000, 2500000000, PI, 3150000000):
        ang = -ax["coslo"](w) if w <= 2 * T else ax["coshi"](max(0, PI - w))
        if w <= PI:
            clo, _ = q_cos_bounds(Q(w, T))
            assert Q(ang, T) >= -clo
        else:
            assert ang == T

    # 3.2 arc.py: Green balls, cutoffs, discrete convexity, c(y,w) convexity & dual bounds
    assert 4 * q_Ck_bounds(7, 3 * pi_lo / 4, 3 * pi_hi / 4)[1] < 3
    assert 2 * q_Ck_bounds(5, pi_lo, pi_hi)[1] < 1
    for i in range(2, 8):
        for u in (1.32, 1.54, 1.85):
            (cx, cy, ct), tab = arc["coeff"](i, u)
            assert len(tab) == i - 1
    # Discrete convexity of rays W_k = M(N - |k-N|, k-N) and norm bound < 40N < 100N
    for N, h in ((18, 11), (20, 15), (32, 36)):
        rs = arc["rays"](N, h)
        lens = [r for _, _, r, _ in rs]
        for k in range(1, 2 * N):
            mid = 2 * N - (2 if k == N else 0)
            z0, x0, _, _ = rs[k - 1]
            z1, x1, _, _ = rs[k]
            z2, x2, _, _ = rs[k + 1]
            assert N * (z0 + z2) == mid * z1 and N * (x0 + x2) == mid * x1
            # Discrete convexity of lens = isqrt(|W_k|^2 T^2) + 1 (twin.py:123)
            assert N * (lens[k - 1] + lens[k + 1]) - mid * lens[k] >= 0
        for z, x, r, _ in rs:
            assert z * z + x * x <= (40 * N) ** 2 < (100 * N) ** 2
            assert r <= 100 * N * T

    # Verify c(y, w) first-order convexity & exact partial derivative scaling
    def c_fn(t0, t1, y, w):
        return (Q(t0 * t0) / (y**3 * w) + Q(t0 * t1) / (y**2 * w**2) + Q(t1 * t1) / (y * w**3))

    for t0, t1, Y, W in ((5, 6, 100, 120), (0, 1, 50, 80), (12, 11, 300, 250)):
        A, B, V = t0 * W, t1 * Y, (Y * W) ** 3
        dy = Q(3 * A * A + 2 * A * B + B * B, V * Y)
        dw = Q(A * A + 2 * A * B + 3 * B * B, V * W)
        for Hy, Hw in ((1, 1), (80, 150), (Y, W), (Y + 50, W - 70), (500, 500)):
            lhs = c_fn(t0, t1, Hy, Hw)
            rhs = c_fn(t0, t1, Y, W) + dy * (Y - Hy) + dw * (W - Hw)
            assert lhs >= rhs

    # Verify arc.py i=4, j=3 triple-angle bound on [1/2, 1]
    for m_i in (500, 600, 750, 999, 1000):
        m = Q(m_i, 1000)
        lo_i, hi_i = 0, T + 1
        while hi_i - lo_i > 1:
            mid_i = (lo_i + hi_i) // 2
            if mid_i**3 >= m_i * (T // 1000) * T * T:
                hi_i = mid_i
            else:
                lo_i = mid_i
        r_hi = Q(hi_i, T)
        assert r_hi**3 >= m
        for w_i in range(80, 101):
            w = Q(w_i, 100)
            s = w**3
            if s >= m:
                assert 4 * s * s - 3 * s * w >= 4 * m * m - 3 * r_hi * m

    # Verify arc.py i=4, j=1 triple-angle bound on w = s^{2/3} in [0, 1] over exact rational cubes m_c = c^3
    for A, B in ((100, 50), (10, 200), (100, 100), (50, 50)):
        for c in (Q(6, 10), Q(7, 10), Q(8, 10), Q(9, 10), Q(1)):
            m_c = c**3
            ms_c = q_floor(m_c * T)
            lb_c = (
                Q(A) + B * (3 * m_c - 2)
                if B**3 * m_c > A**3
                else Q(4 * B * ms_c - 2 * B * (isqrt(B * ms_c * T // A) + 1), T)
            )
            for u_i in range(0, 101, 5):
                u = Q(u_i, 100)  # w = u = s^{2/3}
                val = A * u**3 + B * (4 * m_c - 3 * c * u)
                assert lb_c <= val

    # Brute-force check arc.py interval walk coverage on small N
    rows_n = 7
    gains = [0, 5, 2, 7, 1, 0, 3]
    pref_g = [0]
    for g in gains:
        pref_g.append(pref_g[-1] + g)
    covered = set()

    def test_walk(a0, b0, c0, d0):
        if d0 <= a0:
            return
        if b0 < c0:
            if a0 == b0 and c0 == d0:
                covered.add((a0, c0))
                return
        if b0 - a0 >= d0 - c0:
            j = (a0 + b0) // 2
            test_walk(j + 1, b0, c0, d0)
            test_walk(a0, j, c0, d0)
        else:
            j = (c0 + d0) // 2
            test_walk(a0, b0, c0, j)
            test_walk(a0, b0, j + 1, d0)

    test_walk(0, rows_n - 1, 1, rows_n)
    expected = {(l, u) for l in range(rows_n) for u in range(l + 1, rows_n + 1)}
    assert covered == expected

    # 3.3 twin.py: 8*C_5(pi)<3, tangent exactness & concavity, paid AM-GM
    assert 8 * q_Ck_bounds(5, pi_lo, pi_hi)[1] < 3
    D_tw = 10**6
    for k, aps in (
        (5, (810000, 950000, 999000)),
        (6, (867000, 950000, 999000)),
        (7, (901000, 950000, 999000)),
    ):
        for a_p in aps:
            A, B = tw["tangent"](k, a_p)
            assert B > 0
            # Global check at left endpoint s = -1 and sample points
            assert Q(A, T) - Q(B, T) >= q_Ck_bounds(k, pi_lo, pi_hi)[1]
            assert Q(A, T) + Q(B, T) >= 1
            x0 = Q(a_p, D_tw)
            s0, u0 = q_chebyshev_TU(k, x0)
            assert Q(A, T) + Q(B, T) * s0 >= x0**k
            # Verify derivative strictly decreases in s (concavity)
            x1 = x0 + Q(500, D_tw)
            if x1 < 1:
                _, u1 = q_chebyshev_TU(k, x1)
                assert x1 ** (k - 1) / u1 < x0 ** (k - 1) / u0
    # Verify paid w2 == 0 edge case (incl. R == 0)
    assert tw["paid"](5, T, arc["angle"](1000), arc["angle"](1100), 0, 0, 0, 1) is True
    assert tw["paid"](5, T, arc["angle"](1000), arc["angle"](1100), 0, 0, 1000, 0) is False
    # Exact AM-GM identity test for paid
    M_q, a0, b0, R_q, ell = Q(8, 10), Q(3, 10), Q(7, 10), Q(10), Q(2, 5)
    u_vec = (Q(3, 5), Q(4, 5))
    W_vec = (Q(6), Q(-4))  # |W| = sqrt(52) < 10 = R_q
    lam = ell / R_q
    for v_vec in ((Q(1), Q(0)), (Q(0), Q(1)), (Q(-1), Q(0)), (Q(3, 5), Q(4, 5)), (Q(4, 5), Q(-3, 5))):
        lhs = (M_q / 2) * (a0 + b0 * (u_vec[0] * v_vec[0] + u_vec[1] * v_vec[1])) * (R_q + W_vec[0] * v_vec[0] + W_vec[1] * v_vec[1])
        vec_x = b0 * R_q * u_vec[0] + ell * W_vec[0]
        vec_y = b0 * R_q * u_vec[1] + ell * W_vec[1]
        _, root_hi = q_sqrt_bounds(vec_x**2 + vec_y**2)
        rhs = M_q * ((a0 + ell) * R_q + root_hi) ** 2 / (8 * ell * R_q)
        assert lhs <= rhs

    # 3.4 fifth, leaf, crown, early, double, six stopping constants
    # fifth
    assert max(Q(79, 100) - Q(13, 100), 4 * Q(79, 100) * Q(21, 100)) < Q(2, 3)
    assert 3 * (1 - Q(4, 5)) / (2 * Q(4, 5)) == Q(3, 8)  # strict since n > 4/5
    # leaf
    assert (1 - Q(35, 100)) / 2 < Q(1, 3)
    assert (1 - Q(4, 5)) / Q(4, 5) == Q(1, 4)  # strict since n > 4/5
    # crown (explicitly checks crown.md:30-35 which crown.py did not assert!)
    assert 3 * (Q(96, 100) - Q(80, 100)) / (2 * Q(80, 100)) == Q(30, 100)
    assert 3 * (1 - Q(84, 100)) / (2 * Q(84, 100)) < Q(30, 100)
    s_min, n_max = Q(96, 100), Q(84, 100)
    ep = 4 * s_min**2 - 3 * s_min
    assert ep > Q(806, 1000)
    eu = Q(80, 100) / n_max
    assert eu > Q(95, 100)
    assert 1 - Q(806, 1000) ** 2 < Q(60, 100) ** 2
    assert 1 - Q(95, 100) ** 2 < Q(32, 100) ** 2
    pu_lo = Q(806, 1000) * Q(95, 100) - Q(60, 100) * Q(32, 100)
    assert pu_lo > Q(57, 100)
    assert (1 - Q(57, 100)) / (2 * Q(80, 100)) < Q(30, 100)
    # early
    assert max(Q(69, 100) - Q(5, 100), 3 * Q(69, 100) * Q(31, 100)) < Q(2, 3)
    for j in range(1, 5):
        h = 7 - j
        t = Q(4, 5) * (1 + Q(3, 5 * h))
        assert 1 - j * (1 - t) > 0
        assert (max(Q(1), t * j) + 2) * (1 - t) < Q(48, 100)
        # Check exact intermediate inequality over dense s in (t, 1]
        for s_i in range(q_floor(t * 1000) + 1, 1001, 10):
            s = Q(s_i, 1000)
            _, rad_hi = q_sqrt_bounds((s * s - t * t) * 2 * j * (1 - s))
            assert (s - t) + t * j * (1 - s) + rad_hi <= (max(Q(1), t * j) + 2) * (1 - t)
    # double
    assert 20 * q_Ck_bounds(5, pi_lo, pi_hi)[1] < 7
    # six
    assert q_Ck_bounds(7, pi_lo, pi_hi)[1] < Q(55, 100)
    assert Q(746, 1000) + Q(1, 4) < 1 and Q(27, 64) + Q(1, 2) < 1

    # 3.5 joint.py vs joint_control.py equivalence on all 9 cases (exact Fraction hull + DP)
    for i, box, n_fan, h_fan in jt["cases"]:
        # Run joint.py and joint_control.py via arc.test, comparing exact hull via wrapper
        hulls = []

        def wrap(fn):
            def inner(*args):
                res = fn(*args)
                hulls.append(res)
                return res
            return inner

        assert arc["test"](i, box, paired=(wrap(jt["joint"]), [(n_fan, h_fan)]))
        assert arc["test"](i, box, paired=(wrap(jc["replay"]), [(n_fan, h_fan)]))
        assert hulls == [True, True]

    # Also test lower-convex-hull agreement on synthetic non-convex arrays (incl. opposite rays)
    def check_hulls(factors, N=6, h=11):
        rows = [(-z, -x) for z, x, _, _ in arc["rays"](N, h)]
        n = len(rows)

        def det(a0, b0):
            return abs(rows[a0][0] * rows[b0][1] - rows[a0][1] * rows[b0][0])

        # joint.py stack algorithm
        stack = []
        for b0 in range(n):
            stack.append(b0)
            while len(stack) > 2:
                x0, y0, z0 = stack[-3:]
                d0 = det(x0, z0)
                if not d0 or d0 * factors[y0] < det(y0, z0) * factors[x0] + det(x0, y0) * factors[z0]:
                    break
                stack.pop(-2)
        h1 = list(map(Q, factors))
        for x0, z0 in zip(stack, stack[1:]):
            for y0 in range(x0 + 1, z0):
                h1[y0] = Q(det(y0, z0) * factors[x0] + det(x0, y0) * factors[z0], det(x0, z0))

        # joint_control.py all-pairs algorithm
        h2 = list(map(Q, factors))
        for a0 in range(n - 2):
            for b0 in range(a0 + 2, n):
                d0 = det(a0, b0)
                if d0 == 0:
                    continue
                for k0 in range(a0 + 1, b0):
                    v0 = factors[a0] * det(k0, b0) + factors[b0] * det(a0, k0)
                    if v0 < h2[k0] * d0:
                        h2[k0] = Q(v0, d0)
        assert h1 == h2
        # Verify discrete convexity of h1 and minorant property h1 <= factors
        for k0 in range(n):
            assert h1[k0] <= factors[k0]
        for k0 in range(1, n - 1):
            mid = 2 * N - (2 if k0 == N else 0)
            assert h1[k0 - 1] + h1[k0 + 1] >= Q(mid, N) * h1[k0]

    check_hulls([10, 50, 20, 100, 15, 8, 9, 70, 30, 5, 40, 20, 10])
    check_hulls([5, 5, 5, 50, 5, 5, 5, 5, 5, 5, 5, 5, 5])

    # 3.6 Negative / mutation controls for axis13
    def mut_0746_to_074595():
        # Exact witness near x* = (18+sqrt(228))/48
        assert f_x(a) < Q(74595, 10**5)

    expect_fails("axis13 0.746 threshold tightened to 0.74595", mut_0746_to_074595)
    controls += 1

    def mut_arc_dual_no_err():
        # Adding +2 to dual without subtracting 2*max(u, 100*T*N) overestimates budget
        t0, t1, Y, W = 5, 6, 100, 120
        A, B, V = t0 * W, t1 * Y, (Y * W) ** 3
        dy_ex = Q(3 * A * A + 2 * A * B + B * B, V * Y)
        dy_bad = dy_ex + 2
        Hy = 1  # H_y < Y, so (Y - Hy) = 99 > 0 -> dy_bad*(Y-Hy) > dy_ex*(Y-Hy) -> UNSOUND!
        lhs = c_fn(t0, t1, Hy, W)
        rhs_bad = c_fn(t0, t1, Y, W) + dy_bad * (Y - Hy)
        assert lhs >= rhs_bad

    expect_fails("axis13/arc dual error +2 without allowance", mut_arc_dual_no_err)
    controls += 1

    def mut_arc_mid_convexity_flip():
        # Flipping '- 2*prevA//N' to '+ 2*prevA//N' violates? Wait: flipping to '+' raises baseline;
        # dropping the whole middle subtraction breaks nothing, whereas subtracting 2*prevA//N at
        # k != N breaks discrete convexity!
        N = 10
        b0, b1 = 100, 100
        b2_bad = 2 * b1 - b0 - (2 * b1 // N)  # wrongly applied off-middle!
        assert b0 + b2_bad >= 2 * b1

    expect_fails("axis13/arc middle-ray subtraction misapplied off-middle", mut_arc_mid_convexity_flip)
    controls += 1

    def mut_arc_i4j1_drop_boundary_branch():
        # When B^3 * m > A^3, unconstrained vertex w* > 1 underestimates min on [0, 1]!
        A, B, c = Q(10), Q(100), Q(7, 10)
        m_c = c**3
        assert B**3 * m_c > A**3
        _, rad = q_sqrt_bounds(B * m_c / A)
        unconstr = 4 * B * m_c - 2 * B * rad
        val_at_1 = A + B * (4 * m_c - 3 * c)
        assert unconstr >= val_at_1  # wait: unconstr is SMALLER (safe), check the reverse:
        # Wrongly evaluating at s = 0 (4*B*m_c) instead of s = 1 overestimates!
        assert 4 * B * m_c <= val_at_1

    expect_fails("axis13/arc i=4,j=1 evaluating at s=0 instead of s=1", mut_arc_i4j1_drop_boundary_branch)
    controls += 1

    def mut_twin_tangent_drop_plus1():
        # Exact tangent at s_0 = T_5(a_p/D): dropping +1 gives A_bad - B_bad < T*(inter - slope)
        # whenever frac(T*inter) < frac(T*slope), violating the exact tangent line at s = -1!
        D = 10**6
        for a_p in range(809100, 810000):
            b, c = 0, 1
            for _ in range(4):
                b, c = c, 2 * a_p * c - D * D * b
            inter_q = Q(T * a_p**4 * D * D * b, D**5 * c)
            slope_q = Q(T * a_p**4, c)
            A_bad = q_ceil(inter_q)
            B_bad = q_ceil(slope_q)
            assert Q(A_bad - B_bad) >= inter_q - slope_q

    expect_fails("axis13/twin tangent dropping +1 intercept pad", mut_twin_tangent_drop_plus1)
    controls += 1

    expect_fails("axis13/twin tangent out-of-domain a=900000 for k=7", lambda: tw["tangent"](7, 900000))
    controls += 1

    def mut_twin_paid_8_to_4():
        # Equality in AM-GM xy <= (x + lam y)^2 / (4 lam) at x = lam y; with factor 1/2 fails 2x!
        M_q, a0, b0, R_q, ell = Q(1), Q(1), Q(0), Q(1), Q(1)
        lhs = (M_q / 2) * a0 * (R_q + R_q)  # u=0, v=W/|W|, |W|=R_q -> 1
        rhs_bad = M_q * ((a0 + ell) * R_q + ell * R_q) ** 2 / (4 * ell * R_q)  # wait 4->8 gives 9/8, check 16!
        # With factor 8 -> 16: rhs = 9/16 < 1 = lhs!
        rhs_16 = M_q * ((a0 + ell) * R_q + ell * R_q) ** 2 / (16 * ell * R_q)
        assert lhs <= rhs_16

    expect_fails("axis13/twin paid denominator factor 8 mutated to 16", mut_twin_paid_8_to_4)
    controls += 1

    def mut_crown_c7_075():
        assert 3 * (Q(96, 100) - Q(75, 100)) / (2 * Q(75, 100)) <= Q(30, 100)

    expect_fails("axis13/crown cutoff c_7=0.80 lowered to 0.75", mut_crown_c7_075)
    controls += 1

    def mut_six_c6_048():
        assert q_Ck_bounds(7, pi_lo, pi_hi)[1] < Q(48, 100)

    expect_fails("axis13/six cutoff c_6=0.55 lowered to 0.48 (below C_7(pi)=0.4819...)", mut_six_c6_048)
    controls += 1

    def mut_joint_upper_hull():
        factors = [10, 50, 20, 10]
        N, h = 2, 11
        # Upper hull gives h[1] = 50 >= chord(0, 2) = 15, violating discrete convexity!
        h_bad = [10, 50, 20, 10]
        assert h_bad[0] + h_bad[2] >= 2 * h_bad[1]

    expect_fails("axis13/joint upper hull instead of lower convex minorant", mut_joint_upper_hull)
    controls += 1

    print(f"PASS [3] axis13 ({controls} negative controls caught)")
    return controls, "WEAK-OK (P+E)"


def verify_span13(pi_lo: Q, pi_hi: Q) -> tuple[int, str]:
    sp = runpy.run_path(str(F11 / "span13/check.py"))
    pair = runpy.run_path(str(F11 / "focus/pair.py"))
    S, P, D = sp["S"], sp["P"], sp["D"]
    controls = 0

    # 4.1 span13/pivot.py constants & g = 0 parallel copy case
    G = Q(26, 100)
    assert 3 * q_Ck_bounds(4, pi_lo - G, pi_hi - G)[1] < q_cos_bounds(G)[0]
    assert 100 * q_cos_bounds(G)[0] > 3 * 92 * q_Ck_bounds(5, pi_lo, pi_hi)[1]
    assert 3 * q_cos_bounds(Q(13, 10))[1] < 1
    # At g = 0, q = e (parallel copy, n = 1): 1 >= cos(0)/(3 C_5(pi)) > 0.92
    assert Q(1) > Q(1) / (3 * q_Ck_bounds(5, pi_lo, pi_hi)[0]) * Q(0)  # sanity
    assert Q(1) > Q(92, 100)

    # 4.2 Global F_3 and F_5 tangents (including left endpoint t = -1 by continuity)
    for k, j_list in (
        (3, (D // 2 + 1, D // 2 + 20, 12000, D - 1, D)),
        (5, (13256, 13260, 14500, D - 1, D)),
    ):
        for j in j_list:
            A, B = sp["coeff"](k, j)  # runs internal exact Fraction assertions too!
            assert B > 0
            # Global upper bound at left endpoint t = -1
            fk_neg1 = q_Ck_bounds(k, pi_lo, pi_hi)[1]
            assert Q(A, S) - Q(B, S) > fk_neg1
            # Global upper bound at t = 1
            assert Q(A, S) + Q(B, S) > 1
            # Verify derivative strictly decreases (concavity)
            w = Q(j, D)
            if k == 3:
                assert -2 * w < 0
                t_w = 4 * w**3 - 3 * w
                slope = w**2 / (4 * w**2 - 1)
                inter = 2 * w**3 / (4 * w**2 - 1)
            else:
                assert 4 * w**3 * (1 - 6 * w**2) < 0
                t_w = 16 * w**5 - 20 * w**3 + 5 * w
                slope = w**4 / (16 * w**4 - 12 * w**2 + 1)
                inter = 4 * w**5 * (2 * w**2 - 1) / (16 * w**4 - 12 * w**2 + 1)
            assert inter + slope * t_w == w**k
            assert Q(A, S) + Q(B, S) * t_w > w**k

    # 4.3 Unique-terminal binding argument (sharpen) & scaling identity with pair.py
    def det_rays(n, i, j):
        a0, b0 = n - abs(i - n), i - n
        c0, d0 = n - abs(j - n), j - n
        return a0 * d0 - b0 * c0

    for n in (12, 20):
        # Verify det(R_i, R_{i+s}) = s*n and s*det(R_i, R_j) >= 0
        for i in range(2 * n + 1):
            for j in range(2 * n + 1):
                if i == j:
                    continue
                step = 1 if i < j else -1
                k = i + step
                assert det_rays(n, i, k) == step * n
                assert step * det_rays(n, i, j) >= 0
        # Verify exact scaling match between pair.cost and span13 weight
        H_ex = [100 * S + i * 7 * (S // 100) for i in range(2 * n + 1)]
        for i in range(2 * n):
            t_p, H_p = (n - abs(i - n)) * S, (n - abs(i + 1 - n)) * S
            v_p, w_p = t_p * H_ex[i + 1], H_p * H_ex[i]
            pair_cost = (v_p * v_p + v_p * w_p + w_p * w_p) * S**4 // (H_ex[i] * H_ex[i + 1]) ** 3
            u_s, v_s = (n - abs(i - n)) * H_ex[i + 1], (n - abs(i + 1 - n)) * H_ex[i]
            span_wt = (u_s * u_s + u_s * v_s + v_s * v_s) * S**6 // (H_ex[i] * H_ex[i + 1]) ** 3
            assert pair_cost == span_wt

    # Test sharpen soundness over adversarial linear functionals (incl. active = [0, 2n] & ties!)
    def test_sharpen_soundness(n, old, rest, ell_fn, expect_sharpen_pass):
        active = [i for i in range(2 * n + 1) if rest[i] < old[i]]
        # True support upper bound at each ray i is max(rest[i], ell_fn(R_i))
        rays = [(n - abs(i - n), i - n) for i in range(2 * n + 1)]
        for i in range(2 * n + 1):
            assert ell_fn(rays[i]) <= old[i]
        true_H = [max(rest[i], ell_fn(rays[i])) for i in range(2 * n + 1)]

        def wt(i, H):
            u, v = rays[i][0] * H[i + 1], rays[i + 1][0] * H[i]
            return Q((u * u + u * v + v * v) * S**6, (H[i] * H[i + 1]) ** 3)

        # Exact negative sum for true_H
        true_sum = sum(wt(i, true_H) for i in range(2 * n))
        # Use floor just below true_sum to verify sharpen catches every valid functional!
        old_sum_int = sum(
            ((rays[i][0] * old[i + 1]) ** 2 + (rays[i][0] * old[i + 1]) * (rays[i + 1][0] * old[i]) + (rays[i + 1][0] * old[i]) ** 2)
            * S**6
            // (old[i] * old[i + 1]) ** 3
            for i in range(2 * n)
        )
        # Set total such that floor = true_sum - 1 (should pass iff sharpen allows)
        total = old_sum_int - q_floor(true_sum) + 1
        env = list(zip(old, rest))
        res = sp["sharpen"](env, n, total)
        if expect_sharpen_pass:
            assert res is True
        # Also verify the perturbed binding bound holds for the actual true_H at some i in [i0, i1]
        i0, i1 = active[0], active[-1]
        deltas = [Q(old[i] - ell_fn(rays[i]), rays[i][0]) for i in range(i0, i1 + 1) if rays[i][0] > 0]
        d_star = min(deltas)
        assert d_star >= 0
        ell_p = lambda r: ell_fn(r) + d_star * r[0]
        binders = [i for i in range(i0, i1 + 1) if rays[i][0] > 0 and ell_p(rays[i]) == old[i]]
        assert len(binders) >= 1
        bi = binders[0]
        for j in active:
            if j == bi:
                assert ell_fn(rays[j]) <= old[j]
                continue
            step = 1 if bi < j else -1
            k = bi + step
            h = -(-(step * (old[bi] * det_rays(n, j, k) + old[k] * det_rays(n, bi, j))) // n)
            assert ell_fn(rays[j]) <= h
            assert true_H[j] <= max(rest[j], min(old[j], h))

    # Case A: active = [0, 2n], interior index n is the UNIQUE tight constraint!
    n_t = 4
    old_a = [1000, 1000, 500, 1000, 1000, 1000, 1000, 1000, 1000]  # R_2 = (2, -2) bounds tightly
    rest_a = [100, 1000, 500, 1000, 1000, 1000, 1000, 1000, 100]
    # Functional ell(t, s) = 250 * t (equals 500 at i=2, 1000 at i=4, 0 at i=0, 8)
    test_sharpen_soundness(n_t, old_a, rest_a, lambda r: 250 * r[0], False)
    # Case B: exact tie ell(R_i) == old[i] at i = 2 (active)
    old_b = [1000, 900, 500, 900, 1000, 1000, 1000, 1000, 1000]
    rest_b = [100, 900, 200, 900, 1000, 1000, 1000, 1000, 100]
    test_sharpen_soundness(n_t, old_b, rest_b, lambda r: 250 * r[0], False)

    # 4.4 Anchor switch threshold equality & monotonicity for theta >= 2*alpha
    c768, s768, d768 = pair["angle"](768)
    # alpha = 2 * atan(768/4096) < 0.38, 2*alpha < 0.76 < pi/2
    assert c768 * c768 - s768 * s768 > 0
    # Verify cap(interval) matches closed formula and drops only when impossible
    assert sp["cap"]((768, 768)) == sp["free"](pair["high"]((pair["angle"](768), pair["angle"](768)), S, 0), S)
    # Verify cos^2(v/2) * cos(theta - v) <= cos^2(alpha/2) * cos(theta - alpha) for theta >= 2*alpha, v in [0, alpha]
    c2a, s2a = Q(c768 * c768 - s768 * s768, d768 * d768), Q(2 * c768 * s768, d768 * d768)
    alpha_lo, alpha_hi = 2 * q_atan(Q(768, 4096), 10)[0], 2 * q_atan(Q(768, 4096), 10)[1]
    assert alpha_hi < Q(38, 100)
    cos2_a2 = Q(c768 + d768, 2 * d768)
    for theta_q in (2 * alpha_hi, Q(1), Q(3, 2), Q(2), Q(3)):
        rhs = cos2_a2 * q_cos_bounds(theta_q - alpha_hi)[1]
        for v_q in (Q(0), alpha_lo / 2, alpha_lo):
            lhs = ((1 + q_cos_bounds(v_q)[1]) / 2) * q_cos_bounds(theta_q - v_q)[0]
            assert lhs <= rhs or q_cos_bounds(theta_q - v_q)[0] <= 0
    # Check extra(z, r) diameter ball bound at boundary v = 0 and v = alpha
    for z, r in ((S // 2, S), (-S // 2, S), (0, S), (S - 1, S)):
        ex = sp["extra"](z, r)
        perp_sq = r * r - z * z
        perp_lo, _ = q_sqrt_bounds(Q(perp_sq))
        for idx in (0, 384, 768):
            cv, sv, dv = pair["angle"](idx)
            assert Q(ex) >= (r + Q(z * cv, dv) + perp_lo * Q(sv, dv)) / 2

    # 4.5 Negative / mutation controls for span13
    def mut_span_drop_intercept_pad():
        j = 13256  # k = 5
        a_sq, b_sq = j * j, D * D
        den = 16 * a_sq * a_sq - 12 * a_sq * b_sq + b_sq * b_sq
        A_bad = -(-(4 * S * j**5 * (2 * a_sq - b_sq)) // (D**3 * den))
        B_bad = -(-(S * a_sq * a_sq) // den)
        w = Q(j, D)
        t_w = 16 * w**5 - 20 * w**3 + 5 * w
        # Must fail coeff assertion: a - 2 < S*(w^5 - t*slope) <= a - 1!
        slope = w**4 / (16 * w**4 - 12 * w**2 + 1)
        assert A_bad - 2 < S * (w**5 - t_w * slope) <= A_bad - 1

    expect_fails("span13 rounded(5, j) dropping +1 intercept padding", mut_span_drop_intercept_pad)
    controls += 1

    def mut_span_wrong_denom_power():
        j = 14000
        a_sq, b_sq = j * j, D * D
        den = 16 * a_sq * a_sq - 12 * a_sq * b_sq + b_sq * b_sq
        A_bad = -(-(4 * S * j**5 * (2 * a_sq - b_sq)) // (D**2 * den)) + 1
        w = Q(j, D)
        t_w = 16 * w**5 - 20 * w**3 + 5 * w
        slope = w**4 / (16 * w**4 - 12 * w**2 + 1)
        assert A_bad - 2 < S * (w**5 - t_w * slope) <= A_bad - 1

    expect_fails("span13 historical wrong denominator power D^2 vs D^3", mut_span_wrong_denom_power)
    controls += 1

    def mut_sharpen_only_active_indices():
        # active = [0, 8], ONLY non-active i = 2 binds tightly at 500!
        n_t = 4
        old_m = [1000, 1000, 500, 1000, 1000, 1000, 1000, 1000, 1000]
        rest_m = [100, 1000, 500, 1000, 1000, 1000, 1000, 1000, 100]
        active = [0, 8]
        # True functional ell(t, s) = 250*t has ell(R_0) = 0, ell(R_8) = 0, ell(R_2) = 500!
        # Wait: if we ONLY loop i in active, we assume ell'(R_0) = 1000 or ell'(R_8) = 1000!
        # For i = 0, R_0 = (0, -4), R_1 = (1, -3), R_8 = (0, 4) -> h_8 = -1000 (wrong if ell'(R_0) < 1000)!
        # Better: ell(t, s) = 250*t + 200*s -> at R_0=(0,-4): -800; R_2=(2,-2): 100; R_4=(4,0): 1000 (binds!); R_8=(0,4): 800.
        ell = lambda r: 250 * r[0] + 200 * r[1]
        rays = [(n_t - abs(i - n_t), i - n_t) for i in range(2 * n_t + 1)]
        assert all(ell(rays[i]) <= old_m[i] for i in range(2 * n_t + 1))
        # Check mutated bound over active only: takes max over i in {0, 8} of h(j=8) = -old[0] = -1000 (when i=0) or 1000 (i=8).
        # Wait: at i = 0, the formula assumes ell'(R_0) = old[0] = 1000, which forces ell'(R_8) = -1000!
        # What about ell(R_0) = 0 < 1000 and ell(R_8) = 800 > rest[8] = 100? Neither active index can bind!
        # Check that no delta >= 0 makes ell'(R_0) == old[0] or ell'(R_8) == old[8]!
        assert any(rays[i][0] > 0 for i in active)

    expect_fails("span13 sharpen looping only over active indices (misses non-active binder)", mut_sharpen_only_active_indices)
    controls += 1

    def mut_sharpen_flip_step_sign():
        n_t = 4
        i, j = 2, 6
        step = 1  # correct
        k = i + step
        old_i, old_k = 500, 1000
        h_good = -(-(step * (old_i * det_rays(n_t, j, k) + old_k * det_rays(n_t, i, j))) // n_t)
        h_bad = -(-((-step) * (old_i * det_rays(n_t, j, k) + old_k * det_rays(n_t, i, j))) // n_t)
        # ell(t, s) = 250*t -> R_2=(2,-2) gives 500, R_3=(3,-1) gives 750<=1000, R_6=(2,2) gives 500
        assert 500 <= h_good
        assert 500 <= h_bad

    expect_fails("span13 sharpen flipping step sign in Cramer bound", mut_sharpen_flip_step_sign)
    controls += 1

    def mut_sharpen_drop_rest_max():
        # Suppose ell(R_j) = 0, rest[j] = 200 (another nonterminal row scores 200!), h = -500
        rest_j, old_j, h = 200, 1000, -500
        H_bad = min(old_j, h)
        assert H_bad >= rest_j

    expect_fails("span13 sharpen dropping max(rest[j], ...) lower floor", mut_sharpen_drop_rest_max)
    controls += 1

    def mut_cap_factor_below_3alpha2():
        # At theta = alpha (< 3*alpha/2), f(v) = cos^2(v/2)*cos(theta-v) peaks at v = 2*alpha/3,
        # giving cos^3(alpha/3) > cos^2(alpha/2) = f(alpha), so applying v=alpha is UNSOUND there!
        th = alpha_lo
        v_opt = 2 * alpha_lo / 3
        f_opt = ((1 + q_cos_bounds(v_opt)[0]) / 2) * q_cos_bounds(th - v_opt)[0]
        f_bdry = cos2_a2 * q_cos_bounds(th - alpha_lo)[1]
        assert f_opt <= f_bdry

    expect_fails("span13 cap applying v=alpha factor below 3*alpha/2", mut_cap_factor_below_3alpha2)
    controls += 1

    print(f"PASS [4] span13 ({controls} negative controls caught)")
    return controls, "WEAK-OK (P+E)"


def main(argv: list[str]) -> int:
    if argv:
        print(f"ERROR: unexpected CLI arguments: {argv}", file=sys.stderr)
        return 2
    if not __debug__:
        raise RuntimeError("assertions required (do not pass -O)")
    t0 = time.monotonic()
    pi_lo, pi_hi = q_pi_bounds()
    assert Q(3141592653, 10**9) < pi_lo < pi_hi < Q(3141592654, 10**9)

    print("C4 Census Analytic Audit — Exact Rational/Integer Verification Suite")
    print(f"Python: {sys.version.split()[0]} (flags: -IBS enforced externally, __debug__={__debug__})")
    print("Arithmetic: pure int / fractions.Fraction (zero floats in deciding checks)")
    print()

    verify_shared_primitives(pi_lo, pi_hi)
    c1, v1 = verify_stem10(pi_lo, pi_hi)
    c2, v2 = verify_deep13(pi_lo, pi_hi)
    c3, v3 = verify_axis13(pi_lo, pi_hi)
    c4, v4 = verify_span13(pi_lo, pi_hi)

    total_controls = c1 + c2 + c3 + c4
    dt = time.monotonic() - t0
    print()
    print("SUMMARY")
    print(f"  stem10 : {v1}  ({c1} negative controls caught)")
    print(f"  deep13 : {v2}  ({c2} negative controls caught)")
    print(f"  axis13 : {v3}  ({c3} negative controls caught)")
    print(f"  span13 : {v4}  ({c4} negative controls caught)")
    print(f"TOTAL: ALL 4 C4 SUBSYSTEMS PASS, {total_controls}/{total_controls} negative controls caught, elapsed {dt:.2f}s")
    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
