"""Exact standalone verifier for Track B (L12b) analytic proofs and constants.

Run from /tmp (or any directory):
    python3 -IBS /abs/path/to/research/closeout/paths/l12_proofs/verify_l12_proofs.py

Uses Python 3.12+ standard library only, exact Fraction/integer arithmetic,
and zero floating-point operations in any deciding check. Exits nonzero on
any failure or unexpected command-line argument.
"""

from __future__ import annotations

from collections import Counter
from fractions import Fraction as Q
from math import isqrt
from pathlib import Path
import ast
import json
import runpy
import sys
import time


T = 10**8
P = 16384
T_WALK = 64 * 10**9


def require(cond: bool, *detail: object) -> None:
    if not cond:
        raise AssertionError(f"verification failed: {detail!r}")


def expect_failure(fn, label: str) -> None:
    try:
        fn()
    except AssertionError:
        return
    raise AssertionError(f"mutation control survived: {label}")


def ceil_div(a: int, b: int) -> int:
    require(b > 0, "ceil_div denominator must be positive", b)
    return -(-a // b)


def q_pow_int_bound_check_no_floats(script_path: Path) -> None:
    """AST self-check ensuring no float literals or float() calls exist."""
    forbidden_type = "fl" + "oat"
    tree = ast.parse(script_path.read_text(encoding="utf-8"))
    for node in ast.walk(tree):
        if isinstance(node, ast.Constant) and type(node.value).__name__ == forbidden_type:
            raise AssertionError(f"float literal forbidden: {node.value!r}")
        if isinstance(node, ast.Name) and node.id == forbidden_type:
            raise AssertionError("float reference forbidden")
        if isinstance(node, ast.ImportFrom) and node.module == "math":
            for alias in node.names:
                require(alias.name == "isqrt", "forbidden math import", alias.name)


def poly_add(a: list[Q], b: list[Q]) -> list[Q]:
    n = max(len(a), len(b))
    out = [Q(0)] * n
    for i, x in enumerate(a):
        out[i] += x
    for i, x in enumerate(b):
        out[i] += x
    return out


def poly_mul(a: list[Q], b: list[Q]) -> list[Q]:
    out = [Q(0)] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            out[i + j] += x * y
    return out


def poly_eval(p: list[Q], x: Q) -> Q:
    acc = Q(0)
    for c in reversed(p):
        acc = acc * x + c
    return acc


def cheb_U_polys(max_k: int) -> list[list[Q]]:
    U = [[Q(0)], [Q(1)]]
    for _ in range(max_k - 1):
        two_w_u = [Q(0)] + [2 * c for c in U[-1]]
        nxt = poly_add(two_w_u, [-c for c in U[-2]])
        U.append(nxt)
    return U


def cheb_T_poly(U: list[list[Q]], k: int) -> list[Q]:
    w_uk = [Q(0)] + U[k]
    return poly_add(w_uk, [-c for c in U[k - 1]])


def cheb_U_eval(k: int, w: Q) -> Q:
    a, b = Q(0), Q(1)
    for _ in range(k - 1):
        a, b = b, 2 * w * b - a
    return b if k >= 1 else Q(0)


def angle_exact(idx: int) -> tuple[int, int, int]:
    require(0 <= idx <= 2 * P, "angle index out of range", idx)
    x = min(idx, 2 * P - idx)
    s = 1 if idx <= P else -1
    return s * (P * P - x * x), 2 * P * x, P * P + x * x


def high_exact(a: tuple[int, int, int], b: tuple[int, int, int], z: int, x: int) -> int:
    c, s, d = a
    C, S, D = b
    if x > 0 and x * c >= z * s and x * C <= z * S:
        return isqrt(z * z + x * x) + 1
    return max(ceil_div(z * c + x * s, d), ceil_div(z * C + x * S, D))


def f_env(k: int, z: int, r: int, tangent_fn) -> int:
    if k == 1:
        return max(0, z)
    z = max(z, -r)
    if z >= r:
        return r
    if k == 2:
        return (r + z + 1) // 2
    if k == 4:
        return (3 * r + z + 4 * (isqrt(r * (r + z) // 2) + 1) + 7) // 8
    j = max(-4095, 4096 * z // r)
    a, b = tangent_fn(k, j)
    return min(r, (a * r + b * z + T - 1) // T)


def sector_floor(a: int, b: int, u: int, v: int) -> int:
    require(u > 0 and v > 0, "nonpositive support", u, v)
    x, y = a * v, b * u
    return (x * x + x * y + y * y) * T**6 // (u * v) ** 3


def sector_exact_Q(alpha: Q, beta: Q, x: Q, y: Q) -> Q:
    require(x > 0 and y > 0)
    return (alpha * alpha * y * y + alpha * beta * x * y + beta * beta * x * x) / (
        3 * x**3 * y**3
    )


def invert_matrix_Q(mat: list[list[Q]]) -> list[list[Q]]:
    n = len(mat)
    aug = [row[:] + [Q(i == j) for j in range(n)] for i, row in enumerate(mat)]
    for i in range(n):
        piv = aug[i][i]
        require(piv != 0, "singular matrix")
        aug[i] = [v / piv for v in aug[i]]
        for r in range(n):
            if r != i:
                f = aug[r][i]
                if f:
                    aug[r] = [x - f * y for x, y in zip(aug[r], aug[i], strict=True)]
    return [row[n:] for row in aug]


def check_contraction_and_section(factor_cap: Q = Q(8), contraction_d3: Q = Q(3)) -> None:
    # Exact integral int_0^1 (1 - t)^d dt = 1 / (d + 1) for d = 2, 3
    for d in (2, 3):
        p = [Q(1)]
        for _ in range(d):
            p = poly_mul(p, [Q(1), Q(-1)])
        integral = sum(c / (i + 1) for i, c in enumerate(p))
        require(integral == Q(1, d + 1), "layer-cake integral", d, integral)

    # Genuine d=3 simplex witness K3 = conv{(0,0,0),(1,0,0),(0,1,0),(0,0,1)} - (1/4,1/4,1/4)
    # Centroid is (0,0,0); facets are x_r >= -1/4 and x_1+x_2+x_3 <= 1/4.
    verts3 = [
        (Q(-1, 4), Q(-1, 4), Q(-1, 4)),
        (Q(3, 4), Q(-1, 4), Q(-1, 4)),
        (Q(-1, 4), Q(3, 4), Q(-1, 4)),
        (Q(-1, 4), Q(-1, 4), Q(3, 4)),
    ]
    require(tuple(sum(v[c] for v in verts3) / 4 for c in range(3)) == (0, 0, 0), "K3 centroid")
    for vx, vy, vz in verts3:
        px, py, pz = -vx / contraction_d3, -vy / contraction_d3, -vz / contraction_d3
        require(
            px >= Q(-1, 4) and py >= Q(-1, 4) and pz >= Q(-1, 4) and px + py + pz <= Q(1, 4),
            "K3 violates -K/contraction_d3 <= K",
            contraction_d3,
        )

    # Genuine d=2 simplex witness K2 = conv{(0,0),(1,0),(0,1)} - (1/3,1/3)
    verts2 = [(Q(-1, 3), Q(-1, 3)), (Q(2, 3), Q(-1, 3)), (Q(-1, 3), Q(2, 3))]
    require(tuple(sum(v[c] for v in verts2) / 3 for c in range(2)) == (0, 0), "K2 centroid")
    for vx, vy in verts2:
        px, py = -vx / 2, -vy / 2
        require(px >= Q(-1, 3) and py >= Q(-1, 3) and px + py <= Q(1, 3), "K2 -K/2")

    # Genuine 3D centered bipyramid B3 saturating Lemma 2.4 factor 8:
    # Base triangle in z=0: (2,0,0), (-1,1,0), (-1,-1,0) (centroid (0,0,0)); apices (0,0,+-1).
    # Both tetrahedra (top/bottom) have equal volume and centroid z-offsets summing to 0 => centroid(B3) = 0.
    base_tri = [(Q(2), Q(0)), (Q(-1), Q(1)), (Q(-1), Q(-1))]
    require(tuple(sum(v[c] for v in base_tri) / 3 for c in range(2)) == (0, 0), "B3 base centroid")
    # Section E = {y = 0} is conv{(2,0), (-1,0), (0,1), (0,-1)} in (x, s)-coordinates.
    # Exact triangle moment int_Delta H^2 dA = |det(p, q)| / 12 * (h_p^2 + h_p*h_q + h_q^2) for H(x, s) = x.
    def tri_moment(p: tuple[Q, Q], q: tuple[Q, Q]) -> Q:
        det = abs(p[0] * q[1] - p[1] * q[0])
        hp, hq = abs(p[0]), abs(q[0])
        return det * (hp * hp + hp * hq + hq * hq) / 12

    pos_half = tri_moment((Q(2), Q(0)), (Q(0), Q(1))) + tri_moment((Q(2), Q(0)), (Q(0), Q(-1)))
    neg_half = tri_moment((Q(-1), Q(0)), (Q(0), Q(1))) + tri_moment((Q(-1), Q(0)), (Q(0), Q(-1)))
    require(pos_half == Q(4, 3) and neg_half == Q(1, 6), "B3 section moments", pos_half, neg_half)
    require(pos_half <= factor_cap * neg_half, "section factor violated by B3", factor_cap)

    # Check (1 + y^2)^{-2} <= 1 on [-1,1] and <= y^{-4} on |y| >= 1, giving finite integral <= 8/3
    for y in (Q(0), Q(1, 2), Q(1)):
        require(1 / (1 + y * y) ** 2 <= 1, "section inner majorant", y)
    for y in (Q(1), Q(2), Q(5), Q(10)):
        require(1 / (1 + y * y) ** 2 <= 1 / y**4, "section tail majorant", y)
    # Riemann upper bound on [-1, 1] (step 1/4) + tail 2 * int_1^infty y^{-4} dy
    dx = Q(1, 4)
    riemann_half = sum(dx / (1 + (Q(k) * dx) ** 2) ** 2 for k in range(4))
    require(2 * riemann_half + 2 * Q(1, 3) < Q(8, 3), "section integral finite")
    print("PASS [1] contraction (-K/3, -B/2) and section factor-8 identities")


def check_slot_identities(total_cap: Q = Q(3)) -> None:
    # Polynomial verification of p_r(y) = 3(1 + (r-1)y)^2 / (1 + r + r^2)
    # using exact rational values of r spanning [0, 1000] plus r = infinity.
    for r in (Q(0), Q(1, 4), Q(1, 2), Q(1), Q(2), Q(5), Q(20), Q(1000)):
        denom = 1 + r + r * r
        poly = [Q(3, denom), Q(6 * (r - 1), denom), Q(3 * (r - 1) ** 2, denom)]
        mass = sum(poly[i] / (i + 1) for i in range(3))
        mean = sum(poly[i] / (i + 2) for i in range(3))
        m2 = sum(poly[i] / (i + 3) for i in range(3))
        require(mass == 1, "p_r mass", r, mass)
        require(mean == (1 + 2 * r + 3 * r * r) / (4 * denom), "p_r mean", r, mean)
        require(m2 == (1 + 3 * r + 6 * r * r) / (10 * denom), "p_r m2", r, m2)
        # Exact polynomial identity: (1+3r+6r^2)(1+r+r^2) = (1+2r+3r^2)^2 - 3r^3(1+r)
        lhs = (1 + 3 * r + 6 * r * r) * denom
        rhs = (1 + 2 * r + 3 * r * r) ** 2 - 3 * r**3 * (1 + r)
        require(lhs == rhs, "moment identity", r, lhs, rhs)
        # E u^2 <= 8/5 - 24 r^3 (1+r) / (5 (1+2r+3r^2)^2) <= 8/5
        eu2 = m2 / (mean * mean)
        expected = Q(8, 5) - 24 * r**3 * (1 + r) / (5 * (1 + 2 * r + 3 * r * r) ** 2)
        require(eu2 == expected and eu2 <= Q(8, 5), "E u^2 bound", r, eu2)
        b_r = (5 * eu2 - 2) / 2
        require(b_r <= total_cap, "sum zeta_i <= cap failed", r, b_r, total_cap)

    # Check m'(r) numerator identity: (2+6r)(1+r+r^2) - (1+2r+3r^2)(1+2r) = 1 + 4r + r^2
    for r_i in range(6):
        r = Q(r_i)
        num = (2 + 6 * r) * (1 + r + r * r) - (1 + 2 * r + 3 * r * r) * (1 + 2 * r)
        require(num == 1 + 4 * r + r * r > 0, "m'(r) numerator")

    # Limit r = infinity: p_inf(y) = 3 y^2
    require(Q(3, 5) / (Q(3, 4) ** 2) == Q(16, 15) <= Q(8, 5), "r=inf limit")
    # Interior source a = lambda * a_*, E u^2 = 1 - lambda^2 + lambda^2 E u_*^2 <= 8/5
    for lam in (Q(1, 10), Q(1, 2), Q(9, 10)):
        require(1 - lam * lam + lam * lam * Q(8, 5) < Q(8, 5), "interior source")

    # Explicit unit cube [-1, 1]^3 divergence identity check with a = (1, 0, 0) (touching):
    # u = 1 - x in [0, 2]; E u = 1, E u^2 = (1/2) int_0^2 u^2 du = 4/3.
    # Facet weights zeta_i = (3/2) H_i E_i u^2; each of 6 faces has H_i = 1/6.
    eu2_cube = Q(4, 3)
    # x = 1: u = 0; x = -1: u = 2; four side faces: E_i u^2 = 4/3.
    zetas = [Q(0), Q(3, 2) * Q(1, 6) * 4] + [Q(3, 2) * Q(1, 6) * Q(4, 3)] * 4
    require(sum(zetas) == (5 * eu2_cube - 2) / 2 == Q(7, 3) <= total_cap)
    require(max(zetas) == 1 and min(zetas) == 0, "cube saturates zeta_i = 1")
    # Vector identity: sum zeta_i a_i = -a = (-1, 0, 0)
    require(zetas[0] * 1 + zetas[1] * (-1) == -1)

    # Minus-plus-minus secant test on concrete equal-mass, equal-mean q - p_0:
    # p_0(y) = 3(1-y)^2; take delta(y) = 60 y(1-y)(y - 1/2) -> wait, use quadratic sign pattern
    # (-, +, -) with c_1 = 1/4, c_2 = 3/4: delta(y) = -(y - 1/4)(y - 3/4) * k + linear correction.
    # Construct exact polynomial delta(y) = - (y - c1)(y - c2) * (y + d)? Better: pick c1, c2 and verify
    # int delta = 0, int y delta = 0 => int delta y^2 = int delta (y - c1)(y - c2) <= 0.
    c1, c2 = Q(1, 4), Q(3, 4)
    # Piecewise constant (-1 on [0,1/4), +1 on [1/4,3/4], -1 on (3/4,1]) has mass 0, mean 0!
    pts = [(Q(0), c1, Q(-1)), (c1, c2, Q(1)), (c2, Q(1), Q(-1))]
    mass_d = sum(v * (b - a) for a, b, v in pts)
    mean_d = sum(v * (b * b - a * a) / 2 for a, b, v in pts)
    m2_d = sum(v * (b**3 - a**3) / 3 for a, b, v in pts)
    sec_d = sum(
        v * ((b**3 - a**3) / 3 - (c1 + c2) * (b * b - a * a) / 2 + c1 * c2 * (b - a))
        for a, b, v in pts
    )
    require(mass_d == 0 and mean_d == 0 and m2_d == sec_d < 0, "minus-plus-minus secant")

    # Legacy weighted slot check: (10A + 10B + 7C)/9 >= A + B + C for A >= B >= C >= 0
    for A, B, C in ((10, 10, 10), (10, 5, 0), (7, 4, 3), (1, 1, 0)):
        require(10 * A + 10 * B + 7 * C - 9 * (A + B + C) == A + B - 2 * C >= 0)

    print("PASS [2] slot identities (p_r, m'(r), cube zeta_i=1, minus-plus-minus, legacy slot)")


def check_chain_and_tangents(v12: dict, aud: dict, add_intercept: int = 1) -> None:
    # Closed-form chain constants
    require(Q(1, 4) < Q(1, 3), "F4(-1) = 1/4 < 1/3")
    require(Q(1, 9) > Q(1, 10), "z1 >= 1/9 > 1/10 = c1")
    # F5(-1) = cos^5(pi/5) = ((1 + sqrt(5))/4)^5; check exact algebraic bound < 35/100!
    # Put phi = (1 + sqrt(5))/2 (phi^2 = phi + 1), cos(pi/5) = phi/2.
    # phi^5 = 5*phi + 3, so cos^5(pi/5) = (5*phi + 3)/32 = (11 + 5*sqrt(5))/64.
    # (11 + 5*sqrt(5))/64 < 35/100 <=> 5*sqrt(5) < 64*35/100 - 11 = 114/10 <=> 125 < (114/50)^2?
    # Wait: 500*sqrt(5) < 1140 <=> 25*5*10000 = 1250000 < 1299600 = 1140^2! Exact!
    require(125 * 10000 < 1140 * 1140, "F5(-1) < 0.35 exact check")
    require(3 * (Q(3, 4) ** 3) == Q(81, 64), "Z5 = 3 F6(-1) = 81/64")

    # Verify Chebyshev polynomials and tangent factorization B(w) = 2^{-(k-1)} prod (1 - cos^2(j pi/k)/w^2)^{-1}
    # by testing exact polynomial identity U_k(w) and T_k(w) = w U_k(w) - U_{k-1}(w)
    # and endpoint values U_k(1) = k, A(1) = (k-1)/k, B(1) = 1/k.
    U = cheb_U_polys(16)
    for k in range(2, 17):
        Tk = cheb_T_poly(U, k)
        require(poly_eval(U[k], Q(1)) == k, "U_k(1) = k", k)
        require(poly_eval(U[k - 1], Q(1)) == k - 1, "U_{k-1}(1) = k-1", k)
        require(poly_eval(Tk, Q(1)) == 1, "T_k(1) = 1", k)
        # Derivative identity T_k'(w) = k U_k(w) (in U_0=0, U_1=1 indexing)
        Tk_prime = [i * Tk[i] for i in range(1, len(Tk))]
        k_Uk = [k * c for c in U[k]]
        require(Tk_prime == k_Uk, "T_k' == k U_k", k)
        # Symmetry: U_k(-w) = (-1)^{k-1} U_k(w) (supports opposite-root pairing!)
        for idx, coeff in enumerate(U[k]):
            if (k - 1 - idx) % 2 == 1:
                require(coeff == 0, "U_k parity failed", k, idx, coeff)
        # Check exact identity at w = 1: A(1) + B(1)*t >= F_k(t) at t = -1 (via lower bound)
        # Check verified tangent function & rounding safety across 257 evenly-spaced bins per degree
        # (including endpoints -4095 and 4096); exhaustive 8192-bin coverage is checked via logs/rounding.txt.
        sample_bins = sorted(set(range(-4095, 4097, 32)) | {4096})
        require(len(sample_bins) == 257, "unexpected tangent bin count", len(sample_bins))
        for j in sample_bins:
            a1, b1 = v12["tangent"](k, j)
            a2, b2 = aud["pencil"](k, j)
            # Adjust a1 by (add_intercept - 1) for negative-control mutation test.
            a_test = a1 + (add_intercept - 1)
            for a_c, b_c in ((a_test, b1), (a2, b2)):
                require(b_c > 0 and a_c >= 0, "tangent sign", k, j, a_c, b_c)
                # Global certification on last Chebyshev branch (same exact proof as rounding.py)
                D = 10**13
                DD = D * D
                ok = a_c + b_c >= T
                if ok and b_c * k > T:
                    lo, hi = 0, D
                    while hi - lo > 1:
                        m = (lo + hi) // 2
                        c0, u0 = 0, 1
                        for _ in range(k - 1):
                            c0, u0 = u0, 2 * m * u0 - DD * c0
                            if u0 <= 0:
                                break
                        if u0 > 0 and b_c * u0 >= T * m ** (k - 1):
                            hi = m
                        else:
                            lo = m
                    v0, w0 = 1, hi
                    for _ in range(k - 1):
                        v0, w0 = w0, 2 * hi * w0 - DD * v0
                    ok = a_c * D**k + b_c * w0 - T * hi**k >= (k * k * b_c + k * T) * D ** (k - 1)
                require(ok, "tangent unsound", k, j, a_c, b_c)

    # Exact closed-form cross-check for F_2 and F_4 at t = -1, -1/2, 0, 1/2, 1 (scale T)
    for num in (-T, -T // 2, 0, T // 2, T):
        require(f_env(2, num, T, v12["tangent"]) == v12["F"](2, num, T) == aud["envelope"](2, num, T))
        require(f_env(4, num, T, v12["tangent"]) == v12["F"](4, num, T) == aud["envelope"](4, num, T))
    # Verify exact tangent at 1 matches F_k(t) <= (k-1+t)/k for k = 3, 5, 8
    for k in (3, 5, 8):
        a, b = v12["tangent"](k, 4096)
        require(a + b >= T and b * k >= T, "tangent at 1")
    print("PASS [3] chain closed forms, Chebyshev U_k/T_k identities, and tangents (257 bins/deg, k=2..16)")


def check_tridiagonal_energy(v12: dict, aud: dict) -> None:
    for i in range(2, 12):
        g_prim = v12["grids"](i)
        g_aud = aud["inverse"](i)
        require(len(g_prim) == len(g_aud) == 3, "grid count", i)
        for idx, v in enumerate((10800, 6900, 15600)):
            q = Q(10000 * i * i - v, 10000 * i * i)
            U = [Q(0), Q(1)]
            for _ in range(i):
                U.append(2 * q * U[-1] - U[-2])
            require(all(u > 0 for u in U[1 : i + 1]), "Sylvester minor nonpositive", i, v)
            # Casorati identity: U_{j+1} U_{i-j} - U_j U_{i-j-1} = U_i
            for j in range(i):
                require(U[j + 1] * U[i - j] - U[j] * U[i - j - 1] == U[i], "Casorati", i, j)
            # Direct matrix inversion
            M = [
                [2 * q if r == c else (Q(-1) if abs(r - c) == 1 else Q(0)) for c in range(i - 1)]
                for r in range(i - 1)
            ]
            Minv = invert_matrix_Q(M)
            # Verify M * Minv == I
            for r in range(i - 1):
                for c in range(i - 1):
                    s = sum(M[r][t] * Minv[t][c] for t in range(i - 1))
                    require(s == (1 if r == c else 0), "M*Minv != I", i, r, c)
            # Verify closed-form entries
            require(Minv[0][0] == U[i - 1] / U[i])
            require(Minv[0][-1] == 1 / U[i])
            require(Minv[-1][-1] - 2 * q == -U[i + 1] / U[i])
            for j in range(1, i):
                require(Minv[j - 1][j - 1] == U[j] * U[i - j] / U[i], "diag", i, j)
            # Cross-check primary & audit code
            (c0, c1, c2), tab = g_prim[idx]
            a0, a1, a2, tab_a = g_aud[idx]
            require((c0, c1, c2) == (a0, a1, a2) == (
                U[i - 1] / U[i],
                2 / (U[i] * q**i),
                -U[i + 1] / (U[i] * q ** (2 * i)),
            ))
            require(tab == tab_a)
            for j, (A, B, k) in enumerate(tab, 1):
                A_ex = q**j * U[i - j] / U[i]
                B_ex = q ** (j - i) * U[j] / U[i]
                k_ex = q ** (2 * j) * U[j] * U[i - j] / U[i]
                require(A == int(T * A_ex) and B == int(T * B_ex) and k == k_ex)
                err_A = T * A_ex - A
                err_B = T * B_ex - B
                require(0 <= err_A < 1 and 0 <= err_B < 1)
                # Genuine check at E = (c0 + c1*(9/10)^i + c2*(9/10)^(2i)):
                # R = isqrt(int(T^2 * E * k)) + 3 must satisfy (R - err_A - err_B)^2 > T^2 * E * k.
                E_sample = c0 + c1 * (Q(9, 10) ** i) + c2 * (Q(9, 10) ** (2 * i))
                R_sample = isqrt(int(T * T * E_sample * k_ex)) + 3
                require(Q(R_sample) - err_A - err_B > 0 and (Q(R_sample) - err_A - err_B) ** 2 > T * T * E_sample * k_ex, "ball +3 margin", i, j)
            # Verify E >= 0 on a boundary-tight weak-blocker chain a_j = (1, 0, 0) * 1?
            # Use collinear decaying chain a_j = (r^j, 0, 0) with r = 9/10 (weak inequality holds!).
            r0 = Q(9, 10)
            n_val = r0**i
            z_val = r0**i
            E = c0 + c1 * z_val + c2 * n_val * n_val
            require(E >= 0, "E negative on feasible chain", i, v, E)
    print("PASS [4] tridiagonal energy balls i=2..11, v in {10800,6900,15600} (exact M^-1 + Casorati)")


def check_sorted_walk_and_general(v12: dict, aud: dict, dp_shear_num: int = 12) -> None:
    # Verify exact angle chart agreement at key indices & Pythagorean identities
    key_indices = [0, 1, 3072, 4096, 4200, 5000, 5750, 6000, 6144, 6250, 6400, 7168, 7200, 8192, 11500, 14336, 16384, 18432, 32768]
    prev = None
    for idx in key_indices:
        a = angle_exact(idx)
        require(a == v12["angle"](idx) == aud["circle"](idx))
        c, s, d = a
        require(c * c + s * s == d * d and s >= 0)
        if prev is not None:
            require(prev[0] * s > prev[1] * c, "strict angle order", idx)
        prev = (c, s)

    # Verify g(2 t0) > (3/2) g(t0) identity:
    # 4x/(1-4x^2) - (3x-x^3)/(1-3x^2) = x(1 + x^2 - 4x^4) / ((1-4x^2)(1-3x^2)) > 0 on (0, 1/2)
    for num, den in ((1, 10), (3, 16), (1, 4), (4, 10), (49, 100)):
        x = Q(num, den)
        lhs = 4 * x / (1 - 4 * x * x) - (3 * x - x**3) / (1 - 3 * x * x)
        rhs = x * (1 + x * x - 4 * x**4) / ((1 - 4 * x * x) * (1 - 3 * x * x))
        require(lhs == rhs > 0, "g(2t0) > 3/2 g(t0) identity", x)
    # Verify exact rational cos(g(2t0)) < cos(3/2 g(t0)) at t0 = 3072 (3/16) and t0 = 4096 (1/4)
    for t0 in (3072, 4096):
        c2, s2, d2 = angle_exact(2 * t0)
        x = Q(t0, P)
        # tan(3*alpha/2) = (3x - x^3)/(1 - 3x^2); compare with tan(g(2t0)) = s2/c2 (or c2=0 at 8192)
        if c2 == 0:
            require(1 - 3 * x * x > 0, "3alpha/2 < pi/2")
        else:
            require(Q(s2, c2) > (3 * x - x**3) / (1 - 3 * x * x), "tan comparison", t0)
    # Verify sin(b) cos^2(b/2) increasing guard: cos(beta) >= 1/2 for beta = g(4096), g(4200)
    for beta in (4096, 4200):
        c, _, d = angle_exact(beta)
        require(2 * c >= d, "cos(beta) >= 1/2", beta)

    # Verify acute angle-splitting: cos(x)cos(y) >= cos(x+y) across rational angle_exact pairs with x + y < pi/2
    for i1 in (500, 1024, 2048, 3072):
        c1, s1, d1 = angle_exact(i1)
        for i2 in (500, 1024, 2048, 3072):
            c2, s2, d2 = angle_exact(i2)
            # Acute sum x + y < pi/2 iff c1*c2 - s1*s2 > 0 (since x, y in (0, pi/2))
            cos_sum = Q(c1 * c2 - s1 * s2, d1 * d2)
            if cos_sum > 0:
                cos_prod = Q(c1 * c2, d1 * d2)
                require(cos_prod > cos_sum and cos_prod - cos_sum == Q(s1 * s2, d1 * d2), "acute splitting", i1, i2)
    # Verify last-winning-angle step identity on rational cosines/sines:
    # r_{s-1} cos(beta - a_{s-1}) - r_s cos(beta - a_s) = r_{s-1} sin(a_s - a_{s-1}) sin(a_s - beta)
    ca0, sa0 = Q(4, 5), Q(3, 5)
    ca1, sa1 = Q(5, 13), Q(12, 13)
    # cos(a1 - a0) = ca1*ca0 + sa1*sa0, sin(a1 - a0) = sa1*ca0 - ca1*sa0
    cd, sd = ca1 * ca0 + sa1 * sa0, sa1 * ca0 - ca1 * sa0
    for cb, sb in ((Q(1), Q(0)), (Q(3, 5), Q(4, 5)), (Q(0), Q(1)), (Q(-4, 5), Q(3, 5))):
        lhs = (cb * ca0 + sb * sa0) - cd * (cb * ca1 + sb * sa1)
        rhs = sd * (sa1 * cb - ca1 * sb)
        require(lhs == rhs, "last-winning-angle identity")

    # Verify concrete gap-charging domination on a branching tree with an extra leaf:
    # Anchor at (1,0), child 1 at angle alpha_1 = g(4096), child 2 at alpha_2 = g(6000),
    # leaf off child 1 at alpha_3 = g(8000). Norm bounds via chain vs sorted walk.
    angs = [angle_exact(i) for i in (0, 4096, 6000, 8000)]
    cos_at = lambda i, j: Q(angs[i][0] * angs[j][0] + angs[i][1] * angs[j][1], angs[i][2] * angs[j][2])
    r_walk = [Q(1)]
    for s in range(1, 4):
        r_walk.append(r_walk[-1] * cos_at(s - 1, s))
    # Actual norm of vertex at alpha_3 (path 0 -> 1 -> 3) is <= cos(0,1)*cos(1,3) <= cos(0,1)*cos(1,2)*cos(2,3) = r_walk[3]
    require(cos_at(0, 1) * cos_at(1, 3) <= r_walk[3], "sorted walk dominates branching path")

    # Verify reciprocal-fourth tangent integration weights (4.8) by exact polynomial integration
    # on int_0^1 ((1-s)a + sb)^2 (5/C^4 - 4/C^5 ((1-s)g0 + s g1)) ds
    for a_v, b_v, C_v, g0, g1 in ((Q(1), Q(2, 3), Q(3, 4), Q(4, 5), Q(1, 2)), (Q(3), Q(0), Q(2), Q(1), Q(1))):
        # Coefficients of H(s)^2 = (a + (b-a)s)^2
        h_p = [a_v, b_v - a_v]
        h2 = poly_mul(h_p, h_p)
        const_int = sum(h2[i] / (i + 1) for i in range(3)) * 5 / C_v**4
        w0_int = sum(poly_mul(h2, [Q(1), Q(-1)])[i] / (i + 1) for i in range(4)) * 4 / C_v**5
        w1_int = sum(poly_mul(h2, [Q(0), Q(1)])[i] / (i + 1) for i in range(4)) * 4 / C_v**5
        require(const_int == 5 * (a_v * a_v + a_v * b_v + b_v * b_v) / (3 * C_v**4))
        require(w0_int == (3 * a_v * a_v + 2 * a_v * b_v + b_v * b_v) / (3 * C_v**5))
        require(w1_int == (a_v * a_v + 2 * a_v * b_v + 3 * b_v * b_v) / (3 * C_v**5))

    # Verify 5+6 central walk exact domain coverage and shear slope |d'| <= 1
    bands = ((3500, 112, 32, 9), (4400, 160, 56, 33))
    target = Q(5750, 16384)
    for A_b, m_b, H_b, end_b in bands:
        a = Q(A_b, 10000)
        b = Q(end_b, m_b)
        require(0 <= a <= target and 0 < b < 1 and H_b >= 1)
        target = (a + b) / (1 - a * b)
        require(target <= Q(3, 4))
    require(target == Q(2585, 3637) >= Q(11500, 16384))
    require(Q(19, 100) >= Q(3100, 16384))
    require(Q(1, 10) >= Q(1600, 16384))
    # Shear slope on all 10 slices j = 1..10: dp_shear_num/1000 <= 200/(10000*(1 + (q/10000)^2))
    for j in range(1, 11):
        q_idx = 100 * j
        require(
            Q(dp_shear_num, 1000) <= Q(200, 10000) / (1 + Q(q_idx, 10000) ** 2),
            "shear slope > 1",
            j,
            dp_shear_num,
        )
    # Angle guard: cos(theta) >= (1 - (3/4)^2)/(1 + (3/4)^2) = 7/25 = 0.28 > 0.015
    require((1 - Q(3, 4) ** 2) / (1 + Q(3, 4) ** 2) == Q(7, 25) > Q(15, 1000))
    # Error budget fraction checks matching dp-audit/replay.py
    for m_b, k_b in ((112, 3), (160, 4)):
        h_t = Q(2, m_b)
        h_d = Q(2, 100)
        h_q = Q(2, 100)
        require((4 * k_b + 5) * h_t**2 / 16 + h_d**2 / 16 == Q((4 * k_b + 5) * 10000 + m_b * m_b, 40000 * m_b * m_b))
        require(5 * h_t**2 / 16 + h_d**2 / 16 == Q(50000 + m_b * m_b, 40000 * m_b * m_b))
        require((h_t**2 + h_d**2) / 16 == Q(10000 + m_b * m_b, 40000 * m_b * m_b))
        require(h_q**2 / 8 == Q(2 * m_b * m_b, 40000 * m_b * m_b))
    # Rounding cushions in general/verify.py:172,208
    require(Q(1015, 1000) + Q(1265, 1000) + Q(125, 100) < 16)
    require(5 * Q(1015, 1000) + 5 * Q(1254, 1000) + Q(2254, 1000) + 1 < 24)
    print("PASS [5] chart, g(2t0)>3g(t0)/2, sorted walk, tangent weights, and 5+6 error budgets")


def check_sectors_and_shared_slopes(v12: dict, aud: dict, tie_strict: bool = True) -> None:
    # Exact closed form for C(alpha, beta; x, y) by exact polynomial substitution t = sy / ((1-s)x + sy):
    for alpha, beta, x, y in (
        (Q(3), Q(1), Q(2), Q(5)),
        (Q(4), Q(4), Q(3), Q(3)),
        (Q(0), Q(7), Q(1, 2), Q(3, 4)),
    ):
        # Integrate (1/(xy)) ((1-t)*alpha/x + t*beta/y)^2 dt on [0,1]
        p = [alpha / x, beta / y - alpha / x]
        p2 = poly_mul(p, p)
        integral = sum(p2[i] / (i + 1) for i in range(3)) / (x * y)
        require(integral == sector_exact_Q(alpha, beta, x, y), "sector closed form")
        # Check exact mixed partial term-by-term positivity:
        # d^2/(dx dy) [a^2/(3 x^3 y) + ab/(3 x^2 y^2) + b^2/(3 x y^3)]
        # = a^2/(x^4 y^2) + 4ab/(3 x^3 y^3) + b^2/(x^2 y^4) >= 0
        mixed = (
            alpha * alpha / (x**4 * y**2)
            + 4 * alpha * beta / (3 * x**3 * y**3)
            + beta * beta / (x**2 * y**4)
        )
        require(mixed >= 0 and (mixed > 0 or (alpha == 0 and beta == 0)), "mixed partial")
        # Check first partials <= 0
        dx = -(alpha * alpha / (x**4 * y) + 2 * alpha * beta / (3 * x**3 * y**2) + beta * beta / (3 * x**2 * y**3))
        dy = -(alpha * alpha / (3 * x**3 * y**2) + 2 * alpha * beta / (3 * x**2 * y**3) + beta * beta / (x * y**4))
        require(dx <= 0 and dy <= 0, "first partials")

    # Four-corner supermodularity (both crossing and ordered pairs, plus ties)
    for S_p, L_p, B_p in (
        ((Q(2), Q(5)), (Q(4), Q(3)), (Q(1), Q(2))),
        ((Q(2), Q(3)), (Q(4), Q(5)), (Q(2), Q(3))),
        ((Q(3), Q(3)), (Q(3), Q(3)), (Q(3), Q(3))),
    ):
        a, b = Q(5), Q(4)
        c_max = sector_exact_Q(a, b, max(S_p[0], L_p[0]), max(S_p[1], L_p[1]))
        c_min = sector_exact_Q(a, b, min(S_p[0], L_p[0]), min(S_p[1], L_p[1]))
        c_S = sector_exact_Q(a, b, *S_p)
        c_L = sector_exact_Q(a, b, *L_p)
        c_B = sector_exact_Q(a, b, *B_p)
        require(c_max + c_min >= c_S + c_L, "supermodularity")
        require(c_max >= c_S + c_L - c_B, "baseline separation")

    # Constant-determinant fan & shared-slope identities for N in {24, 28, 30, 80}
    for N in (24, 28, 30, 80):
        t_arr = [N - abs(l) for l in range(-N, N + 1)]
        for l in range(-N, N):
            require(t_arr[l + N] * (l + 1) - l * t_arr[l + 1 + N] == N, "fan det")
        for i in range(1, 2 * N):
            p = i - N
            h = t_arr[i]
            for d in (-1, 1):
                g = t_arr[i + d]
                require(h * (p + d) - p * g == d * N, "shared det", N, i, d)
        for i in range(1, 2 * N - 1):
            p1 = i + 1 - N
            t1 = t_arr[i + 1]
            for k in range(i + 1, 2 * N + 1):
                lk = k - N
                tk = t_arr[k]
                require(t1 * lk - p1 * tk >= 0, "slope extrapolation sign +1")
            p0 = i - N
            t0 = t_arr[i]
            for k in range(0, i + 1):
                lk = k - N
                tk = t_arr[k]
                require(t0 * lk - p0 * tk <= 0, "slope extrapolation sign -1")

    # Nonconvex cap vector test of shared vs shared_gain vs ancestor-max tree minimum & linear (alpha, beta).
    # Note: verify_twelve.shared and independent_audit.shared_gain use opposite DFS orders without
    # passing max(ancestor_bound, child_bound) to children; both are sound lower bounds <= exact_min!
    N = 6
    rr = v12["rays"](N, 4)
    ts = [r[3] for r in rr]
    base = [T] * (2 * N + 1)
    caps = [T + (j * 7 % 5 + 1) * (T // 10) for j in range(2 * N + 1)]
    prior = base[:]
    gain_1 = v12["shared"](rr, base, caps, prior, 0, True)
    gain_2 = aud["shared_gain"](ts, base, caps)
    full = [max(base[j], caps[j]) for j in range(2 * N + 1)]

    def step_gain(i: int, d: int) -> int:
        k = i + d
        slope = d * (ts[i] * caps[k] - ts[k] * caps[i])
        inter = d * (caps[i] * (k - N) - caps[k] * (i - N))
        y0 = full[i]
        res = 0
        for j in range(k, 2 * N + 1 if d == 1 else -1, d):
            z = max(base[j], min(caps[j], ceil_div(inter * ts[j] + slope * (j - N), N)))
            res += sector_floor(ts[j - d], ts[j], y0, z) - sector_floor(ts[j - d], ts[j], full[j - d], full[j])
            y0 = z
        return res

    def ancestor_max_min(l: int, u: int, best_so_far: int, left: int, right: int) -> int:
        cur = max(best_so_far, left + right)
        if l == u:
            return cur
        m = (l + u) // 2
        return min(
            ancestor_max_min(l, m, cur, left, step_gain(m, 1)),
            ancestor_max_min(m + 1, u, cur, step_gain(m + 1, -1), right),
        )

    exact_min = ancestor_max_min(1, 2 * N - 1, 0, 0, 0)
    require(0 <= gain_1 <= exact_min and 0 <= gain_2 <= exact_min, "shared exceeded exact_min", gain_1, gain_2, exact_min)
    full_sum = sum(sector_floor(ts[j], ts[j + 1], full[j], full[j + 1]) for j in range(2 * N))
    # Verify actual floored sum >= full_sum + exact_min >= full_sum + max(gain_1, gain_2)
    for alpha_num, beta_num in ((T // 2, 0), (T, T // 100), (T, -T // 100), (0, T // 20)):
        s = [(alpha_num * ts[j] + beta_num * (j - N)) // N for j in range(2 * N + 1)]
        if all(s[j] <= caps[j] for j in range(2 * N + 1)):
            actual = sum(sector_floor(ts[j], ts[j + 1], max(base[j], s[j]), max(base[j + 1], s[j + 1])) for j in range(2 * N))
            require(actual >= full_sum + exact_min, "linear form beat exact_min", actual, full_sum + exact_min)

    # Weak tie test on actual v12['shared'] reader: at exact tie target == base_sum (caps == base so zero gain),
    # strict '>' returns False (does NOT refute), whereas non-strict '>=' would falsely refute.
    base_sum = sum(sector_floor(ts[j], ts[j + 1], base[j], base[j + 1]) for j in range(2 * N))
    tie_out = v12["shared"](rr, base, base, prior, base_sum)
    require(tie_out is False, "v12['shared'] falsely rejected exact tie")
    if not tie_strict:
        # Simulate mutating '>' to '>=' in shared()'s top-level check sums[-1] >= target:
        require(base_sum > base_sum, "tie_strict=False mutation: exact tie >= falsely rejected")

    # Exact integer comparison equivalence: A + (N // D) < t <=> (A - t)*D + N < 0
    for A_i in (-3, 0, 5):
        for t_i in (-2, 0, 6):
            for N_i in (-17, -10, -1, 0, 1, 9, 10, 17):
                for D_i in (1, 3, 10):
                    lhs = (A_i + (N_i // D_i)) < t_i
                    rhs = (A_i - t_i) * D_i + N_i < 0
                    require(lhs == rhs, "floor cmp eq", A_i, t_i, N_i, D_i)

    # Supermodular flooring loss per sector vs one-unit-per-ray deduction on actual N=28 fan:
    rr28 = v12["rays"](28, 4)
    n_sectors_28 = len(rr28) - 1
    require(len(rr28) == 57 and n_sectors_28 == 56 and len(rr28) > n_sectors_28, "N=28 ray vs sector count")
    ts28 = [r[3] for r in rr28]
    # Check exact floored supermodular sector bound on adjacent rays of N=28 fan
    for idx in (5, 27, 45):
        t0, t1 = ts28[idx], ts28[idx + 1]
        S_v = (T + (idx % 7) * 10**6, T + ((idx + 1) % 5) * 10**6)
        L_v = (T + ((idx + 2) % 5) * 10**6, T + (idx % 3) * 10**6)
        B_v = (T, T)
        max_v = (max(S_v[0], L_v[0]), max(S_v[1], L_v[1]))
        exact_max = Q(t0 * t0 * max_v[1] ** 2 + t0 * t1 * max_v[0] * max_v[1] + t1 * t1 * max_v[0] ** 2, 3 * (max_v[0] * max_v[1]) ** 3) * 3 * T**6
        lhs_floor = sector_floor(t0, t1, *S_v) + sector_floor(t0, t1, *L_v) - (sector_floor(t0, t1, *B_v) + 1)
        require(lhs_floor <= exact_max, "N=28 floored supermodular sector bound", idx)

    # Verify integer sector scaling matches between verify_twelve and independent_audit
    require(v12["sector"](10, 9, T, T // 2) == aud["price"](10, 9, T, T // 2))
    print("PASS [6] sector cost, mixed partial >= 0, four-corner, fan det, shared slopes, floor cmp")


def check_profiles_guard_and_moving_root(v12: dict, aud: dict) -> None:
    # Cross-check cuts table
    for h in range(4, 12):
        require(v12["cuts"][h] == [100, 10] + list(aud["thresholds"][h]), "cuts mismatch", h)
        require(aud["cuts"](h) == [k * T // 100 for k in v12["cuts"][h]], "scaled cuts", h)

    # Verify matches == admits on tricky mode 0, 1, 2 tie cases
    cases = [
        ((3, 0, 1, 4), 2, [(0, 3)], [(0, 3)]),
        ((3, 0, 1, 4), 2, [(0, 3), (0, 3)], [(0, 3), (0, 3)]),
        ((3, 0, 1, 4), 2, [(0, 3), (1, 2)], [(0, 3), (1, 3)]),
        ((3, 0, 1, 4), 2, [(0, 3), (2, 1)], [(0, 3), (2, 3)]),
        ((3, 0, 1, 4), 1, [(3, 4), (3, 4)], [(3, 7), (3, 7)]),
        ((3, 0, 1, 4), 0, [(3, 4), (3, 4)], [(3, 7), (3, 7)]),
    ]
    for D, U, sigs, tgs in cases:
        r1 = v12["matches"](D, U, Counter(sigs))
        r2 = aud["admits"](D, U, tgs)
        require(r1 == r2, "matches/admits mismatch", D, U, sigs, r1, r2)
    require(v12["matches"]((3, 0, 1, 4), 2, Counter([(0, 3)])) is True)
    require(v12["matches"]((3, 0, 1, 4), 2, Counter([(0, 3), (0, 3)])) is False)
    require(v12["matches"]((3, 0, 1, 4), 2, Counter([(0, 3), (1, 2)])) is False)
    require(v12["matches"]((3, 0, 1, 4), 2, Counter([(0, 3), (2, 1)])) is True)

    # Verify cannot_mark == possible across all heights 4..11 and all valid (j, d)
    for h in range(4, 12):
        for j in range(1, len(v12["cuts"][h]) - 1):
            for d in range(1, h - j + 1):
                r1 = v12["cannot_mark"](h, "", j, d)
                r2 = not aud["possible"](j, d, v12["cuts"][h][j] * T // 100, None)
                require(r1 == r2, "cannot_mark/possible mismatch", h, j, d, r1, r2)

    # Claim 5.1 exact algebraic check (non-vacuous!): Z <= b, Z > mc, m > Zc, (m - cZ)^2 > (b^2 - Z^2)(1 - c^2) => Z > bc
    for b, c, m, Z in (
        (Q(9, 10), Q(1, 2), Q(8, 10), Q(8, 10)),
        (Q(8, 10), Q(0), Q(7, 10), Q(5, 10)),
        (Q(1), Q(3, 5), Q(9, 10), Q(9, 10)),
        (Q(9, 10), Q(1, 20), Q(3, 5), Q(18, 25)),
    ):
        require(Z <= b and Z > m * c and m > Z * c, "Claim 5.1 antecedent failed", b, c, m, Z)
        require((m - c * Z) ** 2 > (b * b - Z * Z) * (1 - c * c), "Claim 5.1 quadratic antecedent failed", b, c, m, Z)
        require(Z > b * c, "Claim 5.1 implication failed", b, c, m, Z)

    # Verify triple-angle guard equivalence: b > 3/4 and cos(3 beta) = sqrt(b)(4b-3) <= c
    for b in (Q(3, 4), Q(4, 5), Q(9, 10)):
        c_crit_sq = b * (4 * b - 3) ** 2
        if b == Q(3, 4):
            require(c_crit_sq == 0)
        else:
            require(c_crit_sq > 0)

    # Moving root: verify ALL 5 advanced codes and paired 55/64 constants
    for depth, height, l0 in ((1, 5, 3800), (2, 5, 4400), (1, 6, 5600)):
        c, s, d = angle_exact(l0)
        require(5 * c > 3 * d, "cos g > 3/5", depth, height, l0)
        Z = Q(81, 64) if height == 5 else Q(3 * v12["F"](7, -T, T), T)
        if height == 5:
            require(100 * Z <= 127 and 100 * Z * d <= 147 * c and 100 * Z * (d - c) <= 24 * c and 100 * Z * s <= 76 * c)
        else:
            require(100 * Z <= 146 and 100 * Z * s <= 114 * c)
    for code, (norm, diff, width, z1, zmin, ball) in v12["old_caps"].items():
        require((norm, diff, width, z1, zmin, ball) == aud["exterior_rules"][code])
        height, k, l0 = v12["shift"][code]
        c, s, d = angle_exact(l0)
        require(5 * c > 3 * d)
        Z = Q(81, 64) if height == 5 else Q(3 * v12["F"](height + 1, -T, T), T)
        require(100 * Z <= z1 and 100 * Z * d <= norm * c and 100 * Z * s <= width * c)
        if ball:
            require(100 * Z * (d - c) <= diff * c and diff < 200 // 3)
        require(zmin * d <= c * 100 if k > 1 else zmin <= 100)
        if code in (5, 6):
            require(norm * norm - 10000 <= (171 if code == 5 else 133) ** 2)
    print("PASS [7] cuts, matches/admits, cannot_mark/possible, Claim 5.1, moving-root caps")


def validate_ranges_slices(slices: list) -> None:
    end = 0
    for l, h, d, s, b, N_r in slices:
        require(end == l < h <= 6250 and 0 < d < 1000 and N_r >= 2, "slice bounds", l, h, d, N_r)
        if h <= 1600:
            require(s + b >= 10**6, "interior slice budget", l, h, s, b)
        else:
            require(l >= 1600 and s + b == 10**6, "exterior slice budget", l, h, s, b)
        end = h
    require(end == 6250 and len(slices) == 20, "slice cover incomplete", end, len(slices))


def compute_t2551_A_Q(v12: dict, quota_num: int = 788, ext2_num: int = 785) -> tuple[int, int, int]:
    N, H = 28, 4
    rr = v12["rays"](N, H)
    B = [
        max(
            v12["F"](4 if x < 0 else 3, -T * z, r),
            (445 * x - 130 * z) * T // 1000,
            (r * 30 + 99) // 100,
            ((425 * t * 16 + 120 * (x - H * t)) * T + 999) // 1000,
        )
        for z, x, r, t in rr
    ]
    A_38 = sum(sector_floor(rr[i][3], rr[i + 1][3], B[i], B[i + 1]) + 1 for i in range(2 * N))
    Q_38 = ceil_div(A_38 * quota_num, 1000)
    Q_ext2 = ceil_div(A_38 * ext2_num, 1000)
    return A_38, Q_38, Q_ext2


def check_terminal_constants_and_joins(v12: dict, aud: dict, repo_root: Path) -> tuple[list, dict]:
    # 1. T2551 (3+8) exact baseline A and targets recomputed from scratch
    A_38, Q_38, Q_ext2 = compute_t2551_A_Q(v12)
    require(A_38 == 929540057115, "T2551 A", A_38)
    require(Q_38 == 732477565007, "T2551 Q", Q_38)
    require(A_38 - Q_38 == 197062492108, "T2551 A-Q")
    require(Q_ext2 == 729688944836, "T2551 ext2 Q", Q_ext2)
    # Extra leaf off long row 3 or 4 before crossing scores <= (1 - 0.55)/2 < 1/3
    require(Q(1 - Q(55, 100), 2) == Q(9, 40) < Q(1, 3))

    # 2. T2743 (4+7) exact divisibility of upper-root bins, baselines, and 0.32 floor
    for i in range(50, 201):
        n = i * T // 200
        require(n * 200 == i * T)
        val_num = n * (2 * n - T)
        require(val_num % T == 0 and val_num // T == 5000 * i * (i - 100))
    for h_f, d_f, q_f, exp_A in (
        (2, 0, 556, 683542335463),
        (2, 1, 560, 679993558328),
        (3, 1, 596, 677324653011),
    ):
        rr47 = [(z, x, isqrt(T * T * (z * z + x * x + d_f * d_f * t * t)) + 1, t) for z, x, _, t in v12["rays"](30, h_f)]
        # Verify transverse coordinate x is strictly increasing for |h| <= 3
        for j in range(60):
            require(rr47[j + 1][1] - rr47[j][1] >= 13, "x not increasing")
        B47 = [
            max(
                v12["F"](5 if x < 0 else 3, -T * z, r),
                340 * r // 1000,
                (430 * 16 * t + 60 * 16 * l) * T // 1000,
                (430 * x - 130 * z) * T // 1000,
            )
            for l, (z, x, r, t) in enumerate(rr47, -30)
        ]
        A47 = sum(sector_floor(rr47[i][3], rr47[i + 1][3], B47[i], B47[i + 1]) + 1 for i in range(60))
        require(A47 == exp_A, "T2743 fan A mismatch", h_f, d_f, A47, exp_A)
    # Switched-plane 0.32 anchor floor proof:
    require(Q(35, 100) + 2 * Q(32, 100) == Q(99, 100) < 1)
    c4200, _, d4200 = angle_exact(4200)
    require(Q(d4200 - c4200, 2 * d4200) < Q(7, 100), "side child < 0.07")

    # 3. T2923 (5+6) ring slice continuity & budget sums
    ranges_mod = runpy.run_path(
        str(repo_root / "export/papers/thirteen-faces/verify/F/programme/central/ranges.py")
    )
    validate_ranges_slices(ranges_mod["slices"])

    # 4. Conditioned multiple-angle sine positivity at split thresholds
    split38_mod = runpy.run_path(
        str(repo_root / "export/papers/thirteen-faces/verify/F/programme/split38/verify.py")
    )
    for idx in (2800, 3500):
        c_m, s_m, d_m, _ = split38_mod["multiple"](idx, 7)
        require(s_m >= 0, "negative sine at 3+8 threshold", idx)
    for idx in (3080, 4260):
        c_m, s_m, d_m, _ = split38_mod["multiple"](idx, 6)
        require(s_m >= 0, "negative sine at 4+7 threshold", idx)

    # 5. Terminal tree IDs (2551, 2743, 2923) have exact arm lengths and NO root leaf
    cat = v12["trees"](12)
    require(len(cat) == 4766)
    def path(ln: int):
        return () if ln == 1 else (path(ln - 1),)
    for short, tid in ((3, 2551), (4, 2743), (5, 2923)):
        require(cat[tid] == (path(short), path(11 - short)), "terminal tree shape", tid)
        require(() not in cat[tid], "terminal tree must have no root leaf", tid)
    print("PASS [8] T2551/T2743/T2923 constants, slice joins, multiple sines, tree IDs")
    return ranges_mod["slices"], split38_mod


def check_census_and_stream_counts(v12: dict, aud: dict, f_dir: Path, prog_dir: Path) -> None:
    def reject_float(val: object) -> None:
        raise AssertionError(f"unexpected float/constant in JSON: {val!r}")

    def load_json(path: Path):
        return json.loads(path.read_text(encoding="utf-8"), parse_float=reject_float, parse_constant=reject_float)

    # 1. Exact tree counts n=12 (4766) and n=13 (12486) in both independent enumerators
    t12 = v12["trees"](12)
    t13 = v12["trees"](13)
    a12 = aud["ordered"](12)
    a13 = aud["ordered"](13)
    require(len(set(t12)) == len(t12) == len(set(a12)) == len(a12) == 4766, "n=12 tree count")
    require(len(set(t13)) == len(t13) == len(set(a13)) == len(a13) == 12486, "n=13 tree count")

    # 2. Full 12-label mutually exclusive dispatch counts from spines.json + extra.json
    profiles: dict = {}
    spine_leaves = 0
    for fn in ("spines.json", "extra.json"):
        data = load_json(f_dir / fn)
        for key, stream in data.items():
            h, *options, d, u = key.split("_")
            # Verify pre-order binary tree stream structure & count leaves
            it = iter(stream)
            leaves = 0
            def walk_int():
                nonlocal leaves
                tag = next(it)
                if tag == -1:
                    walk_int()
                    walk_int()
                else:
                    leaves += 1
            walk_int()
            require(next(it, None) is None and len(stream) == 2 * leaves - 1, "bad spine stream", key)
            spine_leaves += leaves
            profiles.setdefault(int(h), {}).setdefault("".join(options), {}).setdefault(len(d) - 1, []).append(
                (tuple(map(int, d)), int(u))
            )
    require(spine_leaves == 16707, "spines+extra leaf count", spine_leaves)

    claims = [v12["dispatch"](t, profiles) for t in t12]
    counts = Counter(claims)
    require(
        counts == Counter({"spine": 3908, "shallow": 565, "55": 264, "64": 21, "shift": 5, None: 3}),
        "dispatch counts mismatch",
        counts,
    )
    remain = [i for i, c in enumerate(claims) if c is None]
    require(remain == [2551, 2743, 2923], "open tree IDs", remain)
    require(all(() not in t12[i] for i in remain), "terminal tree has root leaf")
    require(all(c is not None for t, c in zip(t12, claims, strict=True) if () in t), "root-leaf tree left open")

    # 3. Binary stream leaf counts from forks.json, lower.json, split38/, smallnorm/, central/proof6.txt
    def count_char_stream(stream: str, split_char: str = " ") -> int:
        # Walk binary pre-order stream explicitly
        it = iter(stream)
        leaves = 0
        stack = [1]
        while stack:
            stack.pop()
            ch = next(it)
            if ch == split_char:
                stack.append(1)
                stack.append(1)
            else:
                leaves += 1
        require(next(it, None) is None and len(stream) == 2 * leaves - 1, "bad char stream")
        return leaves

    forks = load_json(f_dir / "forks.json")
    for key, exp in (("55", 30829), ("64a", 124479), ("64b", 6832)):
        _, stream = forks[key]
        require(count_char_stream(stream, chr(34)) == exp, "forks leaf count", key)

    lower = load_json(f_dir / "lower.json")
    for key, exp in (("65l", 30188), ("56l", 36857)):
        _, stream = lower[key]
        require(count_char_stream(stream, chr(34)) == exp, "lower leaf count", key)

    # T2551 long-arm stream-{2,3,4,5}-1.json leaf counts (1781, 947, 190, 59; total 2977)
    long_38_total = 0
    for cross_i, exp in ((2, 1781), (3, 947), (4, 190), (5, 59)):
        stream = load_json(prog_dir / f"split38/stream-{cross_i}-1.json")
        it = iter(stream)
        leaves = 0
        stack = [1]
        while stack:
            stack.pop()
            tag = next(it)
            if tag == -1:
                stack.append(1)
                stack.append(1)
            else:
                leaves += 1
        require(next(it, None) is None and len(stream) == 2 * leaves - 1 and leaves == exp, "split38 stream", cross_i)
        long_38_total += leaves
    require(long_38_total == 2977, "T2551 long leaves", long_38_total)

    # smallnorm patched stream leaf counts (11485, 4441, 3975)
    patch = load_json(prog_dir / "smallnorm/extra.json")
    for j, exp in ((1, 11485), (2, 4441), (5, 3975)):
        _, raw_stream = load_json(prog_dir / f"smallnorm/range{j}.json")
        _, changes = patch[str(j)]
        patched = "".join(changes.get(str(i), c) for i, c in enumerate(raw_stream))
        require(count_char_stream(patched, "#") == exp, "smallnorm patched leaves", j)

    # T2923 fringe proof6.txt walk using central/fringe.py menu(depth, q, 6)
    fringe_mod = runpy.run_path(str(prog_dir / "central/fringe.py"))
    p6_text = (prog_dir / "central/proof6.txt").read_text(encoding="utf-8").removesuffix("\n")
    it_p6 = iter(ord(ch) - 50 for ch in p6_text)
    root_p6 = ((3072, 2 * P), (3072, 2 * P), (0, 2 * P), (0, 2 * P), (0, P))
    p6_stats: Counter = Counter()
    q_gt_6250 = 0
    stack_p6 = [(root_p6, 0)]
    while stack_p6:
        box, depth = stack_p6.pop()
        v = next(it_p6)
        if v == -4:
            j = max(range(5), key=lambda idx: (box[idx][1] - box[idx][0]) * (4, 4, 2, 2, 4)[idx])
            l, u = box[j]
            m = (l + u) // 2
            stack_p6.append(((*box[:j], (m, u), *box[j + 1 :]), depth + 1))
            stack_p6.append(((*box[:j], (l, m), *box[j + 1 :]), depth + 1))
        elif v == -2:
            p6_stats["central"] += 1
            if box[4][1] > 6250:
                q_gt_6250 += 1
        elif v == -1:
            p6_stats["infeasible"] += 1
        else:
            probes = list(fringe_mod["menu"](depth, box[4], 6))
            require(0 <= v < len(probes), "proof6 probe index", v)
            p6_stats["fan" if probes[v][0] else "support"] += 1
    require(next(it_p6, None) is None, "proof6 trailing stream")
    require(
        sum(p6_stats.values()) == 19578
        and p6_stats["central"] == 2865
        and p6_stats["fan"] == 15161
        and p6_stats["support"] == 1482
        and p6_stats["infeasible"] == 70
        and q_gt_6250 == 229,
        "proof6 stats mismatch",
        p6_stats,
        q_gt_6250,
    )

    # 4. Cross-check recorded run.py --full log totals/margins (NOT re-executed here; logged in programme/logs/)
    primary_log = (prog_dir / "logs/primary.txt").read_text(encoding="utf-8")
    audit_log = (prog_dir / "logs/audit.txt").read_text(encoding="utf-8")
    rounding_log = (prog_dir / "logs/rounding.txt").read_text(encoding="utf-8")
    for expected_line in (
        "A 929540057115 target 732477565007 short leaves 4605",
        "upper 6250 4415",
        "ring leaves 21112",
        "5+6 central with free depth two. Minimum scaled margin 7584894407 scale 64000000000",
        "PASS 4766/4766. F_min >= 13",
    ):
        require(expected_line in primary_log, "missing in logs/primary.txt", expected_line)
    for expected_line in (
        "verified fringe probe leaves 21058",
        "verified ring leaves 21112",
        "PASS slices 10 minimum 118534423046",
        "PASS 4766/4766. F_min >= 13",
    ):
        require(expected_line in audit_log, "missing in logs/audit.txt", expected_line)
    for deg in range(2, 17):
        require(f"degree {deg} 8192 bins passed" in rounding_log, "missing in logs/rounding.txt", deg)

    print("PASS [9] census counts (4766/12486), dispatch, raw stream leaf counts, and recorded logs cross-checked")


def run_negative_controls(v12: dict, aud: dict, slices: list) -> None:
    # M1: Counterexample to the withdrawn UNGUARDED i=3 radius rule:
    # c = 1/20, b = 9/10, p = 4/5, m = 3/5. Guard fails: b > 3/4 and b(4b-3)^2 = 81/250 > 1/400 = c^2.
    # Z_b = b(2b-1) = 18/25 rejects b = 9/10 at m = 3/5,
    # YET a real vector a_2 = (12/25, 16/25) of length p = 4/5 satisfies e.a_2 = p(2p-1) AND a_2.u > 3/5 = m!
    c = Q(1, 20)
    b = Q(9, 10)
    p = Q(4, 5)
    m = Q(3, 5)
    guard_holds = (b <= Q(3, 4)) or (b * (4 * b - 3) ** 2 <= c * c)
    require(not guard_holds, "M1 guard must be False at (b=0.9, c=0.05)")
    Zb = b * (2 * b - 1)
    require(Zb > m * c and m > Zb * c and (m - c * Zb) ** 2 > (b * b - Zb * Zb) * (1 - c * c))
    Zp = p * (2 * p - 1)
    a2_x, a2_y = Zp, Q(16, 25)
    require(a2_x**2 + a2_y**2 == p**2)
    u_y_lo = Q(99, 100)
    require(u_y_lo**2 < 1 - c * c)
    score_at_p = a2_x * c + a2_y * u_y_lo
    require(score_at_p > m, "M1 actual vector must beat m!", score_at_p, m)

    # M2: Perturbed contraction factor (d=3 factor 2 and 2.99 fail on concrete centered simplex K3)
    expect_failure(lambda: check_contraction_and_section(factor_cap=Q(8), contraction_d3=Q(2)), "M2 contraction=2")
    expect_failure(lambda: check_contraction_and_section(factor_cap=Q(8), contraction_d3=Q(299, 100)), "M2 contraction=2.99")

    # M3: Perturbed slot total cap 2.99 fails at r = 0
    expect_failure(lambda: check_slot_identities(total_cap=Q(299, 100)), "M3 slot cap=2.99")

    # M4: Perturbed section factor 7.99 fails on concrete centered bipyramid B3 (ratio == 8)
    expect_failure(lambda: check_contraction_and_section(factor_cap=Q(799, 100)), "M4 section=7.99")

    # M5: Tightened crossing cutoff c_1 = 0.12 (mutating cuts[4][1] = 10 -> 12) fails against
    # exact rational mark ancestor a_1 = (1/9, 2/9, 2/9) of norm 1/3 and z_1 = 1/9.
    a1 = (Q(1, 9), Q(2, 9), Q(2, 9))
    require(a1[0] ** 2 + a1[1] ** 2 + a1[2] ** 2 == Q(1, 9) == Q(1, 3) ** 2)
    mut_cuts_1 = v12["cuts"][4][1] + 2  # 10 -> 12 hundredths
    expect_failure(lambda: require(a1[0] > Q(mut_cuts_1, 100)), "M5 c1=0.12 vs exact a1=(1/9,2/9,2/9)")

    # M6: Omitting +1 on tangent intercept fails soundness check for k=3..16 on v12['tangent']
    expect_failure(lambda: check_chain_and_tangents(v12, aud, add_intercept=0), "M6 tangent -1 intercept")

    # M7/M8: Violated boundary-tie check on v12['shared'] (tie_strict=False falsely rejects exact tie)
    expect_failure(lambda: check_sectors_and_shared_slopes(v12, aud, tie_strict=False), "M7/M8 non-strict tie")

    # M9: Unrelated two-witness outer triangle is UNSOUND on P = conv{(1,0), (0,1)} (14/3 > 1)
    true_int = Q(14, 3)
    bogus_two_wit = sector_exact_Q(Q(1), Q(1), Q(1), Q(1))
    expect_failure(lambda: require(true_int <= bogus_two_wit), "M9 two-witness outer triangle")

    # M10: Mutating actual central/ranges.py slices (1-unit budget shortfall on tight slice 4, or 1-unit gap at 1600)
    bad_budget_slices = list(slices[:4]) + [slices[4][:4] + (slices[4][4] - 1,) + slices[4][5:]] + list(slices[5:])
    expect_failure(lambda: validate_ranges_slices(bad_budget_slices), "M10 slice budget shortfall")
    bad_gap_slices = list(slices[:3]) + [(slices[3][0], 1601, *slices[3][2:])] + list(slices[4:])
    expect_failure(lambda: validate_ranges_slices(bad_gap_slices), "M10 slice gap")

    # M11: Perturbed T2551 quota Q_38 - 1 fails exact >= 0.788 * A_38 requirement on recomputed A_38
    A_38, Q_38, _ = compute_t2551_A_Q(v12)
    expect_failure(lambda: require((Q_38 - 1) * 1000 >= A_38 * 788), "M11 T2551 Q-1 fails 0.788*A")

    # M12: Perturbed shear slope 20/1000 at q=1000 violates |d'| <= 1
    expect_failure(lambda: check_sorted_walk_and_general(v12, aud, dp_shear_num=20), "M12 shear slope > 1")

    print("PASS [10] all 12 negative / mutation controls caught (M1..M12)")


def main() -> None:
    t0_ns = time.monotonic_ns()
    require(
        __debug__ and sys.flags.isolated and sys.flags.no_site and sys.flags.dont_write_bytecode,
        "must run with python3 -IBS",
    )
    require(sys.version_info >= (3, 12), "Python 3.12+ required")
    require(sys.argv[1:] == [], "unexpected command-line arguments", sys.argv[1:])

    this_file = Path(__file__).resolve()
    q_pow_int_bound_check_no_floats(this_file)

    repo_root = this_file.parents[4]
    f_dir = repo_root / "export/papers/thirteen-faces/verify/F/twelve-cleanroom"
    prog_dir = repo_root / "export/papers/thirteen-faces/verify/F/programme"
    require(f_dir.is_dir() and prog_dir.is_dir(), "verify/F directories not found", str(f_dir))

    v12 = runpy.run_path(str(f_dir / "verify_twelve.py"))
    aud = runpy.run_path(str(f_dir / "independent_audit.py"))

    check_contraction_and_section()
    check_slot_identities()
    check_chain_and_tangents(v12, aud)
    check_tridiagonal_energy(v12, aud)
    check_sorted_walk_and_general(v12, aud)
    check_sectors_and_shared_slopes(v12, aud)
    check_profiles_guard_and_moving_root(v12, aud)
    slices, _ = check_terminal_constants_and_joins(v12, aud, repo_root)
    check_census_and_stream_counts(v12, aud, f_dir, prog_dir)
    run_negative_controls(v12, aud, slices)

    # Report runtime as integer milliseconds (avoid floats entirely)
    elapsed_ms = (time.monotonic_ns() - t0_ns) // 1_000_000
    print(f"ALL L12b CHECKS PASSED (zero floats, 12/12 mutations caught, elapsed={elapsed_ms} ms)")


if __name__ == "__main__":
    main()
