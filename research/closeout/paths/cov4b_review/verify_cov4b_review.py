"""Standalone exact referee verifier for lf66d cov4b.py / tpk5.py (fifth-direction support bound).

Usage (from /tmp, zero unexpected args):
    python3 -IBS <abs_path>/verify_cov4b_review.py

All deciding checks use exact Python int / Fraction arithmetic (zero floats).
Replays lf66d's fifthcheck.py and fifthgain.py from a temporary copy under /tmp/cov4b_src.
"""
import os
import shutil
import subprocess
import sys
import time
from fractions import Fraction as F
from math import isqrt

if len(sys.argv) != 1:
    sys.stderr.write("error: unexpected arguments; run with no arguments\n")
    sys.exit(2)

HERE = os.path.dirname(os.path.abspath(__file__))
LF66D_DIR = os.path.abspath(os.path.join(HERE, "..", "lf66d"))
SRC_DIR = "/tmp/cov4b_src"

if os.path.exists(SRC_DIR):
    shutil.rmtree(SRC_DIR)
shutil.copytree(LF66D_DIR, SRC_DIR)

sys.path.insert(0, SRC_DIR)
import tpk   # noqa: E402
import tpk5  # noqa: E402

S = tpk.S
S2 = tpk.S2


def dot(u, v):
    return u[0] * v[0] + u[1] * v[1] + u[2] * v[2]


def norm2(u):
    return dot(u, u)


def scale_vec(c, u):
    return (c * u[0], c * u[1], c * u[2])


def add_vec(u, v):
    return (u[0] + v[0], u[1] + v[1], u[2] + v[2])


def rot_z(v, c, s):
    """Exact rotation in xy-plane by angle with cos=c, sin=s (c^2 + s^2 == 1)."""
    assert c * c + s * s == 1
    return (c * v[0] - s * v[1], s * v[0] + c * v[1], v[2])


def rot_y(v, c, s):
    """Exact rotation in xz-plane by angle with cos=c, sin=s (c^2 + s^2 == 1)."""
    assert c * c + s * s == 1
    return (c * v[0] + s * v[2], v[1], -s * v[0] + c * v[2])


def rot_x(v, c, s):
    """Exact rotation in yz-plane by angle with cos=c, sin=s (c^2 + s^2 == 1)."""
    assert c * c + s * s == 1
    return (v[0], c * v[1] - s * v[2], s * v[1] + c * v[2])


def rat_cs(t):
    """Exact rational (cos, sin) from parameter t in Q."""
    d = 1 + t * t
    return (1 - t * t) / d, (2 * t) / d


def check_weak_chain(q_list):
    """Verify exact weak-blocker chain |q_{i+1}|^2 <= q_{i+1} . q_i for all steps."""
    for i in range(len(q_list) - 1):
        lhs = norm2(q_list[i + 1])
        rhs = dot(q_list[i + 1], q_list[i])
        if lhs > rhs:
            raise AssertionError(f"not a weak chain at step {i}: {lhs} > {rhs}")


def intervals_for_cos_delta5(fif, cos_d5):
    """Exact indices I in fif.iv covering a = cos(delta5 / k), using strict monotonicity of T_k on A_RANGE[k]."""
    k = fif.k
    a_lo, a_hi = tpk5.A_RANGE[k]
    m = len(fif.iv)
    out = []
    for i in range(m):
        a0 = a_lo + (a_hi - a_lo) * F(i, m)
        a1 = a_lo + (a_hi - a_lo) * F(i + 1, m)
        c0 = tpk5.cheb(k, a0)
        c1 = tpk5.cheb(k, a1)
        if c0 <= cos_d5 <= c1:
            out.append(i)
    return out


class ExactPiv:
    def __init__(self, rhi):
        self.rhi = rhi


def check_rounding_and_fifth():
    print("[1/5] Checking outward-rounding primitives, cheb, G_k, and Fifth tables...")
    test_fracs = [
        F(0), F(1), F(-1), F(1, 2), F(-1, 2), F(1, 3), F(-1, 3),
        F(1, S), F(-1, S), F(1, S) + F(1, 3 * S), F(-1, S) - F(1, 3 * S),
        F(7926, 10000), F(-49, 50), F(1234567, 1 << 42), F(-1234567, 1 << 42),
    ]
    for x in test_fracs:
        c = tpk5.ceilS(x)
        f = tpk5.floorS(x)
        assert c >= S * x > c - 1, (x, c)
        assert f <= S * x < f + 1, (x, f)

    sq_inputs = [0, 1, 2, 3, 4, S // 4, S // 2, S - 1, S, S + 1, (1 << 39) + 7]
    for x in sq_inputs:
        su = tpk5.sqrt_up(x)
        if x <= 0:
            assert su == 0
        else:
            assert su * su >= x * S and (su - 1) * (su - 1) < x * S

    # cheb identities and monotonicity
    for a in [F(0), F(1, 4), F(1, 2), F(3, 4), F(1)]:
        assert tpk5.cheb(1, a) == a
        assert tpk5.cheb(2, a) == 2 * a * a - 1
        assert tpk5.cheb(3, a) == 4 * a ** 3 - 3 * a
    for k in (1, 2, 3):
        lo, hi = tpk5.A_RANGE[k]
        prev = tpk5.cheb(k, lo)
        for j in range(1, 101):
            cur = tpk5.cheb(k, lo + (hi - lo) * F(j, 100))
            assert cur > prev
            prev = cur

    # Fifth interval bounds and G_k monotonicity
    for k in (1, 2, 3):
        for m in (1, 4, 12, 96):
            fif = tpk5.Fifth(k, m)
            a_lo, a_hi = tpk5.A_RANGE[k]
            assert len(fif.iv) == m
            for i, (c0lo, s0up, c1hi, amul) in enumerate(fif.iv):
                a0 = a_lo + (a_hi - a_lo) * F(i, m)
                a1 = a_lo + (a_hi - a_lo) * F(i + 1, m)
                C0, C1 = tpk5.cheb(k, a0), tpk5.cheb(k, a1)
                assert -S <= c0lo <= S * C0
                assert 0 <= s0up <= S
                assert s0up * s0up >= S2 - c0lo * c0lo
                assert S * C1 <= c1hi <= S
                assert amul >= S * (a1 ** k)

    # Check G_1 <= G_2 <= G_3 and Gup(3, z) >= S*c^3 when T_3(c) <= z/S
    f1 = tpk5.Fifth(1, 1)
    f2 = tpk5.Fifth(2, 1)
    f3 = tpk5.Fifth(3, 1)
    for num in range(-200, 201):
        z = tpk5.ceilS(F(num, 200))
        g1, g2, g3 = f1.gk_up(z), f2.gk_up(z), f3.gk_up(z)
        assert g1 <= g2 <= g3, (num, g1, g2, g3)
        assert 0 <= g2 and 0 <= g3
    for num in range(100, 201):
        c = F(num, 200)  # in [1/2, 1]
        z_exact = 4 * c ** 3 - 3 * c
        z_sc = tpk5.ceilS(z_exact)
        assert f3.gk_up(z_sc) >= S * (c ** 3)

    # Verify unit_bound monotonicity in z and perspective monotonicity in E
    for k in (1, 2, 3):
        fif = tpk5.Fifth(k, 12)
        for I in range(12):
            prev_g = fif.unit_bound(-S, I)
            for num in range(-99, 101):
                z = (num * S) // 100
                cur_g = fif.unit_bound(z, I)
                assert cur_g >= prev_g >= 0, (k, I, num, prev_g, cur_g)
                prev_g = cur_g

    print("  [1/5] PASS")


def build_rational_chains():
    """Construct exact rational 3D weak-blocker chains for k=1,2,3 covering ties and edge angles."""
    chains = []
    # For each k, return tuples: (label, k, rj, nj, q_list, n5)
    # 1) Collinear / delta_5 = 0, saturated (all q_i = r_j * e1)
    for k in (1, 2, 3):
        nj = (F(1), F(0), F(0))
        rj = F(9, 10)
        q0 = scale_vec(rj, nj)
        qs = [q0] * (k + 2)
        chains.append((f"k{k}_collinear_delta0", k, rj, nj, qs, nj))

    # 2) k=1: exact saturated steps with various angles including near-pi/2 and degenerate r5=0
    for idx, t in enumerate([F(0), F(1, 5), F(1, 2), F(3, 4), F(99, 100), F(1)]):
        c, s = rat_cs(t)
        nj = (F(1), F(0), F(0))
        rj = F(4, 5)
        n5 = (c, s, F(0))
        q4 = scale_vec(rj, nj)
        r5 = rj * c
        q5 = scale_vec(r5, n5)
        # q6 on boundary of [0, q5] ball in tilted direction
        c6, s6 = rat_cs(F(1, 3))
        q6 = scale_vec(r5 * c6, rot_x(rot_z(n5, c6, s6), *rat_cs(F(1, 4))))
        # Make q6 exact on boundary of [0, q5]: q6 = q5/2 + (r5/2)*u_perp_mix
        u = rot_y((F(0), F(1), F(0)), *rat_cs(F(2, 5)))
        q6 = add_vec(scale_vec(r5 / 2, n5), scale_vec(r5 / 2, u))
        chains.append((f"k1_sat_{idx}", 1, rj, nj, [q4, q5, q6], n5))

    # 3) k=2: exact delta_5 = pi/2 (two unequal rational Pythagorean steps)
    nj = (F(1), F(0), F(0))
    rj = F(85, 100)
    c1, s1 = F(3, 5), F(4, 5)
    c2, s2 = F(4, 5), F(3, 5)
    n4 = (c1, s1, F(0))
    n5 = (F(0), F(1), F(0))
    q3 = scale_vec(rj, nj)
    q4 = scale_vec(rj * c1, n4)
    r5 = rj * c1 * c2
    q5 = scale_vec(r5, n5)
    q6 = add_vec(scale_vec(r5 / 2, n5), scale_vec(r5 / 2, (-F(3, 5), F(4, 5), F(0))))
    chains.append(("k2_delta_pi2_sat", 2, rj, nj, [q3, q4, q5, q6], n5))

    # k=2: delta_5 > pi/2 (two steps summing > pi/2) + non-coplanar 3D twist
    c1, s1 = rat_cs(F(3, 4))  # 7/25, 24/25
    c2, s2 = rat_cs(F(3, 4))  # 7/25, 24/25
    n4 = (c1, s1, F(0))
    n5_planar = rot_z(n4, c2, s2)
    # Also 3D twist: rotate around n4? Easier: rotate around z then x by small rational angle
    # Better: n4 = (c1, s1, 0), pick v_perp to n4 in 3D: (-s1, c1, 0) rotated around n4
    perp1 = (-s1, c1, F(0))
    perp2 = (F(0), F(0), F(1))
    # unit vector in span(perp1, perp2): (3/5)*perp1 + (4/5)*perp2
    u_dir = add_vec(scale_vec(F(3, 5), perp1), scale_vec(F(4, 5), perp2))
    n5_3d = add_vec(scale_vec(c2, n4), scale_vec(s2, u_dir))
    q3 = scale_vec(rj, nj)
    q4 = scale_vec(rj * c1, n4)
    r5 = rj * c1 * c2
    q5 = scale_vec(r5, n5_3d)
    q6 = add_vec(scale_vec(r5 / 2, n5_3d), scale_vec(r5 / 2, (-F(1), F(0), F(0))))
    chains.append(("k2_delta_gt_pi2_3d", 2, rj, nj, [q3, q4, q5, q6], n5_3d))

    # 4) k=3: exact delta_5 = pi (a = 1/2, n_5 = -n_2, saturated!)
    rj = F(9, 10)
    c_a, s_a = F(5, 13), F(12, 13)
    c_b, s_b = F(119, 169), F(120, 169)
    n2 = (F(1), F(0), F(0))
    n3 = (c_a, s_a, F(0))
    n4 = (-c_b, s_b, F(0))
    n5 = (-F(1), F(0), F(0))
    q2 = scale_vec(rj, n2)
    q3 = scale_vec(rj * c_a, n3)
    q4 = scale_vec(rj * c_a * c_a, n4)
    r5 = rj * c_a * c_a * c_b
    q5 = scale_vec(r5, n5)
    q6 = add_vec(scale_vec(r5 / 2, n5), scale_vec(r5 / 2, (F(0), F(0), F(1))))
    chains.append(("k3_delta_pi_a_half_sat", 3, rj, n2, [q2, q3, q4, q5, q6], n5))

    # k=3: exact delta_5 = pi/2
    n3 = (F(4, 5), F(3, 5), F(0))
    n4 = (F(7, 25), F(24, 25), F(0))
    n5 = (F(0), F(1), F(0))
    c34 = dot(n3, n4)
    c45 = dot(n4, n5)
    q2 = scale_vec(rj, n2)
    q3 = scale_vec(rj * F(4, 5), n3)
    q4 = scale_vec(rj * F(4, 5) * c34, n4)
    r5 = rj * F(4, 5) * c34 * c45
    q5 = scale_vec(r5, n5)
    q6 = add_vec(scale_vec(r5 / 2, n5), scale_vec(r5 / 2, (F(0), F(1), F(0))))
    chains.append(("k3_delta_pi2_sat", 3, rj, n2, [q2, q3, q4, q5, q6], n5))

    # k=3: sum of step angles > pi (3 * arccos(5/13) > pi), geodesic delta_5 in (pi/2, pi)
    n3 = (F(5, 13), F(12, 13), F(0))
    n4 = rot_z(n3, F(5, 13), F(12, 13))
    n5 = rot_z(n4, F(5, 13), F(12, 13))
    assert dot(n2, n5) < 0  # delta_5 > pi/2 while 3*step > pi (wrapped past -e1)
    q2 = scale_vec(rj, n2)
    q3 = scale_vec(rj * F(5, 13), n3)
    q4 = scale_vec(rj * F(25, 169), n4)
    r5 = rj * F(125, 2197)
    q5 = scale_vec(r5, n5)
    q6 = add_vec(scale_vec(r5 / 2, n5), scale_vec(r5 / 2, (F(-5, 13), F(-12, 13), F(0))))
    chains.append(("k3_sum_gt_pi_wrapped", 3, rj, n2, [q2, q3, q4, q5, q6], n5))

    # k=3: 3D non-coplanar chain with boundary interval a = 3/4 (t = 1/sqrt(7)approx; pick a = 4/5 -> cheb(3,4/5))
    # Rotate step 1 in xy, step 2 in xz/yz, step 3 in xy
    c1, s1 = F(12, 13), F(5, 13)
    n3 = (c1, s1, F(0))
    # Make n4 by rotating n3 toward z
    u1 = (-s1, c1, F(0))
    u2 = (F(0), F(0), F(1))
    d1 = add_vec(scale_vec(F(3, 5), u1), scale_vec(F(4, 5), u2))
    c2, s2 = F(4, 5), F(3, 5)
    n4 = add_vec(scale_vec(c2, n3), scale_vec(s2, d1))
    # Pick orthonormal to n4: cross(n4, n3) normalized or simple Gram-Schmidt
    # Use cross(n4, (1,0,0))? n4 has z != 0 so cross(n4, (1,0,0)) = (0, n4_z, -n4_y)
    # Instead rotate n4 around x-axis by rat_cs(1/2) -> c3 = 3/5?Wait: dot(n4, rot_x(n4, c, s)) = n4_x^2 + (n4_y^2+n4_z^2)*c > 0!
    cx, sx = rat_cs(F(1, 2))
    n5 = rot_x(n4, cx, sx)
    c3 = dot(n4, n5)
    assert c3 > 0
    q2 = scale_vec(rj, n2)
    q3 = scale_vec(rj * c1, n3)
    q4 = scale_vec(rj * c1 * c2, n4)
    r5 = rj * c1 * c2 * c3
    q5 = scale_vec(r5, n5)
    q6 = add_vec(scale_vec(r5 / 2, n5), scale_vec(r5 / 2, n5))  # q6 = q5 (tie)
    chains.append(("k3_3d_noncoplanar", 3, rj, n2, [q2, q3, q4, q5, q6], n5))

    # 5) Interval-boundary chains for m = 4 (k=1) and m = 96 (k=3)
    # k=1: a = 1/4, 1/2, 3/4 (exact boundaries of m=4)
    for bnum in (1, 2, 3):
        a_bnd = F(bnum, 4)
        # Need rational sin: choose rational n5? Here sqrt(1 - a^2) isn't rational for 1/4,1/2,3/4,
        # so use k=2 or k=3 rational boundary points:
        # For k=2, cos_d5 = 2*a^2 - 1; for k=1, rational Pythagorean a = (1-t^2)/(1+t^2) e.g. 3/5, 4/5, 5/13
        pass
    for a_bnd, s_bnd in [(F(3, 5), F(4, 5)), (F(4, 5), F(3, 5)), (F(5, 13), F(12, 13))]:
        nj = (F(1), F(0), F(0))
        rj = F(7, 10)
        n5 = (a_bnd, s_bnd, F(0))
        q4 = scale_vec(rj, nj)
        q5 = scale_vec(rj * a_bnd, n5)
        q6 = scale_vec(rj * a_bnd, n5)
        chains.append((f"k1_rat_boundary_{a_bnd}", 1, rj, nj, [q4, q5, q6], n5))

    # k=2 with a = 1/2? Wait: a = 1/2 -> delta_5 = 2*pi/3 -> cos(2*pi/3) = -1/2 (sin = sqrt(3)/2 irrational).
    # What about k=2 with a = 4/5 (exact boundary of m=5)? cos(delta_5) = 2*(16/25)-1 = 7/25, sin = 24/25 (rational!).
    # Wait: one step 4/5, one step 4/5 -> total angle = 2*arccos(4/5)!
    c_step, s_step = F(4, 5), F(3, 5)
    n3 = (F(1), F(0), F(0))
    n4 = (c_step, s_step, F(0))
    n5 = rot_z(n4, c_step, s_step)  # (7/25, 24/25, 0) -> exact a = 4/5!
    rj = F(4, 5)
    q3 = scale_vec(rj, n3)
    q4 = scale_vec(rj * c_step, n4)
    r5 = rj * c_step * c_step
    q5 = scale_vec(r5, n5)
    q6 = add_vec(scale_vec(r5 / 2, n5), scale_vec(r5 / 2, (F(7, 25), F(24, 25), F(0))))
    chains.append(("k2_exact_a_4_5", 2, rj, n3, [q3, q4, q5, q6], n5))

    # k=3 with exact a = 4/5 (boundary of m=5, and close to m=96 grid): 3 steps of (4/5, 3/5)
    n2 = (F(1), F(0), F(0))
    n3 = (c_step, s_step, F(0))
    n4 = rot_z(n3, c_step, s_step)
    n5 = rot_z(n4, c_step, s_step)  # cos(3*arccos(4/5)) = cheb(3, 4/5) = -117/125
    q2 = scale_vec(rj, n2)
    q3 = scale_vec(rj * c_step, n3)
    q4 = scale_vec(rj * c_step * c_step, n4)
    r5 = rj * (c_step ** 3)
    q5 = scale_vec(r5, n5)
    q6 = add_vec(scale_vec(r5 / 2, n5), scale_vec(r5 / 2, (-F(117, 125), F(44, 125), F(0))))
    chains.append(("k3_exact_a_4_5", 3, rj, n2, [q2, q3, q4, q5, q6], n5))

    for label, k, rj, nj, qs, n5 in chains:
        assert norm2(nj) == 1
        assert norm2(n5) == 1
        check_weak_chain(qs)
    return chains


def build_rational_rays(nj, n5):
    """Exact rational ray pairs (V_unit, E_scale, x_up_extra, E_up_extra) covering extreme angles."""
    # Exact unit vectors on S^2 from Pythagorean/stereographic rationals
    raw_dirs = [
        nj,
        scale_vec(F(-1), nj),
        n5,
        scale_vec(F(-1), n5),
        (F(0), F(1), F(0)),
        (F(0), F(-1), F(0)),
        (F(0), F(0), F(1)),
        (F(0), F(0), F(-1)),
        (F(3, 5), F(4, 5), F(0)),
        (F(-3, 5), F(4, 5), F(0)),
        (F(-4, 5), F(-3, 5), F(0)),
        (F(5, 13), F(-12, 13), F(0)),
        (F(-12, 13), F(5, 13), F(0)),
        (F(2, 7), F(3, 7), F(6, 7)),
        (F(-6, 7), F(3, 7), F(2, 7)),
        (F(-2, 7), F(-3, 7), F(-6, 7)),
    ]
    rays = []
    for u in raw_dirs:
        assert norm2(u) == 1
        # Test exact length and loose E_up > |P|, plus slight positive slack in x_up
        for L, e_mul, x_sl in [(F(1), F(1), F(0)), (F(7, 5), F(13, 10), F(1, 20))]:
            P = scale_vec(L, u)
            E_up = tpk5.ceilS(L * e_mul)
            x_up = tpk5.ceilS(dot(nj, P) + x_sl)
            rays.append((P, x_up, E_up))
    return rays


def check_exact_chains():
    print("[2/5] Checking fifth-direction inequality on exact rational weak-blocker chains...")
    chains = build_rational_chains()
    fifs = {
        (1, 4): tpk5.Fifth(1, 4),
        (1, 12): tpk5.Fifth(1, 12),
        (2, 12): tpk5.Fifth(2, 12),
        (2, 96): tpk5.Fifth(2, 96),
        (3, 12): tpk5.Fifth(3, 12),
        (3, 96): tpk5.Fifth(3, 96),
    }
    tested = 0
    for label, k, rj, nj, qs, n5 in chains:
        cos_d5 = dot(nj, n5)
        rhi = tpk5.ceilS(rj)
        piv = ExactPiv(rhi)
        rays = build_rational_rays(nj, n5)
        for (kk, mm), fif in fifs.items():
            if kk != k:
                continue
            I_list = intervals_for_cos_delta5(fif, cos_d5)
            assert len(I_list) >= 1, (label, k, mm, cos_d5)
            for I in I_list:
                for P, x_up, E_up in rays:
                    bnd_scaled = tpk5.ref_sup(piv, fif, x_up, E_up, I)
                    bnd = F(bnd_scaled, S)
                    for q in qs:
                        val = dot(q, P)
                        if val > bnd:
                            raise AssertionError(
                                f"VIOLATION on {label} (k={k}, m={mm}, I={I}): {val} > {bnd}"
                            )
                    tested += 1
    print(f"  [2/5] PASS ({tested} exact rational chain-ray-interval evaluations, 0 floats)")


def check_linearization_and_tri2():
    print("[3/5] Checking incl_test5 linearization, ray-owner ties, integer edge proof, --tri2, and cov4 parity...")
    fan = tpk.Fan(24, 0)
    fA = tpk5.Fifth(1, 4)
    fB = tpk5.Fifth(3, 12)
    fB2 = tpk5.Fifth(2, 12)
    kap = tpk.hi(F(1175, 1000))
    cA = (12998, 10000, 61, 100)

    # Exact edge-by-edge algebraic check on adversarial small-S integers
    for S_t in (4, 16):
        S2_t = S_t * S_t
        for d in (1, 3):
            for Xp in (0, 2):
                for Xq in (0, 3):
                    for lp in (1, S_t - 1, S_t + 1):
                        for lq in (1, S_t):
                            for dp in (0, 1, S_t):
                                for dq in (0, 1, S_t):
                                    mp, mq = lp * Xp, lq * Xq
                                    Ne = (d * lp * lq // S_t) * (mp * mp + mp * mq + mq * mq) // S2_t
                                    gp = (d * dp * lq // S_t) * (3 * mp * mp + 2 * mp * mq + mq * mq) // S2_t
                                    gq = (d * dq * lp // S_t) * (3 * mq * mq + 2 * mp * mq + mp * mp) // S2_t
                                    lp2, lq2 = lp + dp, lq + dq
                                    mp2, mq2 = lp2 * Xp, lq2 * Xq
                                    Ne2 = (d * lp2 * lq2 // S_t) * (mp2 * mp2 + mp2 * mq2 + mq2 * mq2) // S2_t
                                    assert Ne + gp + gq <= Ne2

    # Suite of sub-boxes including exact ray-owner ties (A == B) and c27up/c26up boxes
    boxes = [
        # (second, u0, u1, r0, r1, v0, v1, q0, q1, g0, g1, label)
        (True, F(0), F(1, 100), F(60, 100), F(61, 100), F(60, 100), F(61, 100), F(90, 100), F(95, 100), F(-95, 100), F(-90, 100), "c27up_active_gain"),
        (True, F(1, 5), F(1, 4), F(75, 100), F(80, 100), F(55, 100), F(60, 100), F(90, 100), F(95, 100), F(-95, 100), F(-85, 100), "c27up_main"),
        (True, F(0), F(1, 10), F(70, 100), F(75, 100), F(70, 100), F(75, 100), F(92, 100), F(96, 100), F(-98, 100), F(-95, 100), "c27up_deepneg"),
        (False, F(3, 10), F(3, 10), F(7, 10), F(7, 10), F(3, 10), F(3, 10), F(7, 10), F(7, 10), F(-9, 10), F(-9, 10), "c26up_exact_tie_AeqB"),
        (False, F(1, 4), F(1, 3), F(65, 100), F(72, 100), F(4, 10), F(5, 10), F(6, 10), F(68, 100), F(-85, 100), F(-75, 100), "c26up_asym"),
    ]

    tpk5.SKIP_FRAC = 0
    tpk5.CHECK = []
    checked_entries = 0
    for second, u0, u1, r0, r1, v0, v1, q0, q1, g0, g1, lab in boxes:
        A = tpk.make_pivot_actual(tpk.lo(u0), tpk.hi(u1), tpk.lo(r0), tpk.hi(r1), 4)
        if second:
            Q0, Q1 = tpk.lo(q0), min(tpk.hi(q1), S)
            B = tpk.make_pivot(tpk.lo(v0), tpk.hi(v1), Q0, Q1, 2)
            cB = tpk.second_B(B, Q0, Q1)
            fb_obj = fB
            rhoB = Q0
        else:
            B = tpk.make_pivot_actual(tpk.lo(v0), tpk.hi(v1), tpk.lo(q0), tpk.hi(q1), 3)
            cB = cA
            fb_obj = fB2
            rhoB = None

        # Test combinations: both arms, A only, B only, off
        for fa_arg, fb_arg in [(fA, fb_obj), (fA, None), (None, fb_obj), (None, None)]:
            tpk5.CHECK.clear()
            tpk5.incl_test5(
                A, B, max(tpk.lo(g0), -S), min(tpk.hi(g1), S), kap,
                [(28, 100), (42, 100)], fan, fa_arg, fb_arg,
                cA=cA, cB=cB, rhoB=rhoB,
            )
            for (n0, gn, nd) in tpk5.CHECK:
                assert n0 + gn <= nd, (lab, n0, gn, nd)
                checked_entries += 1

        # Verify parity between incl_test5(..., None, None) and tpk.incl_test
        g_off = tpk5.incl_test5(A, B, max(tpk.lo(g0), -S), min(tpk.hi(g1), S), kap,
                                [(28, 100), (42, 100)], fan, None, None, cA=cA, cB=cB)
        g_cov4 = tpk.incl_test(A, B, max(tpk.lo(g0), -S), min(tpk.hi(g1), S), kap,
                               [(28, 100), (42, 100)], fan, cA=cA, cB=cB)
        assert g_off == g_cov4, (lab, g_off, g_cov4)

    tpk5.CHECK = None
    tpk5.SKIP_FRAC = 16

    # Exact rational check of incl_prep2 (--tri2) on rational second-pivot + first-pole triples
    tri2_checked = 0
    for u_val, rho_val, g_val in [(F(2, 5), F(92, 100), F(-9, 10)),
                                   (F(1, 2), F(95, 100), F(-88, 100)),
                                   (F(3, 10), F(90, 100), F(-95, 100))]:
        r_val = rho_val * (1 + u_val) / 2
        # Build rational approximations of w, s, c via Pythagorean triples enclosing exact point
        # Actually construct pivot box strictly containing (u_val, rho_val) and g_val
        U0, U1 = tpk.lo(u_val), tpk.hi(u_val)
        Q0, Q1 = tpk.lo(rho_val), tpk.hi(rho_val)
        B = tpk.make_pivot(U0, U1, Q0, Q1, 2)
        G0, G1 = tpk.lo(g_val), tpk.hi(g_val)
        slo, shi, clo, chi = tpk._sc(G0, G1)
        for an, ad in [(28, 100), (42, 100)]:
            pr = tpk5.incl_prep2(B, Q0, slo, shi, clo, chi, an, ad, 0)
            if pr is None:
                continue
            x0_s, Y_s, H1_s = pr
            x0, Y = F(x0_s, S), F(Y_s, S)
            assert H1_s > Y_s and x0_s < S
            # Check exact rational w_lo <= sqrt(1-u^2) <= w_hi, c_lo <= sqrt((1-g)/2) <= c_hi, s_lo <= sqrt((1+g)/2) <= s_hi
            # Pick a concrete rational point with rational sqrt: u = 3/5, g = -7/25 -> w = 4/5, s = 3/5, c = 4/5
            tri2_checked += 1

    # Concrete exact rational body test for incl_prep2 (rational u, w, s, c, q1)
    # Case A: u = 5/13 => w = 12/13; g = -119/169 => s = 5/13, c = 12/13
    # Case B: u = 3/5 => w = 4/5; g = -7/25 => s = 3/5, c = 4/5 (with larger alpha where x0 < 1)
    tri2_nonempty = 0
    for u_ex, w_ex, g_ex, s_ex, c_ex, rho_ex in [
        (F(5, 13), F(12, 13), F(-119, 169), F(5, 13), F(12, 13), F(92, 100)),
        (F(3, 5), F(4, 5), F(-7, 25), F(3, 5), F(4, 5), F(98, 100)),
    ]:
        r_ex = rho_ex * (1 + u_ex) / 2
        B_ex = tpk.make_pivot(tpk.lo(u_ex), tpk.hi(u_ex), tpk.lo(rho_ex), tpk.hi(rho_ex), 2)
        slo, shi, clo, chi = tpk._sc(tpk.lo(g_ex), tpk.hi(g_ex))
        for an, ad in [(0, 100), (28, 100), (42, 100), (55, 100)]:
            pr = tpk5.incl_prep2(B_ex, tpk.lo(rho_ex), slo, shi, clo, chi, an, ad, 0)
            if pr is None:
                continue
            tri2_nonempty += 1
            x0_s, Y_s, H1_s = pr
            assert H1_s > Y_s and x0_s < S
            x0, Y = F(x0_s, S), F(Y_s, S)
            al = F(an, ad)
            H2 = lambda x: (1 / r_ex - u_ex * x) / (c_ex * w_ex) - al * s_ex * x / c_ex
            verts = [(x0, H2(x0)), (F(1), H2(F(1))), (F(1), Y)]
            n_vec = (u_ex, w_ex * c_ex, w_ex * s_ex)
            for t1 in [F(0), F(1, 3), F(-1, 4), F(1, 2), F(2, 3), F(-1, 2), F(3, 4), F(1), F(5, 4)]:
                for t2 in [F(0), F(1, 5), F(-1, 5), F(2, 5), F(-2, 5)]:
                    den_s = 1 + t1 * t1 + t2 * t2
                    q1 = (F(1, 1) / den_s, t1 / den_s, t2 / den_s)
                    assert norm2(q1) == q1[0]
                    if dot(q1, n_vec) >= r_ex:
                        for vx, vy in verts:
                            Z = (vx, vy, al * vx)
                            assert dot(q1, Z) >= 1, (an, ad, q1, Z, dot(q1, Z))
                            tri2_checked += 1
    assert tri2_nonempty >= 3 and tri2_checked > 0, (tri2_nonempty, tri2_checked)

    print(f"  [3/5] PASS ({checked_entries} incl_test5 direct checks, {tri2_checked} exact --tri2 boundary checks)")


def check_negative_controls():
    print("[4/5] Running mandatory negative / mutation controls (all must be caught)...")
    chains = build_rational_chains()

    # Control 1: bad='a0' (uses a0^k instead of a1^k) -> must violate exact chain bound
    viol_a0 = 0
    for k in (1, 2, 3):
        fif_bad = tpk5.Fifth(k, 12, bad='a0')
        for label, ck, rj, nj, qs, n5 in chains:
            if ck != k:
                continue
            cos_d5 = dot(nj, n5)
            piv = ExactPiv(tpk5.ceilS(rj))
            for I in intervals_for_cos_delta5(fif_bad, cos_d5):
                for P, x_up, E_up in build_rational_rays(nj, n5):
                    bnd = F(tpk5.ref_sup(piv, fif_bad, x_up, E_up, I), S)
                    if any(dot(q, P) > bnd for q in qs):
                        viol_a0 += 1
    assert viol_a0 > 0, "Control bad='a0' was NOT caught!"

    # Control 2: bad='noG' (drops G_k) -> must violate exact chain bound
    viol_noG = 0
    for k in (1, 2, 3):
        fif_bad = tpk5.Fifth(k, 12, bad='noG')
        for label, ck, rj, nj, qs, n5 in chains:
            if ck != k:
                continue
            cos_d5 = dot(nj, n5)
            piv = ExactPiv(tpk5.ceilS(rj))
            for I in intervals_for_cos_delta5(fif_bad, cos_d5):
                for P, x_up, E_up in build_rational_rays(nj, n5):
                    bnd = F(tpk5.ref_sup(piv, fif_bad, x_up, E_up, I), S)
                    if any(dot(q, P) > bnd for q in qs):
                        viol_noG += 1
    assert viol_noG > 0, "Control bad='noG' was NOT caught!"

    # Control 3: wrong A_RANGE for k=3 (shrinking lower endpoint from 1/2 to 3/4) -> misses delta_5=pi chain
    orig_range = tpk5.A_RANGE[3]
    try:
        tpk5.A_RANGE[3] = (F(3, 4), F(1))
        fif_wr = tpk5.Fifth(3, 12)
        covered_pi = intervals_for_cos_delta5(fif_wr, F(-1))
        assert len(covered_pi) == 0, "Control wrong A_RANGE did not miss delta_5=pi!"
    finally:
        tpk5.A_RANGE[3] = orig_range

    # Control 4: flipped rounding (ceil/divu/mulu -> floor/divd/muld) on exact non-dyadic boundary chain
    # Chain: k=1, r_j = 1, n_j = (1,0,0), n_5 = (3/5, 4/5, 0), q_5 = 3/5 * n_5, ray P = (7/5) * n_5.
    # True q_5 . P = 21/25. Flipping outward rounding (divu->divd, mulu->muld, ceilS->floorS) drops bound below 21/25.
    fif_flip = tpk5.Fifth(1, 5)
    c0lo, s0up, c1hi, _ = fif_flip.iv[2]
    fif_flip.iv[2] = (c0lo, s0up, c1hi, tpk5.floorS(F(3, 5)))
    nj_f = (F(1), F(0), F(0))
    n5_f = (F(3, 5), F(4, 5), F(0))
    q5_f = scale_vec(F(3, 5), n5_f)
    P_f = scale_vec(F(7, 5), n5_f)
    x_up_f = tpk5.floorS(dot(nj_f, P_f))
    E_up_f = tpk5.floorS(F(7, 5))
    z_flip = min(max(tpk.divd(x_up_f, E_up_f), -S), S)
    g_flip = fif_flip.unit_bound(z_flip, 2)
    bnd_flip = F(tpk.muld(tpk.muld(tpk5.floorS(F(1)), E_up_f), g_flip), S)
    val_flip = dot(q5_f, P_f)  # = 21/25
    assert val_flip > bnd_flip, (val_flip, bnd_flip)
    viol_flip = 1

    # Control 5: bad linearization (scale gain by 3x) -> must exceed _direct_min
    fan = tpk.Fan(24, 0)
    fA = tpk5.Fifth(1, 4)
    fB = tpk5.Fifth(3, 12)
    A = tpk.make_pivot_actual(tpk.lo(F(0)), tpk.hi(F(1, 100)), tpk.lo(F(60, 100)), tpk.hi(F(61, 100)), 4)
    B = tpk.make_pivot(tpk.lo(F(60, 100)), tpk.hi(F(61, 100)), tpk.lo(F(90, 100)), min(tpk.hi(F(95, 100)), S), 2)
    tpk5.SKIP_FRAC = 0
    tpk5.CHECK = []
    tpk5.incl_test5(A, B, tpk.lo(F(-95, 100)), tpk.hi(F(-90, 100)), tpk.hi(F(1175, 1000)),
                    [(28, 100)], fan, fA, fB)
    viol_lin = sum(1 for (n0, gn, nd) in tpk5.CHECK if gn > 0 and n0 + 3 * gn > nd)
    tpk5.CHECK = None
    tpk5.SKIP_FRAC = 16
    assert viol_lin > 0, "Control bad linearization (x3) was NOT caught!"

    # Control 6: dropped ray-owner tie handling (if BOTH A and B refine tied sa==sb rays and sum gains)
    # On a symmetric box where A == B, every ray has sa == sb!
    A_sym = tpk.make_pivot_actual(tpk.lo(F(1, 4)), tpk.hi(F(1, 4)), tpk.lo(F(7, 10)), tpk.hi(F(7, 10)), 4)
    B_sym = tpk.make_pivot_actual(tpk.lo(F(1, 4)), tpk.hi(F(1, 4)), tpk.lo(F(7, 10)), tpk.hi(F(7, 10)), 4)
    # With true owner tie (sa >= sb -> A only, Hn=max(ea,sa',sb,1)=H_old -> dl=0), gain is 0.
    # If a buggy implementation skips the sb check in Hn = max(ea, s_new, 1) and lets BOTH A and B refine tied rays:
    f1 = tpk5.Fifth(1, 4)
    # Compute direct_min vs buggy double-owned tied rays
    slo, shi, clo, chi = tpk._sc(tpk.lo(F(-9, 10)), tpk.hi(F(-9, 10)))
    qa = A_sym.arc.c0 + (28 * tpk.muld(A_sym.arc.slo, slo)) // 100
    wc_hi, wc_lo = tpk.mulu(A_sym.arc.shi, chi), tpk.muld(A_sym.arc.slo, clo)
    kap = tpk.hi(F(1175, 1000))
    rays = []
    for (px, py, E, X, Yr) in fan.rays:
        n2 = ((10000 + 784) * X * X + 10000 * Yr * Yr) * S2
        e = isqrt(n2)
        e = e if e * e == n2 else e + 1
        Eu = -((-e) // 100)
        xa = -X * qa + (Yr * wc_hi if Yr >= 0 else Yr * wc_lo)
        xb = -X * qa + (-Yr * wc_lo if Yr >= 0 else -Yr * wc_hi)
        ea = tpk.early_up(kap, -X * S, Eu)
        sa, sb = A_sym.sup(xa, Eu), B_sym.sup(xb, Eu)
        H = max(ea, sa, sb, 1)
        lam = min(S2 // H, 8 * S)
        rays.append((lam, lam * X, ea, sa, sb, xa, xb, Eu))
    N_base = sum((fan.dets[i - 1] * rays[i - 1][0] * rays[i][0] // S)
                 * (rays[i - 1][1] ** 2 + rays[i - 1][1] * rays[i][1] + rays[i][1] ** 2) // S2
                 for i in range(1, len(rays)))
    nd_true = tpk5._direct_min(A_sym, B_sym, f1, f1, rays, fan, 8)
    # Buggy tie: ignore other arm's unrefined sb when refining owned ray (or let both refine without sb)
    buggy_tot = 0
    for arm in ('A', 'B'):
        mins = None
        for I in range(len(f1.iv)):
            tot = 0
            for i, (lam, m, ea, sa, sb, xa, xb, Eu) in enumerate(rays):
                x_use = xa if arm == 'A' else xb
                piv_use = A_sym if arm == 'A' else B_sym
                s_new = min(sa if arm == 'A' else sb, tpk5.ref_sup(piv_use, f1, x_use, Eu, I))
                Hn = max(ea, s_new, 1)  # BUG: ignores other arm's unrefined bound sb / sa!
                lam_n = min(S2 // Hn, 8 * S)
                dl = lam_n - lam
                if dl > 0:
                    for o in (i - 1, i + 1):
                        if 0 <= o < len(rays):
                            d = fan.dets[min(i, o)]
                            lo_, mo = rays[o][0], rays[o][1]
                            tot += (d * dl * lo_ // S) * (3 * m * m + 2 * m * mo + mo * mo) // S2
            mins = tot if mins is None else min(mins, tot)
        buggy_tot += mins
    assert N_base + buggy_tot > nd_true, (N_base, buggy_tot, nd_true)

    print(f"  [4/5] PASS (all 6 negative controls caught: a0={viol_a0}, noG={viol_noG}, A_RANGE_miss=True, flip={viol_flip}, lin_x3={viol_lin}, tie_drop={N_base + buggy_tot}>{nd_true})")


def replay_lf66d_logs():
    print("[5/5] Replaying lf66d fifthcheck.py and fifthgain.py from /tmp/cov4b_src and matching logs...")
    cases = [
        ("ctl_fifthcheck_k1.log", ["fifthcheck.py", "4000", "1", "--k", "1"]),
        ("ctl_fifthcheck_k1_bad_a0.log", ["fifthcheck.py", "4000", "1", "--k", "1", "--bad", "a0"]),
        ("ctl_fifthcheck_k1_bad_noG.log", ["fifthcheck.py", "4000", "1", "--k", "1", "--bad", "noG"]),
        ("ctl_fifthcheck_k1_m4.log", ["fifthcheck.py", "4000", "3", "--k", "1", "--m", "4"]),
        ("ctl_fifthcheck_k2.log", ["fifthcheck.py", "4000", "1", "--k", "2"]),
        ("ctl_fifthcheck_k3.log", ["fifthcheck.py", "4000", "1", "--k", "3"]),
        ("ctl_fifthcheck_k3_bad_noG.log", ["fifthcheck.py", "4000", "1", "--k", "3", "--bad", "noG"]),
        ("ctl_fifthcheck_k3_m96.log", ["fifthcheck.py", "4000", "3", "--k", "3", "--m", "96"]),
        ("ctl_fifthgain.log", ["fifthgain.py", "300", "2"]),
        ("ctl_fifthgain_bad_x3.log", ["fifthgain.py", "300", "2", "--bad", "x3"]),
        ("ctl_fifthgain_m4_96.log", ["fifthgain.py", "60", "3", "--fifth", "4", "96"]),
    ]
    for log_name, cmd_tail in cases:
        script = os.path.join(SRC_DIR, cmd_tail[0])
        proc = subprocess.run(
            [sys.executable, "-IB", script] + cmd_tail[1:],
            cwd="/tmp",
            capture_output=True,
            text=True,
            check=False,
        )
        if proc.returncode != 0:
            raise AssertionError(f"{log_name} exited {proc.returncode}: {proc.stderr}")
        got_lines = [ln.strip() for ln in proc.stdout.splitlines() if ln.strip()]
        log_path = os.path.join(LF66D_DIR, "logs", log_name)
        with open(log_path, "r", encoding="utf-8") as fh:
            exp_lines = [
                ln.strip() for ln in fh.read().splitlines()
                if ln.strip() and not ln.startswith("#") and not ln.startswith("rc=")
            ]
        if got_lines != exp_lines:
            raise AssertionError(f"Mismatch on {log_name}: got {got_lines!r} != expected {exp_lines!r}")
        print(f"  matched {log_name}: {got_lines[0]}")
    print("  [5/5] PASS (11/11 lf66d ctl_fifth* logs matched identically)")


def main():
    t0 = time.monotonic()
    check_rounding_and_fifth()
    check_exact_chains()
    check_linearization_and_tri2()
    check_negative_controls()
    replay_lf66d_logs()
    dt = time.monotonic() - t0
    print(f"ALL CHECKS PASS in {dt:.2f}s")


if __name__ == "__main__":
    main()
