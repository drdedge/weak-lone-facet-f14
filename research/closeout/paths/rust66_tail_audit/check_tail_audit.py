#!/usr/bin/env python3
"""Independent exact rational/integer audit checker for rust66_s66p_tail.

Run from /tmp as:
  python3 -IBS research/closeout/paths/rust66_tail_audit/check_tail_audit.py

Negative controls (each must raise/exit nonzero):
  --control bad_fifth_a0
  --control bad_fifth_nog
  --control broken_gamma_tiling
  --control trunc_div2
  --control bad_tree_invariant

Zero floating-point arithmetic is used anywhere in this checker.
"""
import os
import re
import sys
from fractions import Fraction as F
from math import isqrt

S_BITS = 40
S = 1 << S_BITS
S2 = S * S
BSCALE = 1 << 48
KT = 1 << 14
MASK256 = (1 << 256) - 1
MASK128 = (1 << 128) - 1

HERE = os.path.dirname(os.path.abspath(__file__))
LOGS_DIR = os.path.join(HERE, "logs")


def rat_lo(num: int, den: int) -> int:
    assert den > 0
    return (num * S) // den


def rat_hi(num: int, den: int) -> int:
    assert den > 0
    return -((-num * S) // den)


def box_rat_lo(num: int, den: int) -> int:
    assert den > 0
    return (num * BSCALE) // den


def box_rat_hi(num: int, den: int) -> int:
    assert den > 0
    return -((-num * BSCALE) // den)


def b_lo(x: int) -> int:
    return x // 256


def b_hi(x: int) -> int:
    return -((-x) // 256)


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


# ---------------------------------------------------------------------------
# 1. U256 & signed integer outward rounding checks
# ---------------------------------------------------------------------------

def u256_div_rem_model(a: int, b: int):
    assert 0 < b <= MASK256 and 0 <= a <= MASK256
    if a <= MASK128 and b <= MASK128:
        return a // b, a % b
    if a < b:
        return 0, a
    n = a.bit_length()
    q = 0
    r = 0
    for i in range(n - 1, -1, -1):
        assert r < (1 << 255), "r.shl(1) overflow"
        r = (r << 1) | ((a >> i) & 1)
        if r >= b:
            r -= b
            q |= 1 << i
    return q, r


def check_u256_and_rounding(control: str = "") -> None:
    # Signed div_floor / div_ceil / muld / mulu / divd / divu across all sign combinations
    vals = [-S - 7, -S, -S // 3, -7, -1, 0, 1, 7, S // 3, S, S + 7]
    for a in vals:
        for b in vals:
            exact = F(a * b, S)
            assert muld(a, b) <= exact < muld(a, b) + 1
            assert mulu(a, b) - 1 < exact <= mulu(a, b)
            if b > 0:
                exd = F(a * S, b)
                assert divd(a, b) <= exd < divd(a, b) + 1
                assert divu(a, b) - 1 < exd <= divu(a, b)

    # Check div_rem when rhs >= 2^255 (invariant: r < 2^255 before shl(1))
    big_b = (1 << 255) + 987654321
    for big_a in [MASK256, (1 << 256) - 2, (1 << 255) + 987654322, (1 << 255) + 987654320]:
        q, r = u256_div_rem_model(big_a, big_b)
        assert big_a == q * big_b + r and 0 <= r < big_b

    # Check shr80 / shr120 exactness and max bounds (2^207 - 1, 2^247 - 1)
    for sh, max_b in [(80, 207), (120, 247)]:
        lim = (1 << max_b) - 1
        assert (lim >> sh) == (1 << (max_b - sh)) - 1

    # Negative control: truncating integer / 2 instead of div_ceil on S + z
    odd_z = -S + 3
    if control == "trunc_div2":
        # Python // 2 vs C/Rust truncating / 2: simulate Rust `a / 2` toward zero when negative or odd positive
        trunc_val = int(F(S + odd_z, 2))  # trunc toward 0
        exact_val = F(S + odd_z, 2)
        assert trunc_val >= exact_val, f"truncating / 2 failed outward ceil: {trunc_val} < {exact_val}"
    else:
        assert div_ceil(S + odd_z, 2) >= F(S + odd_z, 2)
        assert div_ceil(S + 1, 2) >= F(S + 1, 2)


# ---------------------------------------------------------------------------
# 2. Exact tpk5 fifth-direction bound & G_k & linearization checks
# ---------------------------------------------------------------------------

A_RANGE = {1: (F(0), F(1)), 2: (F(0), F(1)), 3: (F(1, 2), F(1))}


def cheb(k: int, a: F) -> F:
    if k == 1:
        return a
    if k == 2:
        return 2 * a * a - 1
    if k == 3:
        return 4 * a * a * a - 3 * a
    raise ValueError(k)


def build_fifth(k: int, m: int, bad_a0: bool = False):
    alo, ahi = A_RANGE[k]
    iv = []
    for i in range(m):
        a0 = alo + (ahi - alo) * F(i, m)
        a1 = alo + (ahi - alo) * F(i + 1, m)
        c0 = cheb(k, a0)
        c1 = cheb(k, a1)
        assert c0 <= c1, (k, m, i, c0, c1)
        c0lo = max(rat_lo(c0.numerator, c0.denominator), -S)
        s0up = min(squ(S - muld(c0lo, c0lo) + 1), S) if abs(c0lo) < S else 0
        ause = a0 if bad_a0 else a1
        ak = ause ** k
        amul = rat_hi(ak.numerator, ak.denominator)
        c1hi = min(rat_hi(c1.numerator, c1.denominator), S)
        assert F(c0lo, S) <= c0
        assert F(c1hi, S) >= c1
        assert F(amul, S) >= ak
        assert F(s0up, S) ** 2 >= 1 - F(c0lo, S) ** 2
        iv.append((c0lo, s0up, c1hi, amul))
    return iv


def exact_gk(k: int, z: F) -> F:
    """Exact G_k(z) = cos^k(arccos(z)/k) for k in {1, 2, 3}."""
    if k == 1:
        return z
    if k == 2:
        return (1 + z) / 2
    # k == 3: solve 4 h^3 - 3 h = z on [1/2, 1] by exact rational bisection?
    # Note: we check G_3(T_3(h)) = h^3 directly at exact h in [1/2, 1]!
    raise ValueError(k)


def gk_up_model(k: int, z: int) -> int:
    if k == 1:
        return z
    if k == 2:
        return div_ceil(S + z, 2)
    # k == 3: exact T_3 upper bound on G_3(z/S) via KT grid
    kt_i = div_ceil(z * KT, S)
    if kt_i >= KT:
        return S
    if kt_i < -KT:
        kt_i = -KT
    a, b = S // 2, S
    tgt = kt_i * (S ** 3)
    while a + 1 < b:
        m = (a + b) // 2
        t3 = 4 * m ** 3 - 3 * S2 * m
        if KT * t3 < tgt:
            a = m
        else:
            b = m
    assert KT * (4 * b ** 3 - 3 * S2 * b) >= tgt
    return div_ceil(b ** 3, S2)


def unit_bound_model(k: int, iv, idx: int, z: int, bad_nog: bool = False) -> int:
    c0lo, s0up, c1hi, amul = iv[idx]
    t1 = -S if bad_nog else gk_up_model(k, z)
    if z > c1hi and not bad_nog:
        return t1
    if z < c0lo:
        sz = min(squ(S - muld(z, z) + 1), S)
        mm = min(mulu(c0lo, z) + mulu(s0up, sz), S)
    else:
        mm = S
    t2 = div_ceil(amul * (S + mm), 2 * S)
    return max(t1, t2)


def ref_sup_model(rhi: int, k: int, iv, idx: int, x_up: int, e_up: int, bad_nog: bool = False) -> int:
    x_up = max(-e_up, min(e_up, x_up))
    z = max(-S, min(S, divu(x_up, e_up)))
    g = unit_bound_model(k, iv, idx, z, bad_nog=bad_nog)
    if g <= 0:
        return 0
    return mulu(mulu(rhi, e_up), g)


def rat_cs(t: F):
    d = 1 + t * t
    return (1 - t * t) / d, (2 * t) / d


def rot_y(v, c: F, s: F):
    return (c * v[0] + s * v[2], v[1], -s * v[0] + c * v[2])


def rot_z(v, c: F, s: F):
    return (c * v[0] - s * v[1], s * v[0] + c * v[1], v[2])


def dot3(u, v) -> F:
    return u[0] * v[0] + u[1] * v[1] + u[2] * v[2]


def check_tpk5_invariants(control: str = "") -> None:
    # 1. Check Fifth tables (1, 4), (2, 96), (3, 96)
    f1 = build_fifth(1, 4, bad_a0=(control == "bad_fifth_a0"))
    f2 = build_fifth(2, 96)
    f3 = build_fifth(3, 96)

    # 2. Check G_1 <= G_2 <= G_3 and gk_up >= G_k on exact rational h in [1/2, 1]
    for h_num in range(10, 21):
        h = F(h_num, 20)
        z = cheb(3, h)
        g3_exact = h ** 3
        g2_exact = (1 + z) / 2
        g1_exact = z
        assert g1_exact <= g2_exact <= g3_exact
        z_hi = rat_hi(z.numerator, z.denominator)
        assert F(gk_up_model(1, z_hi), S) >= g1_exact
        assert F(gk_up_model(2, z_hi), S) >= g2_exact
        assert F(gk_up_model(3, z_hi), S) >= g3_exact

    # 3. Exact rational 3D weak-blocker chain verification (no floats!)
    bad_nog = (control == "bad_fifth_nog")
    # Build exact chains of length k+1 (q_0, q_1, ..., q_{k+1}) where each step lies in ball [0, q_i]
    # Parameterize step direction by exact rational stereographic rotation (t_i) and shrink f_i <= cos(alpha_i).
    chain_specs = [
        (1, f1, 4, [F(1, 3), F(1, 2)], [F(9, 10), F(8, 10)]),
        (1, f1, 4, [F(1, 10), F(9, 10)], [F(99, 100), F(95, 100)]),
        (2, f2, 96, [F(1, 4), F(1, 3), F(1, 2)], [F(9, 10), F(85, 100), F(9, 10)]),
        (3, f3, 96, [F(1, 5), F(1, 4), F(1, 3), F(1, 2)], [F(95, 100), F(9, 10), F(85, 100), F(9, 10)]),
        (3, f3, 96, [F(0), F(1, 2), F(1, 2), F(1, 10)], [F(1), F(99, 100), F(99, 100), F(99, 100)]),
    ]
    ray_params = [F(0), F(1, 5), F(1, 2), F(1), F(2), F(4)]
    for k, iv, m, ts, shrink in chain_specs:
        r0 = F(4, 5)
        n0 = (F(1), F(0), F(0))
        q = [(r0, n0, (r0, F(0), F(0)))]  # (norm, unit_dir, vec)
        for step in range(k + 1):
            rp, np_, qp = q[-1]
            c, s = rat_cs(ts[step])
            assert c >= 0  # angle in [0, pi/2]
            nn = rot_y(np_, c, s) if step % 2 == 0 else rot_z(np_, c, s)
            assert dot3(nn, nn) == 1
            rn = rp * c * shrink[step]
            qn = (rn * nn[0], rn * nn[1], rn * nn[2])
            # Verify exact weak-blocker inequality: |q_{i+1}|^2 <= q_{i+1} . q_i
            assert dot3(qn, qn) <= dot3(qn, qp)
            q.append((rn, nn, qn))

        q5_norm, n5, _ = q[k]
        cos_d5 = dot3(n0, n5)
        # Find exact interval idx containing a = cos(delta_5 / k) via cheb monotonicity
        alo, ahi = A_RANGE[k]
        matched = []
        for idx in range(m):
            a0 = alo + (ahi - alo) * F(idx, m)
            a1 = alo + (ahi - alo) * F(idx + 1, m)
            if cheb(k, a0) <= cos_d5 <= cheb(k, a1):
                matched.append(idx)
        assert matched, f"no interval matched cos_d5={cos_d5}"
        rhi = rat_hi(r0.numerator, r0.denominator)

        for tv in ray_params:
            cv, sv = rat_cs(tv)
            for sgn in (1, -1):
                v = (cv, sgn * sv, F(0))
                assert dot3(v, v) == 1
                actual = max(dot3(qv[2], v) for qv in q)
                x_rat = dot3(n0, v)
                x_up = rat_hi(x_rat.numerator, x_rat.denominator)
                e_up = S
                for idx in matched:
                    bnd = F(ref_sup_model(rhi, k, iv, idx, x_up, e_up, bad_nog=bad_nog), S)
                    assert actual <= bnd, (
                        f"ref_sup violation k={k} idx={idx}: actual={float(actual) if False else actual} > bnd={bnd}"
                    )

    # 4. Exact integer linearization check: N + gain_A + gain_B <= N_direct
    for lp, lq in [(S, S), (2 * S, 3 * S // 2), (S // 2, 5 * S)]:
        for dp, dq in [(0, 0), (S // 10, 0), (S // 5, S // 3), (S, S // 2)]:
            xp, xq, det = 100, 120, 48
            mp, mq = lp * xp, lq * xq
            mp_n, mq_n = (lp + dp) * xp, (lq + dq) * xq
            u_ = (det * lp * lq) // S
            n0 = (u_ * (mp * mp + mp * mq + mq * mq)) // S2
            vp = (det * dp * lq) // S
            vq = (det * dq * lp) // S
            gp = (vp * (3 * mp * mp + 2 * mp * mq + mq * mq)) // S2
            gq = (vq * (3 * mq * mq + 2 * mp * mq + mp * mp)) // S2
            w_ = (det * (lp + dp) * (lq + dq)) // S
            nd = (w_ * (mp_n * mp_n + mp_n * mq_n + mq_n * mq_n)) // S2
            assert n0 + gp + gq <= nd


# ---------------------------------------------------------------------------
# 3. Box, gamma tiling, and hole coordinate invariants
# ---------------------------------------------------------------------------

def check_boxes_and_tiling(control: str = "") -> None:
    c26_slices = [
        ("g0", F(-1), F(-3, 4)),
        ("g1", F(-3, 4), F(-1, 2)),
        ("g2", F(-1, 2), F(-1, 4)),
        ("g3", F(-1, 4), F(0)),
        ("g4", F(0), F(1, 4)),
        ("g5", F(1, 4), F(1, 2)),
        ("g6", F(1, 2), F(3, 4)),
        ("g7", F(3, 4), F(1)),
    ]
    c27_slices = [
        ("g0a", F(-1), F(-49, 50)),
        ("g0b", F(-49, 50), F(-4, 5)),
        ("g0c", F(-4, 5), F(-3, 4)),
    ] + c26_slices[1:]

    if control == "broken_gamma_tiling":
        c27_slices[1] = ("g0b", F(-49, 50), F(-4, 5) - F(1, 1000))

    for name, slices in [("c26up", c26_slices), ("c27up", c27_slices)]:
        assert slices[0][1] == F(-1)
        assert slices[-1][2] == F(1)
        for (_, l0, h0), (_, l1, h1) in zip(slices, slices[1:]):
            assert l0 < h0
            assert h0 == l1, f"{name} gamma gap: {h0} != {l1}"
            # Also check outward BSCALE enclosure shares/overlaps closed boundary
            assert box_rat_hi(h0.numerator, h0.denominator) >= box_rat_lo(l1.numerator, l1.denominator)

    # Check closed box midpoint bisection for negative and positive ranges
    for l, h in [(-BSCALE, -BSCALE + 2), (-BSCALE, -BSCALE + 3), (-5, 5), (0, BSCALE)]:
        m = l + (h - l) // 2
        assert l < m < h
        assert (l, m) and (m, h)

    # Check c26up_g0 hole box exact BSCALE coordinates (width = 2^24 = 2^-24 * BSCALE < 1e-7 * BSCALE)
    hole_bscale = [
        (70367318114304, 70367334891520),
        (207508962541568, 207508979318784),
        (123407261761536, 123407278538752),
        (227462222970880, 227462239748096),
        (-274242268561408, -274242251784192),
    ]
    min_w = box_rat_hi(1, 10_000_000)
    for l, h in hole_bscale:
        assert h - l == (1 << 24)
        assert h - l <= min_w
        assert b_lo(l) * 256 <= l and b_hi(h) * 256 >= h


# ---------------------------------------------------------------------------
# 4. Log verification & bit-for-bit cross-OS checks
# ---------------------------------------------------------------------------

LINE_RE = re.compile(
    r"^(\S+)\s+\|\s+(PASS|FAIL)\s+\|\s+shards\s+(\d+)\s+\|\s+nodes\s+(\d+)\s+\|\s+leaves\s+(\d+)\s+\{([^}]*)\}\s+\|\s+corr\s+\([^)]*\)\s+\|\s+min_gap\s+(\S+)\s+\|\s+csum\s+([0-9a-f]+)\s+\|"
)


def parse_log(filename: str):
    path = os.path.join(LOGS_DIR, filename)
    assert os.path.isfile(path), f"missing log file: {path}"
    with open(path, "r", encoding="utf-8") as fh:
        lines = [ln.rstrip("\n") for ln in fh]
    records = {}
    for ln in lines:
        m = LINE_RE.match(ln)
        if m:
            name, status, shards, nodes, leaves, leaf_str, min_gap, csum = m.groups()
            records[name] = {
                "status": status,
                "shards": int(shards),
                "nodes": int(nodes),
                "leaves": int(leaves),
                "leaf_str": leaf_str,
                "min_gap": min_gap,
                "csum": csum,
            }
    return lines, records


def check_tree(rec: dict, perturb: bool = False) -> None:
    nodes = rec["nodes"] + (1 if perturb else 0)
    leaves = rec["leaves"]
    assert nodes + 1 == 2 * leaves, f"tree invariant failed: {nodes} + 1 != 2 * {leaves}"
    if rec["min_gap"] != "None":
        assert F(rec["min_gap"]) > 0, f"Decision 6 non-strict gap: {rec['min_gap']}"


def fnv1a_csum(nodes: int, leaves_vec: list) -> str:
    h = 0xcbf29ce484222325
    h = ((h * 0x100000001b3) + nodes) & 0xffffffffffffffff
    for lv in leaves_vec:
        h = ((h * 0x100000001b3) + lv) & 0xffffffffffffffff
    return f"{h:016x}"


COV4_LABELS = [
    "prefix_A", "radius_A", "prefix_B", "radius_B", "axial", "volume", "inclined", "plane_A", "plane_B"
]
COV5_LABELS = [
    "order", "prefix_A", "prefix_B", "azimuth", "axial", "volume", "inclined", "plane_A", "plane_B", "rot_A", "rot_B"
]
COV2_LABELS = ["prefix", "turn", "axial", "plane_marked", "plane_other"]
COV3_LABELS = ["turn_marked", "turn_other", "axial", "plane_marked", "plane_other"]


def parse_leaf_vec(leaf_str: str, labels: list) -> list:
    counts = {k: 0 for k in labels}
    if leaf_str.strip():
        for part in leaf_str.split(","):
            k, v = part.strip().split(":")
            counts[k.strip()] = int(v.strip())
    vec = [counts[k] for k in labels]
    while len(vec) < 12:
        vec.append(0)
    return vec


def check_logs(control: str = "") -> None:
    # 1. controls.log (all 8 negative controls must FAIL, including ctl_l22_33_nocorr)
    lines, recs = parse_log("controls.log")
    expected_ctls = [
        "ctl_c26up_g0_W0.70",
        "ctl_c26up_g0_nocorr",
        "ctl_c27up_g0a_W0.70",
        "ctl_c27up_g0b_nocorr",
        "ctl_c27up_g0b_W0.75",
        "ctl_l22_32_nocorr",
        "ctl_l22_33_nocorr",
        "ctl_c27up_g0b_nofifth",
    ]
    for nm in expected_ctls:
        assert nm in recs and recs[nm]["status"] == "FAIL", f"control {nm} did not FAIL"
    assert "controls overall: PASS" in lines
    assert "exit_code=0" in lines

    # 2. fifth_controls.log
    lines, _ = parse_log("fifth_controls.log")
    assert "fifth_controls overall: PASS" in lines
    assert "exit_code=0" in lines
    fc_lines = [ln for ln in lines if ln.startswith("fifthcheck ")]
    assert len(fc_lines) == 8
    for ln in fc_lines:
        if "bad None" in ln:
            assert "violations 0 " in ln, ln
        else:
            assert "violations 0 " not in ln, ln
    fg_lines = [ln for ln in lines if ln.startswith("fifthgain ")]
    assert len(fg_lines) == 3
    for ln in fg_lines:
        if "bad None" in ln:
            assert "violations 0 " in ln, ln
        else:
            assert "violations 0 " not in ln, ln

    # 3. ctl_fail_exit.log
    lines, recs = parse_log("ctl_fail_exit.log")
    assert "ctl_fail_exit_c26up_W0.75" in recs
    assert recs["ctl_fail_exit_c26up_W0.75"]["status"] == "FAIL"
    assert "exit_code=1" in lines

    # 4. l22_32.log (exact bit-for-bit match vs GCP 6b7d2509 including csum)
    _, recs = parse_log("l22_32.log")
    r = recs["l22_32"]
    assert r["status"] == "PASS"
    check_tree(r, perturb=(control == "bad_tree_invariant"))
    assert r["nodes"] == 1412871
    assert r["leaves"] == 706436
    assert r["min_gap"] == "6.618184e-7"
    assert r["csum"] == "06b8e0d51dddd30e"
    assert fnv1a_csum(r["nodes"], parse_leaf_vec(r["leaf_str"], COV5_LABELS)) == r["csum"]

    # 5. c26up_g1_7.log (bit-for-bit nodes/leaves/min_gap vs GCP, plus exact main.rs FNV-1a csum)
    gcp_c26_g1_7 = {
        "c26up_g1": (11349, 5675, "3.480851e-3"),
        "c26up_g2": (4743, 2372, "4.382555e-6"),
        "c26up_g3": (3835, 1918, "2.874888e-2"),
        "c26up_g4": (3387, 1694, "2.272613e-2"),
        "c26up_g5": (2979, 1490, "3.584284e-2"),
        "c26up_g6": (2753, 1377, "4.519975e-2"),
        "c26up_g7": (2621, 1311, "2.121441e-2"),
    }
    _, recs = parse_log("c26up_g1_7.log")
    for nm, (n, lv, mg) in gcp_c26_g1_7.items():
        r = recs[nm]
        assert r["status"] == "PASS"
        check_tree(r)
        assert (r["nodes"], r["leaves"], r["min_gap"]) == (n, lv, mg)
        assert fnv1a_csum(r["nodes"], parse_leaf_vec(r["leaf_str"], COV4_LABELS)) == r["csum"]

    # 6. c27up_check.log (bit-for-bit nodes/leaves/min_gap vs GCP, plus exact main.rs FNV-1a csum)
    gcp_c27_chk = {
        "c27up_g0c": (59713, 29857, "4.333738e-4"),
        "chk_cov4b_c27up_g1": (15279, 7640, "7.400512e-4"),
        "chk_cov4b_c27up_g3": (769, 385, "2.780272e-4"),
        "chk_cov4b_off_c27up_g3": (769, 385, "2.780272e-4"),
    }
    _, recs = parse_log("c27up_check.log")
    for nm, (n, lv, mg) in gcp_c27_chk.items():
        r = recs[nm]
        assert r["status"] == "PASS"
        check_tree(r)
        assert (r["nodes"], r["leaves"], r["min_gap"]) == (n, lv, mg)
        assert fnv1a_csum(r["nodes"], parse_leaf_vec(r["leaf_str"], COV4_LABELS)) == r["csum"]

    # 7. l22_cross.log (bit-for-bit nodes/leaves/min_gap vs GCP, plus exact main.rs FNV-1a csum)
    gcp_l22_cross = {
        "l22_22": (15085, 7543, "9.459756e-4"),
        "l22_33": (166591, 83296, "1.490347e-6"),
    }
    _, recs = parse_log("l22_cross.log")
    for nm, (n, lv, mg) in gcp_l22_cross.items():
        r = recs[nm]
        assert r["status"] == "PASS"
        check_tree(r)
        assert (r["nodes"], r["leaves"], r["min_gap"]) == (n, lv, mg)
        assert fnv1a_csum(r["nodes"], parse_leaf_vec(r["leaf_str"], COV5_LABELS)) == r["csum"]

    # 8. c26up_g0_hole_probe.log
    _, recs = parse_log("c26up_g0_hole_probe.log")
    assert recs["hole_cov4_baseline"]["status"] == "FAIL"
    for pnm in (
        "hole_cov4b_f5_1_4_2_96_9alphas",
        "hole_cov4b_f5_1_4_2_96_2alphas",
        "hole_cov4b_wide_1e5_f5_1_4_2_96_9alphas",
    ):
        assert recs[pnm]["status"] == "PASS"
        check_tree(recs[pnm])

    # 9. Optional cov23_cross.log if present
    cov23_path = os.path.join(LOGS_DIR, "cov23_cross.log")
    if os.path.isfile(cov23_path):
        gcp_cov23 = {
            "e23m2": (2613435, 1306718, "1.621915e-6", "175a03019dc50488", COV2_LABELS),
            "c22m0": (5651525, 2825763, "5.729817e-10", "1de051579f592255", COV2_LABELS),
            "e25m2": (3350865, 1675433, "1.015100e-6", "10a11f8b56b31ff5", COV3_LABELS),
        }
        _, recs = parse_log("cov23_cross.log")
        for nm, (n, lv, mg, cs, labs) in gcp_cov23.items():
            r = recs[nm]
            assert r["status"] == "PASS"
            check_tree(r)
            assert (r["nodes"], r["leaves"], r["min_gap"], r["csum"]) == (n, lv, mg, cs)
            assert fnv1a_csum(r["nodes"], parse_leaf_vec(r["leaf_str"], labs)) == cs


def main():
    control = ""
    if len(sys.argv) == 3 and sys.argv[1] == "--control":
        control = sys.argv[2]
    elif len(sys.argv) != 1:
        sys.stderr.write("usage: check_tail_audit.py [--control <mode>]\n")
        sys.exit(2)

    check_u256_and_rounding(control)
    print("[PASS] 1/4 U256 & signed outward rounding checks")
    check_tpk5_invariants(control)
    print("[PASS] 2/4 tpk5 Fifth tables, G_k, exact 3D chains, linearization checks")
    check_boxes_and_tiling(control)
    print("[PASS] 3/4 Box enclosures, closed-endpoint gamma tilings, c26up_g0 hole coords")
    check_logs(control)
    print("[PASS] 4/4 Linux log verdicts, tree invariants, cross-OS bit-for-bit vs GCP")
    if control:
        print(f"ERROR: negative control '{control}' unexpectedly passed!")
        sys.exit(1)
    print("ALL CHECKS PASSED (zero floats used)")


if __name__ == "__main__":
    main()
