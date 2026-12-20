#!/usr/bin/env python3
"""Independent zero-float reconciliation checker for the 6+6 c27up mixed proof.

Verifies research/closeout/paths/rust66_s66p_tail/ (pinned commit ec4c6f577)
against the standalone Rust sheared-section certificate tail13.rs (byte-identical
to @a7cd22086:research/closeout/paths/shared_terminal_axial/tail13.rs).

Run from /tmp (or any directory):
    python3 -IBS /abs/path/to/research/closeout/paths/rust66_mixed_audit/reconcile_mixed.py
    python3 -IBS .../reconcile_mixed.py --negative-controls
    python3 -IBS .../reconcile_mixed.py --control <name>

Uses Python 3.12+ standard library only, exact int/Fraction arithmetic, and zero
floating-point operations anywhere.
"""

from __future__ import annotations

import argparse
import ast
from fractions import Fraction
import hashlib
from math import isqrt
from pathlib import Path
import re
import sys


AUDIT_DIR = Path(__file__).resolve().parent
TAIL_DIR = AUDIT_DIR.parent / "rust66_s66p_tail"
TAIL_LOGS = TAIL_DIR / "logs"
LINUX_LOG = AUDIT_DIR / "logs" / "tail13-linux.log"

SCALE_248 = 1 << 48
SCALE_1E6 = 1_000_000
W_FRAC = Fraction(7926, 10000)
K_FRAC = Fraction(12998, 10000)
EARLY_BALL = Fraction(1175, 1000)
WEIGHTS = (3, 4, 3, 4, 1)

EXPECTED_TAIL13_SHA256 = "a1ec1f110bcf47762bc3cff0e213531cdf62ee123ad48efbc0c7b856015b5113"
EXPECTED_MISSING = {
    "a": [3528, 3530, 3534, 3535],
    "b": [3419, 3528, 3530, 3532, 3534, 3535, 3560, 3564, 3565],
}
EXPECTED_TOTALS = {
    "a": (4092, 4, 16_338_499, 8_169_250),
    "b": (4087, 9, 24_855_649, 12_427_825),
}
ENCLOSING_PRODUCT = (
    (Fraction(25, 100), Fraction(50, 100)),
    (Fraction(44, 100), Fraction(71, 100)),
    (Fraction(6875, 10000), Fraction(8750, 10000)),
    (Fraction(89, 100), Fraction(1, 1)),
    (Fraction(0, 1), Fraction(10, 100)),
)
EXPECTED_UNION_STATS = (13113, 6557, 458, 56)

ALL_CONTROLS = (
    "missing_parent",
    "duplicate_parent",
    "bad_shear_containment",
    "bad_gamma_clip",
    "bad_tree_invariant",
    "union_double_count",
)


def check_zero_floats_self() -> None:
    src = Path(__file__).read_text(encoding="utf-8")
    tree = ast.parse(src, filename=str(Path(__file__)))
    f_name = "fl" + "oat"
    for node in ast.walk(tree):
        if isinstance(node, ast.Constant) and type(node.value).__name__ == f_name:
            raise AssertionError(f"float constant forbidden: {node.value!r}")
        if isinstance(node, ast.Call) and isinstance(node.func, ast.Name) and node.func.id == f_name:
            raise AssertionError("float() call forbidden")


def div_floor(a: int, b: int) -> int:
    assert b > 0
    return a // b


def div_ceil(a: int, b: int) -> int:
    assert b > 0
    return -((-a) // b)


def box_rat_lo(num: int, den: int) -> int:
    return div_floor(num * SCALE_248, den)


def box_rat_hi(num: int, den: int) -> int:
    return div_ceil(num * SCALE_248, den)


def root_box(mode: str) -> list[tuple[int, int]]:
    assert mode in ("a", "b")
    if mode == "a":
        g_lo = box_rat_lo(-1, 1)
        g_hi = box_rat_hi(-49, 50)
    else:
        g_lo = box_rat_lo(-49, 50)
        g_hi = box_rat_hi(-4, 5)
    return [
        (box_rat_lo(-1, 1), box_rat_hi(1, 1)),
        (box_rat_lo(0, 1), box_rat_hi(1, 1)),
        (box_rat_lo(1, 10), box_rat_hi(7926, 10000)),
        (box_rat_lo(4, 5), box_rat_hi(1, 1)),
        (g_lo, g_hi),
    ]


def reconstruct_parent(mode: str, index: int) -> list[tuple[int, int]]:
    assert 0 <= index < 4096
    box = root_box(mode)
    for shift in range(11, -1, -1):
        best_score = -1
        split_dim = 0
        for dim, ((lo, hi), w) in enumerate(zip(box, WEIGHTS)):
            score = (hi - lo) * w
            if score > best_score:
                best_score = score
                split_dim = dim
        lo, hi = box[split_dim]
        mid = div_floor(lo + hi, 2)
        assert lo < mid < hi
        if (index >> shift) & 1:
            box[split_dim] = (mid, hi)
        else:
            box[split_dim] = (lo, mid)
    return box


def box_volume(box: list[tuple[int, int]]) -> int:
    vol = 1
    for lo, hi in box:
        assert hi > lo
        vol *= hi - lo
    return vol


def verify_sha256sums() -> int:
    manifest = TAIL_DIR / "SHA256SUMS"
    lines = [ln.strip() for ln in manifest.read_text(encoding="utf-8").splitlines() if ln.strip()]
    assert len(lines) == 58, f"expected 58 SHA256SUMS entries in rust66_s66p_tail, got {len(lines)}"
    tail13_hash = None
    for line in lines:
        digest, rel = line.split(None, 1)
        rel = rel.lstrip("*")
        path = TAIL_DIR / rel
        assert path.is_file(), f"missing file in rust66_s66p_tail: {rel}"
        actual = hashlib.sha256(path.read_bytes()).hexdigest()
        assert actual == digest, f"SHA-256 mismatch for {rel}: {actual} != {digest}"
        if rel == "src/tail13.rs":
            tail13_hash = actual
    assert tail13_hash == EXPECTED_TAIL13_SHA256, f"unexpected tail13.rs SHA-256: {tail13_hash}"
    return len(lines)


def verify_math_and_domain_invariants() -> None:
    # Signed Euclidean floor / ceil sanity on negative and positive cases.
    assert (div_floor(-3, 2), div_ceil(-3, 2)) == (-2, -1)
    assert (div_floor(-4, 2), div_ceil(-4, 2)) == (-2, -2)
    assert (div_floor(3, 2), div_ceil(3, 2)) == (1, 2)

    # Exact outward containment of mathematical root domains and closed slab seam.
    ra = root_box("a")
    rb = root_box("b")
    math_a = [
        (Fraction(-1, 1), Fraction(1, 1)),
        (Fraction(0, 1), Fraction(1, 1)),
        (Fraction(1, 10), W_FRAC),
        (Fraction(4, 5), Fraction(1, 1)),
        (Fraction(-1, 1), Fraction(-49, 50)),
    ]
    math_b = math_a[:4] + [(Fraction(-49, 50), Fraction(-4, 5))]
    for rbox, mbox in ((ra, math_a), (rb, math_b)):
        for (rlo, rhi), (mlo, mhi) in zip(rbox, mbox):
            assert Fraction(rlo, SCALE_248) <= mlo
            assert Fraction(rhi, SCALE_248) >= mhi
    # Closed shared cut face at gamma = -49/50 (zero gap).
    assert Fraction(ra[4][1], SCALE_248) >= Fraction(-49, 50) >= Fraction(rb[4][0], SCALE_248)
    # Gamma dyadic overshoot at top boundary -4/5 is strictly < 1 / 2^48.
    overshoot = Fraction(rb[4][1], SCALE_248) - Fraction(-4, 5)
    assert Fraction(0, 1) <= overshoot < Fraction(1, SCALE_248)

    # Exact 5-D volume conservation across all 4,096 depth-12 children per slab.
    for mode, rbox in (("a", ra), ("b", rb)):
        vol_sum = sum(box_volume(reconstruct_parent(mode, i)) for i in range(4096))
        assert vol_sum == box_volume(rbox), f"5-D volume mismatch in slab {mode}"

    # Early-ball ratios for A2 and A3 at predecessor cosine W = 7926/10000.
    assert (1 + W_FRAC) / (2 * W_FRAC) < EARLY_BALL
    assert (2 + W_FRAC) / (3 * W_FRAC) < EARLY_BALL

    # Prefix margin 143*p > 50*(1+u) and rho, p bounds over enclosing product.
    u_lo, u_hi = ENCLOSING_PRODUCT[0]
    v_lo, v_hi = ENCLOSING_PRODUCT[1]
    p_lo, p_hi = ENCLOSING_PRODUCT[2]
    r_lo, r_hi = ENCLOSING_PRODUCT[3]
    t_lo, t_hi = ENCLOSING_PRODUCT[4]
    assert 143 * p_lo > 50 * (1 + u_hi)
    assert v_hi < W_FRAC
    assert Fraction(4, 5) <= r_lo < r_hi == Fraction(1, 1)
    assert t_lo == Fraction(0, 1) and t_hi == Fraction(1, 10)

    # Cone condition W^2 > K^2 (1 - W^2).
    assert W_FRAC * W_FRAC > K_FRAC * K_FRAC * (1 - W_FRAC * W_FRAC)

    # A4 radius cap derivative f'(d) < 0 on [W, 1] x [u_lo, u_hi]:
    # (2 + 2d) u sqrt(1 - d^2) < (2d^2 + 2d - 1) sqrt(1 - u^2).
    # Verified in exact rational arithmetic by squaring both positive sides at d=W, u=u_hi.
    d = W_FRAC
    u = u_hi
    lhs_coeff = 2 + 2 * d
    rhs_coeff = 2 * d * d + 2 * d - 1
    assert lhs_coeff > 0 and rhs_coeff > 0
    assert lhs_coeff * lhs_coeff * u * u * (1 - d * d) < rhs_coeff * rhs_coeff * (1 - u * u)

    # Exact rational check of the 4-chord 12 * int_l^h x^2 C(x) dx identity
    # where C(x) is affine through (l, y) and (h, z).
    for l, h, y, z in (
        (Fraction(1, 4), Fraction(1, 2), Fraction(3, 5), Fraction(7, 10)),
        (Fraction(2, 5), Fraction(1, 1), Fraction(11, 13), Fraction(1, 3)),
        (Fraction(0, 1), Fraction(3, 4), Fraction(2, 7), Fraction(5, 9)),
    ):
        slope = (z - y) / (h - l)
        intercept = y - slope * l

        def antideriv(x: Fraction) -> Fraction:
            return 12 * (intercept * (x ** 3) / 3 + slope * (x ** 4) / 4)

        exact_int = antideriv(h) - antideriv(l)
        chord_formula = (h - l) * (
            (3 * l * l + 2 * l * h + h * h) * y + (l * l + 2 * l * h + 3 * h * h) * z
        )
        assert exact_int == chord_formula


def load_direct_trees() -> dict[tuple[str, int], tuple[int, int]]:
    trees: dict[tuple[str, int], tuple[int, int]] = {}
    box_re = re.compile(r"^(c27up_g0([ab])_tri2\[part=(\d+)/4096\]) box=(\[.+\]) scale=(\d+) parent_nodes_total=(\d+)$")
    pass_re = re.compile(r"^(c27up_g0[ab]_tri2\[part=\d+/4096\]) \| PASS \| .*nodes (\d+) \| leaves (\d+) \{([^}]+)\}")
    for mode in ("a", "b"):
        for source in ("local", "parts"):
            path = TAIL_LOGS / f"c27up_g0{mode}_tri2-{source}-gcp.log"
            lines = path.read_text(encoding="utf-8").splitlines()
            idx = 0
            while idx < len(lines):
                line = lines[idx]
                if line.startswith("rust66_s66p_tail cmd="):
                    idx += 1
                    continue
                m = box_re.fullmatch(line)
                assert m is not None, f"malformed box line in {path.name}:{idx + 1}: {line}"
                label, m_mode, pid_s, box_s, scale_s, pnodes_s = m.groups()
                pid = int(pid_s)
                assert m_mode == mode
                assert int(scale_s) == SCALE_248
                assert int(pnodes_s) == 4095
                expected_box = reconstruct_parent(mode, pid)
                assert box_s == str(expected_box), f"box mismatch for {mode}-{pid}"

                result_line = lines[idx + 1]
                rc_line = lines[idx + 2]
                mp = pass_re.search(result_line)
                assert mp is not None, f"expected PASS line for {label}: {result_line}"
                assert mp.group(1) == label
                assert rc_line == "rc=0", f"expected rc=0 for {label}, got {rc_line}"

                nodes = int(mp.group(2))
                leaves = int(mp.group(3))
                counts_s = mp.group(4)
                bucket_sum = sum(int(x) for x in re.findall(r": (\d+)", counts_s))
                assert bucket_sum == leaves, f"bucket sum mismatch for {label}"
                assert nodes + 1 == 2 * leaves, f"tree invariant failed for {label}"
                assert (mode, pid) not in trees, f"duplicate direct parent {mode}-{pid}"
                trees[(mode, pid)] = (nodes, leaves)
                idx += 3
    return trees


def extract_tail13_transcript(text: str) -> tuple[tuple[int, int, int, int], dict[tuple[str, int], tuple[list[int], list[int], int, int, int, int]], str]:
    union_section, rest = text.split("$ tail13 --parents\n", 1)
    parents_section, control_section = rest.split("rc=0\n$ tail13 --control\n", 1)

    m_union = re.search(r"union \[.+\] \[.+\]\nPASS nodes=(\d+) leaves=(\d+) empty=(\d+) min_gap=(\d+)\nrc=0\n$", union_section)
    assert m_union is not None, "missing union PASS block in tail13 transcript"
    union_stats = tuple(int(x) for x in m_union.groups())
    assert union_stats[0] + 1 == 2 * union_stats[1]
    assert union_stats[3] > 0

    assert control_section.startswith("UNRESOLVED no_A_cut ") and control_section.endswith("rc=1\n"), (
        f"unexpected control block: {control_section!r}"
    )

    shear: dict[tuple[str, int], tuple[list[int], list[int], int, int, int, int]] = {}
    lines = [ln for ln in parents_section.splitlines() if ln.strip()]
    assert len(lines) % 2 == 0
    for i in range(0, len(lines), 2):
        mh = re.fullmatch(r"([ab])-(\d+) \[(.+)\] \[(.+)\]", lines[i])
        assert mh is not None, f"malformed shear header: {lines[i]}"
        mode, pid_s, lo_s, hi_s = mh.groups()
        pid = int(pid_s)
        lo = [int(x.strip()) for x in lo_s.split(",")]
        hi = [int(x.strip()) for x in hi_s.split(",")]
        assert len(lo) == 5 and len(hi) == 5
        mp = re.fullmatch(r"PASS nodes=(\d+) leaves=(\d+) empty=(\d+) min_gap=(\d+)", lines[i + 1])
        assert mp is not None, f"expected shear PASS line: {lines[i + 1]}"
        n, l, e, gap = (int(x) for x in mp.groups())
        assert (mode, pid) not in shear, f"duplicate shear parent {mode}-{pid}"
        shear[(mode, pid)] = (lo, hi, n, l, e, gap)
    return union_stats, shear, control_section.strip()


def verify_mixed_closeout(
    direct_trees: dict[tuple[str, int], tuple[int, int]],
    shear_records: dict[tuple[str, int], tuple[list[int], list[int], int, int, int, int]],
    clip_gamma: bool = True,
    add_union_nodes: int = 0,
) -> dict[str, tuple[int, int, int, int, int, int]]:
    assert len(direct_trees) == 8179, f"expected 8,179 direct parents, got {len(direct_trees)}"
    for mode in ("a", "b"):
        present = {pid for (m, pid) in direct_trees if m == mode}
        missing = sorted(set(range(4096)) - present)
        assert missing == EXPECTED_MISSING[mode], f"unexpected complement for g0{mode}: {missing}"
        assert len(present) == EXPECTED_TOTALS[mode][0]

    assert len(shear_records) == 13, f"expected 13 shear replacements, got {len(shear_records)}"
    expected_keys = {(m, pid) for m, pids in EXPECTED_MISSING.items() for pid in pids}
    assert set(shear_records.keys()) == expected_keys, "shear keys do not match exact complement"

    # Verify exact outward coordinate transfer and enclosing product containment.
    for (mode, pid), (lo, hi, n, l, e, gap) in sorted(shear_records.items()):
        assert (mode, pid) not in direct_trees, f"parent {mode}-{pid} appears in both direct and shear"
        assert n + 1 == 2 * l, f"shear tree invariant failed for {mode}-{pid}"
        assert 0 <= e <= l and gap > 0, f"invalid shear leaf/gap for {mode}-{pid}"

        raw = reconstruct_parent(mode, pid)
        exact_raw = [(Fraction(a, SCALE_248), Fraction(b, SCALE_248)) for a, b in raw]
        # Original (u, p, v, rho, gamma) -> sheared (u, v, p, rho, t), t = (1+gamma)/2
        mapped: list[tuple[Fraction, Fraction]] = [
            exact_raw[0],
            exact_raw[2],
            exact_raw[1],
            exact_raw[3],
        ]
        g_lo, g_hi = exact_raw[4]
        if clip_gamma:
            g_lo = max(Fraction(-1, 1), g_lo)
            g_hi = min(Fraction(-4, 5), g_hi)
        mapped.append(((1 + g_lo) / 2, (1 + g_hi) / 2))

        for j in range(5):
            r_lo = Fraction(lo[j], SCALE_1E6)
            r_hi = Fraction(hi[j], SCALE_1E6)
            assert r_lo <= mapped[j][0] < mapped[j][1] <= r_hi, (
                f"outward containment failed for {mode}-{pid} dim {j}: "
                f"[{r_lo}, {r_hi}] does not contain [{mapped[j][0]}, {mapped[j][1]}]"
            )
            enc_lo, enc_hi = ENCLOSING_PRODUCT[j]
            assert enc_lo <= r_lo < r_hi <= enc_hi, (
                f"enclosing product violation for {mode}-{pid} dim {j}"
            )

    summary: dict[str, tuple[int, int, int, int, int, int]] = {}
    for mode in ("a", "b"):
        d_nodes = sum(direct_trees[(mode, pid)][0] for pid in range(4096) if (mode, pid) in direct_trees)
        d_leaves = sum(direct_trees[(mode, pid)][1] for pid in range(4096) if (mode, pid) in direct_trees)
        s_nodes = sum(shear_records[(mode, pid)][2] for pid in EXPECTED_MISSING[mode])
        s_leaves = sum(shear_records[(mode, pid)][3] for pid in EXPECTED_MISSING[mode])
        total_nodes = 4095 + d_nodes + s_nodes + (add_union_nodes if mode == "a" else 0)
        total_leaves = d_leaves + s_leaves
        assert total_nodes + 1 == 2 * total_leaves, (
            f"joined tree invariant failed for g0{mode}: {total_nodes}+1 != 2*{total_leaves}"
        )
        exp_d, exp_s, exp_n, exp_l = EXPECTED_TOTALS[mode]
        assert (total_nodes, total_leaves) == (exp_n, exp_l), (
            f"total mismatch for g0{mode}: ({total_nodes}, {total_leaves}) != ({exp_n}, {exp_l})"
        )
        summary[mode] = (d_nodes, d_leaves, s_nodes, s_leaves, total_nodes, total_leaves)
    return summary


def run_control(
    name: str,
    direct_trees: dict[tuple[str, int], tuple[int, int]],
    shear_records: dict[tuple[str, int], tuple[list[int], list[int], int, int, int, int]],
) -> None:
    d_mut = dict(direct_trees)
    s_mut = {k: (list(v[0]), list(v[1]), v[2], v[3], v[4], v[5]) for k, v in shear_records.items()}
    if name == "missing_parent":
        del d_mut[("a", 0)]
        verify_mixed_closeout(d_mut, s_mut)
    elif name == "duplicate_parent":
        s_mut[("a", 0)] = s_mut[("a", 3528)]
        verify_mixed_closeout(d_mut, s_mut)
    elif name == "bad_shear_containment":
        lo, hi, n, l, e, gap = s_mut[("b", 3530)]
        lo[0] += 1
        s_mut[("b", 3530)] = (lo, hi, n, l, e, gap)
        verify_mixed_closeout(d_mut, s_mut)
    elif name == "bad_gamma_clip":
        verify_mixed_closeout(d_mut, s_mut, clip_gamma=False)
    elif name == "bad_tree_invariant":
        lo, hi, n, l, e, gap = s_mut[("a", 3528)]
        s_mut[("a", 3528)] = (lo, hi, n + 2, l, e, gap)
        verify_mixed_closeout(d_mut, s_mut)
    elif name == "union_double_count":
        verify_mixed_closeout(d_mut, s_mut, add_union_nodes=EXPECTED_UNION_STATS[0])
    else:
        raise ValueError(f"unknown control: {name}")


def main() -> int:
    parser = argparse.ArgumentParser(description="Independent reconciliation checker for the 6+6 mixed proof.")
    parser.add_argument("--negative-controls", action="store_true", help="Run all 6 negative controls.")
    parser.add_argument("--control", choices=ALL_CONTROLS, help="Run a single negative control (must fail).")
    args = parser.parse_args()

    check_zero_floats_self()
    sha_count = verify_sha256sums()
    verify_math_and_domain_invariants()
    direct_trees = load_direct_trees()

    gcp_text = (TAIL_LOGS / "tail13-gcp.log").read_text(encoding="utf-8")
    gcp_union, gcp_shear, gcp_ctl = extract_tail13_transcript(gcp_text)
    assert gcp_union == EXPECTED_UNION_STATS

    if LINUX_LOG.is_file():
        linux_text = LINUX_LOG.read_text(encoding="utf-8")
        assert "$ tail13\n" in linux_text and "$ tail13 --control\n" in linux_text
        linux_tail = "$ tail13\n" + linux_text.split("$ tail13\n", 1)[1]
        linux_tail = linux_tail.split("rc=1\n", 1)[0] + "rc=1\n"
        lin_union, lin_shear, lin_ctl = extract_tail13_transcript(linux_tail)
        assert lin_union == gcp_union, "Linux vs GCP union stats differ"
        assert lin_shear == gcp_shear, "Linux vs GCP individual parent outputs differ"
        assert lin_ctl == gcp_ctl, "Linux vs GCP --control output differs"
        linux_note = "Linux==GCP bit-for-bit"
    else:
        linux_note = "Linux log absent (GCP verified)"

    if args.control:
        run_control(args.control, direct_trees, gcp_shear)
        print(f"UNEXPECTED PASS for control {args.control}")
        return 0

    summary = verify_mixed_closeout(direct_trees, gcp_shear)
    print(f"PASS reconcile_mixed: {sha_count}/58 SHA256SUMS OK, 5-D volumes conserved, math invariants OK, {linux_note}")
    for mode in ("a", "b"):
        d_n, d_l, s_n, s_l, t_n, t_l = summary[mode]
        d_cnt, s_cnt, _, _ = EXPECTED_TOTALS[mode]
        print(
            f"  g0{mode}: direct={d_cnt} ({d_n} nodes, {d_l} leaves) + "
            f"shear={s_cnt} ({s_n} nodes, {s_l} leaves) + join=4095 "
            f"=> total=4096 ({t_n} nodes, {t_l} leaves)"
        )
    print(
        f"  combined: 8179 direct + 13 shear = 8192 parents "
        f"(excluded: union {gcp_union[0]} nodes, JS replay, refined child logs, local racers)"
    )

    if args.negative_controls:
        for ctl in ALL_CONTROLS:
            caught = False
            try:
                run_control(ctl, direct_trees, gcp_shear)
            except AssertionError as exc:
                caught = True
                print(f"  CONTROL CAUGHT [{ctl}]: {exc}")
            if not caught:
                print(f"FAIL: control {ctl} was not caught!", file=sys.stderr)
                return 1
        print(f"PASS negative controls ({len(ALL_CONTROLS)}/{len(ALL_CONTROLS)} caught)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
