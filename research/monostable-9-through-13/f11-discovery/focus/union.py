"""Independent shape predicates versus ARMS and the frozen probe ledger.
These counts assume the cited proofs. No geometric certificate is consumed.
"""

from collections import Counter
from pathlib import Path
from itertools import combinations
from functools import cache
import json
import runpy
import sys

HERE = Path(__file__).resolve().parent
ledger = runpy.run_path(str(HERE / "ledger.py"))["ledger"]
eight = runpy.run_path(str(HERE / "eight.py"))["applies"]
arms = runpy.run_path(str(HERE.parent / "compare_arms.py"))


def select_extended(paths):
    anchors = [a for a in paths if len(a) in (1, 2)]
    for a, b in combinations(anchors, 2):
        if all(
            len(p) <= 3
            or (p[: len(a)] == a and len(p) <= len(a) + 3)
            or (p[: len(b)] == b and len(p) <= len(b) + 3)
            for p in paths
        ):
            return a[-1], b[-1]
    return None


def select(row):
    paths = arms["arm"]["depth"](row)
    low = max(map(len, paths)) <= 5
    single = low and any(
        all(len(p) < 4 or p[0] == a for p in paths)
        for a, r in enumerate(row, 1)
        if not r
    )
    pair = low and any(
        all(len(p) < 3 or p[1] in (a, b) for p in paths)
        for a, b in combinations([p[-1] for p in paths if len(p) == 2], 2)
    )
    terminals = [p for p in paths if len(p) == 5]
    four = [p for p in paths if len(p) == 4]
    fork = low and len(terminals) == 1
    if fork:
        w = terminals[0]
        fork = (
            sum(p[0] != w[0] for p in four) <= 1
            and sum(p[0] == w[0] and p[1] != w[1] for p in four) <= 1
        )
    return single, eight(row), pair, fork, low and bool(select_extended(paths))


@cache
def height(t):
    return max((1 + height(c) for c in t), default=0)


def supply(t, i, j):
    # Number of vertices at level i whose subtree reaches level j.
    if i == 0:
        return int(height(t) >= j)
    return sum(supply(c, i - 1, j - 1) for c in t)


def by_branch(t):
    # Use a root child itself, or choose any subset of its children
    # that contains all children whose subtrees exceed the free depth.
    sizes = {0}
    for c in t:
        required = supply(c, 1, 3)
        allowed = set(range(required, len(c) + 1))
        if height(c) <= 3:
            allowed.add(1)
        # Use the parent and one child together iff every terminal
        # at absolute depth five is under that one child.
        if c and supply(c, 1, 4) <= 1:
            allowed.add(2)
        sizes = {m + n for m in sizes for n in allowed if m + n <= 2}
    return 2 in sizes


def by_supply(t):
    low = height(t) <= 5
    single = low and bool(t) and supply(t, 1, 4) <= 1
    high = (
        len(t) == 1
        and height(t) == 8
        and all(supply(t, i, j) == 1 for i, j in [(3, 4), (4, 5), (5, 8)])
    )
    pair = low and supply(t, 2, 2) >= 2 and supply(t, 2, 3) <= 2
    fork = low and supply(t, 5, 5) == 1
    if fork:
        (p,) = [c for c in t if height(c) == 4]
        (q,) = [c for c in p if height(c) == 3]
        fork = (
            supply(t, 4, 4) - supply(p, 3, 3) <= 1
            and supply(p, 3, 3) - supply(q, 2, 2) <= 1
        )
    return single, high, pair, fork, low and by_branch(t)


def main(probes, frontier, geometry):
    T, rows, live, miss, tags = ledger(probes, frontier, geometry)
    u = runpy.run_path(str(HERE.parent.parent / "ace-v4/multiratio/replay.py"))
    for n, p, pre in arms["snapshots"](frontier, geometry):
        trees = u["trees_N"](n)
        hits = [set() for _ in range(5)]
        for i, (t, row) in enumerate(zip(trees, p, strict=True)):
            assert tuple(u["parent_array"](t)) == row
            verdicts = select(row)
            assert verdicts == by_supply(t), (n, i)
            for s, v in zip(hits, verdicts, strict=True):
                if v:
                    s.add(i)
        previous = {
            i
            for i in pre
            if not (arms["arm"]["applies"](p[i]) or arms["leaf"]["applies"](p[i]))
        }
        dual = {i for i in previous if arms["two"]["profile"](p[i])}
        single, deep, weak, fork, strong = hits
        base = previous - dual
        assert weak <= strong and strong & dual == {432, 1122}
        assert not (single & dual or deep & dual)
        assert (
            tuple(map(len, hits))
            == {
                11: (1317, 32, 1040, 243, 1345),
                12: (2973, 117, 2371, 578, 3086),
                13: (6648, 373, 5308, 1324, 7069),
            }[n]
        )
        h5 = {i for i, t in enumerate(trees) if height(t) == 5}
        assert len(h5) == {11: 498, 12: 1323, 13: 3405}[n]
        assert h5 - strong == ({7029, 10156} if n == 13 else set())
        assert not (h5 - strong - single - fork)
        six = {
            i
            for i, t in enumerate(trees)
            if height(t) == 6 and len(t) == 1 and by_branch(t[0])
        }
        assert six == {
            i
            for i, row in enumerate(p)
            if row.count(0) == 1
            and max(map(len, paths := arms["arm"]["depth"](row))) == 6
            and select_extended([q[1:] for q in paths if q])
        }
        assert len(six) == {11: 180, 12: 498, 13: 1323}[n]
        for start, use in [(previous, False), (base, True)]:
            steps = [
                start,
                start - deep,
                start - deep - strong,
                start - deep - strong - single - fork,
                start - deep - strong - single - fork - six,
            ]
            lengths = list(map(len, steps))
            assert (
                lengths
                == {
                    (11, False): [39, 31, 22, 22, 21],
                    (11, True): [34, 26, 19, 19, 19],
                    (12, False): [246, 207, 157, 157, 147],
                    (12, True): [239, 200, 152, 152, 142],
                    (13, False): [1279, 1130, 877, 876, 820],
                    (13, True): [1272, 1123, 872, 871, 815],
                }[n, use]
            )
            assert not (steps[-1] & h5)
            if n == 11:
                marks = sum(len(arms["marks"][i]) for i in steps[-1])
                assert marks == (90 if use else 95)
            if sys.argv[4:] == ["--ids"]:
                print(
                    json.dumps(
                        {
                            "facets": n,
                            "central_credit": use,
                            "remaining": sorted(steps[-1]),
                        }
                    )
                )
            else:
                print(
                    "F",
                    n,
                    "central credit",
                    use,
                    "ARMS, eight, strong pair, single and fork, six",
                    lengths,
                )
                if n == 11:
                    print("Remaining marks", marks)
        if n != 13:
            continue
        assert T == trees and p == rows and live == base
        assert [len(live & s) for s in hits] == [49, 149, 227, 85, 251]
        assert live & weak == {i for i in live if tags[i] == "22"}
        assert h5 & single - strong == {10156}
        assert h5 & fork - strong == {7029}
        assert live & single & miss == {6482}
        assert live & fork & miss == {7029}
        expected_anchors = {
            6482: (5, 9),
            7029: None,
            7486: (2, 9),
            7489: (2, 6),
            10156: None,
        }
        for i, expected in expected_anchors.items():
            assert select_extended(arms["arm"]["depth"](rows[i])) == expected
            if not sys.argv[4:]:
                print(
                    "T",
                    i,
                    "anchors",
                    expected,
                    "single",
                    i in single,
                    "fork",
                    i in fork,
                )
        full = live - deep - strong - single - fork
        assert full - six == steps[-1]
        for title, ids, expected in [
            ("ARMS", live, (695, 577)),
            ("eight", live - deep, (685, 438)),
            ("strong pair", live - deep - strong, (682, 190)),
            ("single and fork", full, (681, 190)),
            ("six", full - six, (675, 140)),
            (
                "six without central credit",
                previous - deep - strong - single - fork - six,
                (677, 143),
            ),
        ]:
            split = len(ids & miss), len(ids - miss)
            assert split == expected
            if not sys.argv[4:]:
                print("F13 left after", title, "probe misses / hits", *split)
        assert len(full & six & miss) == 6
        counts = Counter(height(trees[i]) for i in full - six)
        assert [counts[j] for j in range(6, 13)] == [88, 118, 282, 251, 64, 11, 1]
        if not sys.argv[4:]:
            print("Final heights", sorted(counts.items()))


if __name__ == "__main__":
    if sys.argv[4:] not in ([], ["--ids"]):
        raise ValueError("Expected PROBES FRONTIER GEOMETRY [--ids]")
    main(*sys.argv[1:4])
