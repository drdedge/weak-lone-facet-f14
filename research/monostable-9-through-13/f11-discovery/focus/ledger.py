"""Compare two coverage ledgers by canonical parent array. No closure credit."""

from collections import Counter
from hashlib import sha256
import json
from pathlib import Path
import runpy
import sys

HERE = Path(__file__).resolve().parent.parent


def ledger(probes, frontier, geometry):
    if not __debug__:
        raise RuntimeError("assertions required")
    data = Path(probes).read_bytes()
    assert sha256(data).hexdigest() == (
        "b9076bfc8aa0ac303c3b5603ca84574b5fb29f301dc18554a7374ba9de2b9e22"
    )
    trace = json.loads(data)
    assert all(p[0] == -1 for p, hits in trace)
    by_parent = {tuple(p[1:]): hits for p, hits in trace}
    route = runpy.run_path(str(HERE / "audit-arms/route.py"))
    route["D"][12] = route["axial"](13)
    arms = runpy.run_path(str(HERE / "compare_arms.py"))
    n, rows, previous = list(arms["snapshots"](frontier, geometry))[-1]
    trees = runpy.run_path(str(HERE.parent / "ace-v4/multiratio/replay.py"))["trees_N"](
        n
    )
    ids = set(range(len(trees)))
    assert n == 13 and len(trace) == len(by_parent) == len(trees) == len(rows) == 12486
    assert set(rows) == set(by_parent)
    public = {t: i for i, t in enumerate(sorted(trees))}
    height = arms["height"]
    outer, central = set(), set()
    group, tag = {}, {}
    for i, t in enumerate(trees):
        row = rows[i]
        assert tuple(route["children"](t)[1:]) == row
        a, b = arms["independent"](t)
        assert a == (arms["arm"]["applies"](row) or arms["leaf"]["applies"](row))
        assert b == bool(arms["two"]["profile"](row))
        if i in previous and a:
            outer.add(i)
        if i in previous and b:
            central.add(i)
        if route["first"](t):
            group[i], tag[i] = 0, "initial"
            continue
        x = route["route11"](t)
        y = route["route12"](set(route["signature"](t)))
        z = route["route8"](t) == "shared"
        hit = [s for s, v in [("covered11", x), ("covered12", y), ("covered8", z)] if v]
        assert hit == by_parent[row], (i, hit, by_parent[row])
        group[i] = 1 if x or y else 2 if z else 3
        tag[i] = y or x or ("shared" if z else "miss")
    live = previous - outer - central
    miss = {i for i in ids if group[i] == 3}
    both = live & miss
    assert len(central & outer) == 6
    for part, target in zip(
        [ids - previous, outer, central - outer, live],
        [[2545, 6540, 0, 18], [0, 2063, 0, 41], [0, 5, 0, 2], [0, 438, 139, 695]],
        strict=True,
    ):
        assert [sum(group[i] == j for i in part) for j in range(4)] == target
    assert (central - outer) & miss == {2743, 2923}
    for group_ids, expected in [
        (miss, [6, 6, 38, 78, 301, 251, 64, 11, 1]),
        (live, [0, 252, 144, 118, 431, 251, 64, 11, 1]),
        (both, [0, 4, 32, 40, 292, 251, 64, 11, 1]),
    ]:
        counts = Counter(height(trees[i]) for i in group_ids)
        assert [counts[h] for h in range(4, 13)] == expected
        assert sum(expected) == len(group_ids)
    assert Counter(tag[i] for i in live) == {
        "miss": 695,
        "22": 227,
        "shared": 139,
        "walk1": 47,
        "23": 47,
        "1.5": 43,
        "0.5": 20,
        "2.5": 15,
        "24": 10,
        "walk2": 8,
        "walk3": 7,
        "29": 6,
        "two-low": 5,
        "30": 2,
        "31": 1,
    }
    assert Counter(tuple(by_parent[rows[i]]) for i in live) == {
        (): 695,
        ("covered11", "covered12"): 190,
        ("covered12",): 170,
        ("covered8",): 139,
        ("covered11",): 78,
    }

    def numbering(keys):
        return {i: public[trees[i]] for i in keys}

    assert numbering(i for i in miss if height(trees[i]) == 4) == {
        3871: 4207,
        3872: 4208,
        7393: 10260,
        7027: 10891,
        7028: 10892,
        7441: 11288,
    }
    five = {i for i in both if height(trees[i]) == 5}
    assert numbering(five) == {6482: 8989, 7029: 10893, 7486: 11831, 7489: 11843}
    for i in five:
        assert len(trees[i]) == 2
        assert sorted(map(len, trees[i])) == [1, 2]
        assert all(arms["size"](v) == height(v) + 1 for c in trees[i] for v in c)

    def simple(t):
        return len(t) == 2 and all(arms["size"](v) == height(v) + 1 for v in t)

    pairs = sorted(
        (min(map(arms["size"], t)), i) for i, t in enumerate(trees) if simple(t)
    )
    assert pairs == list(enumerate([4765, 5888, 6597, 7077, 7509, 7719], 1))
    assert {i for k, i in pairs} <= both
    assert numbering(i for k, i in pairs) == {
        4765: 4765,
        5888: 5888,
        6597: 9021,
        7077: 10921,
        7509: 11854,
        7719: 12232,
    }

    def second(i):
        d = sorted([1 + height(v) for v in trees[i]] + [0])
        return d[-2]

    assert Counter(map(second, both)) == {
        0: 326,
        1: 255,
        2: 69,
        3: 18,
        4: 15,
        5: 11,
        6: 1,
    }
    return trees, rows, live, miss, tag


if __name__ == "__main__":
    trees, rows, live, miss, tag = ledger(*sys.argv[1:4])
    if sys.argv[4:] == ["--ids"]:
        print(
            json.dumps(
                {
                    "double_miss": sorted(live & miss),
                    "private_exclusion_probe_miss": sorted(miss - live),
                    "private_open_probe_hit": {i: tag[i] for i in sorted(live - miss)},
                }
            )
        )
    else:
        assert not sys.argv[4:]
        print(
            "Private remaining, probe misses, intersection",
            len(live),
            len(miss),
            len(live & miss),
        )
        print(
            "Probe hits on remaining",
            sorted(Counter(tag[i] for i in live - miss).items()),
        )
