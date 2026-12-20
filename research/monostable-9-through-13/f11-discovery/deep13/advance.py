"""One advance over an eight-level common path."""

import runpy
import json
from hashlib import sha256
from pathlib import Path
from functools import cache

HERE = Path(__file__).resolve().parent
w = runpy.run_path(str(HERE.parent / "walk8x/direct.py"))
f = w["tr"]
T, PI, C, up, coshi, coslo, sinhi, sinlo = (
    f[k] for k in ("T", "PI", "bound", "up", "coshi", "coslo", "sinhi", "sinlo")
)
G = w["G"]
f["TESTS"]["ninth"] = (9, 2)
R = 1150000000
Q = 750000000


def stem(a, b):
    cap = min(coshi(a), up(T * sinhi(b), R) if 2 * b <= PI else T)
    if f["compare"]("ninth", a, b, cap, 3 * C(9, PI - b), lambda _: 0, 0):
        return 1
    assert b > a + 1
    m = (a + b) // 2
    return stem(a, m) + stem(m, b)


@cache
def narrow(d):
    return -coslo(abs(d)) + up(max(R * sinhi(d), Q * sinhi(-d)), T)


@cache
def wide(d):
    return -coslo(abs(d)) + up(R * sinhi(abs(d)), T)


def check():
    if not __debug__:
        raise RuntimeError("assertions required")
    f["constants"]()
    assert 3 * sinhi(300000000) < R
    assert 2 * max(G[7], G[6]) < PI - 1560000000
    assert 3 * C(2, 2 * T) < T
    assert all(3 * coshi(2 * T - g) < T for g in G.values())
    assert stem(300000000, 2 * T) == 8
    counts = []
    for E in ((narrow, 0), (wide, Q)):
        for k in (7, 6, 5, 4):
            assert 3 * max(w["free"](k, 0), E[0](0)) < T
            counts.append(w["cover"](G.get(k, G[5]), 2 * T, k, E))
    assert counts == [
        (59, 213),
        (102, 432),
        (81, 251),
        (13, 16),
        (11, 26),
        (21, 53),
        (15, 29),
        (7, 7),
    ]
    print("Eight initial intervals, then", counts)


depth = runpy.run_path(str(HERE.parent / "outer13/census.py"))["depth"]


def applies(row):
    paths = depth(row)
    return (
        row.count(0) == 1
        and max(map(len, paths)) == 9
        and all(
            len({p[:i] for p in paths if len(p) >= j}) == 1
            for i, j in [(3, 4), (4, 5), (5, 7), (6, 9)]
        )
    )


def census():
    lib = runpy.run_path(str(HERE.parents[1] / "ace-v4/multiratio/replay.py"))
    supply = runpy.run_path(str(HERE.parent / "focus/union.py"))["supply"]
    general = runpy.run_path(str(HERE / "general.py"))["applies"]
    data = (HERE.parent / "focus/open.jsonl").read_bytes()
    assert (
        sha256(data).hexdigest()
        == "e8e5cc57abe0e282ba3c61cc093007a94322a13afee222af1d5cb9e574643ea2"
    )
    docs = list(map(json.loads, data.splitlines()))
    for k in (11, 12, 13):
        trees = lib["trees_N"](k)
        rows = [lib["parent_array"](t) for t in trees]
        wins = {i for i, p in enumerate(rows) if applies(p)}
        assert wins == {
            i
            for i, t in enumerate(trees)
            if len(t) == 1
            and not supply(t, 10, 10)
            and all(supply(t, d, j) == 1 for d, j in [(3, 4), (4, 5), (5, 7), (6, 9)])
        }
        prev = {i for i, p in enumerate(rows) if general(p)}
        both = [set(r["remaining"]) for r in docs if r["facets"] == k]
        assert len(both) == 2 and (wins | prev) <= both[0] & both[1]
        counts = len(wins), len(wins - prev), len(wins | prev)
        assert counts == {11: (8, 1, 8), 12: (41, 9, 43), 13: (166, 49, 183)}[k]
        print("F", k, "raw, further, union with general", counts)


if __name__ == "__main__":
    check()
    census()
