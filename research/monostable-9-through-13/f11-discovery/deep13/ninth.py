"""Two successive single children before a shared seven-level path."""

from pathlib import Path
from functools import cache
import runpy
import json

HERE = Path(__file__).resolve().parent
f = runpy.run_path(str(HERE.parent / "outer13/triangle.py"))
f["TESTS"]["first"] = (8, 2)
T, PI, up, C, coshi, coslo, sinhi, sinlo = (
    f[k] for k in ("T", "PI", "up", "bound", "coshi", "coslo", "sinhi", "sinlo")
)
A = 1230000000
B = 1060000000
R = 1450000000
Q = 800000000


def first(a, b):
    y = 3 * C(8, PI - b)
    cap = C(2, a)
    if b <= A:
        cap = min(cap, max(up(4 * T, 7), up(T * sinhi(b), R)))
    if f["compare"]("first", a, b, cap, y, lambda _: 0, 0):
        return 1
    assert b - a > 1, (a, b)
    mid = (a + b) // 2
    return first(a, mid) + first(mid, b)


@cache
def old(d, mode):
    co = coslo(abs(d))
    if mode == 2:
        if d < 0:
            return max(up(-co, 2) + up(R * sinhi(-d), T), -co + up(3 * sinhi(-d), 2))
        return -co + up(sinhi(d), 2)
    if d >= 0:
        return up(-co, 2) + up(R * sinhi(d), T)
    return max(
        up(-co, 2) + up((B if mode else Q) * sinhi(-d), T),
        -co + up(3 * sinhi(-d), 2) if mode else -co + sinhi(-d),
    )


def reverse(test, a, b, cap, L):
    k, m = f["TESTS"][test]
    total = 0
    prev = None
    for d in f["RAYS"]:
        h = coslo(abs(d)) + L * sinlo(d) // T
        if h <= 0:
            prev = None
            continue
        support = max(
            old(d, 2),
            C(m, PI - abs(d) - (f["CUT"] if test == "last" else 0)),
            up(cap * C(k, max(0, PI - max(abs(a + d), abs(b + d)))), T),
        )
        r = T * T // support
        z = h * r // T
        if prev:
            r0, z0 = prev
            total += r * r0 * (z * z + z * z0 + z0 * z0)
        prev = r, z
    u = T + up(T * L, 2 * B)
    m = T - up(T * L, 2 * B)
    return total * sinlo(f["DELTA"]) * L * m > 8 * u**4 * T**3


def box(test, mode, a, b):
    cap = f["radius"](test, a)
    y = 3 * C(f["TESTS"][test][0], PI - b)
    if cap <= 0 or cap * y < T * T:
        return True
    if mode == 2:
        return reverse(test, a, b, cap, 450000000)
    div = 0
    if mode == 1:
        L = cap * (T + cap) * sinlo((a + b) // 2) // (4 * T * T)
        n = (2 * Q - L) ** 4
        d = (2 * Q + L) * (2 * Q) ** 3
        div = up(3 * T * (d - n), L * n)
        assert 0 < L < 2 * Q
    return f["compare"](test, a, b, cap, y, lambda d: old(d, mode), div)


def cover(test, mode, a, b=2 * T):
    if box(test, mode, a, b):
        return 1
    assert b - a > 1, (test, mode, a, b)
    m = (a + b) // 2
    return cover(test, mode, a, m) + cover(test, mode, m, b)


def check():
    if not __debug__:
        raise RuntimeError("assertions required")
    f["constants"]()
    assert 3 * C(2, 2 * T) < T
    assert 2 * A < PI and 3 * coslo(A) > T
    assert 15 * C(8, PI) < 8 * T
    g = 380000000
    assert 32 * T < 35 * coslo(g) and 8 * sinhi(g) * T < 5 * R * coslo(g)
    assert 16 * R * R > 33 * T * T
    assert 7 * T - 4 * B < 4 * T
    assert 45 * 29 * T < 1500 * B
    counts = [first(g, A), first(A, 2 * T)]
    for test, start in [("outer", T // 2), ("middle", f["CUT"]), ("last", f["CUT"])]:
        counts.extend(cover(test, mode, start) for mode in range(3))
    assert counts == [5, 25, 21, 37, 22, 47, 30, 10, 18, 13, 5]
    print("Closed intervals", counts, sum(counts))


base = runpy.run_path(str(HERE.parent / "outer13/census.py"))


def applies(row):
    paths = base["depth"](row)
    return row.count(0) == row.count(1) == 1 and base["seven"](
        [w[2:] for w in paths if len(w) >= 2]
    )


def census():
    lib = runpy.run_path(str(HERE.parents[1] / "ace-v4/multiratio/replay.py"))
    supply = runpy.run_path(str(HERE.parent / "focus/union.py"))["supply"]
    docs = list(
        map(json.loads, (HERE.parent / "focus/open.jsonl").read_text().splitlines())
    )
    for n in (11, 12, 13):
        trees = lib["trees_N"](n)
        wins = {i for i, t in enumerate(trees) if applies(lib["parent_array"](t))}
        assert wins == {
            i
            for i, t in enumerate(trees)
            if supply(t, 1, 1) == supply(t, 2, 2) == 1
            and all(supply(t, d, j) == 1 for d, j in ((4, 5), (5, 6), (6, 9)))
            and not supply(t, 10, 10)
        }
        assert len(wins) == {11: 7, 12: 32, 13: 117}[n]
        both = [set(r["remaining"]) for r in docs if r["facets"] == n]
        assert len(both) == 2 and wins <= both[0] & both[1]
        print("F", n, "fresh in either ledger", len(wins))


if __name__ == "__main__":
    check()
    census()
