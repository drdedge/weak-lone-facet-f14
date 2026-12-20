from pathlib import Path
import runpy
import json
from hashlib import sha256

HERE = Path(__file__).resolve().parent
n = runpy.run_path(str(HERE / "ninth.py"))
w = runpy.run_path(str(HERE.parent / "walk13/walk.py"))
T, PI, C, up, coslo, coshi, sinlo, sinhi = (
    n[k] for k in ("T", "PI", "C", "up", "coslo", "coshi", "sinlo", "sinhi")
)
B = n["B"]
G = w["G"]


def free(k, d, mode):
    return w["free"](k, d, (mode, 0, n["old"]))


def cap(k, a):
    if k == 6:
        return C(2, a)
    if k == 5:
        return C(3, a) if 2 * a <= 3 * G else up(C(2, G) * coshi(a - G), T)
    return w["tr"]["radius"]("last", a)


def reverse(a, b, k):
    c = cap(k, a)
    if c <= 0 or 3 * c * C(k, PI - b) < T * T:
        return True
    L = 450000000
    total = 0
    prev = None
    for d in n["f"]["RAYS"]:
        h = coslo(abs(d)) + L * sinlo(d) // T
        if h <= 0:
            prev = None
            continue
        support = max(
            free(k, d, 2), up(c * C(k, max(0, PI - max(abs(a + d), abs(b + d)))), T)
        )
        r = T * T // support
        z = h * r // T
        if prev:
            r0, z0 = prev
            total += r * r0 * (z * z + z * z0 + z0 * z0)
        prev = r, z
    u = T + up(T * L, 2 * B)
    m = T - up(T * L, 2 * B)
    return total * sinlo(n["f"]["DELTA"]) * L * m > 8 * u**4 * T**3


def cover(a, b, k):
    if reverse(a, b, k):
        return 1
    assert b - a > 1000, (k, a, b)
    m = (a + b) // 2
    return cover(a, m, k) + cover(m, b, k)


def check():
    if not __debug__:
        raise RuntimeError("assertions required")
    # Includes the old-root angle bounds and reverse-slope constants.
    n["check"]()
    J = w["tr"]["CUT"]
    assert J == 280000000 and G == 550000000
    assert 5 * G < 2 * (PI - 1560000000)
    assert 3 * coshi(2 * T - G) < T
    assert all(3 * free(k, 0, mode) < T for k in (6, 5, 4) for mode in range(3))
    # The effective subtraction δ=1/10 is conservative through λ=1/2.
    assert 21 * 16**3 < 6 * 11**4
    rev = [cover(G if k == 6 else J, 2 * T, k) for k in (6, 5, 4)]
    assert rev == [20, 13, 5]
    print("Reverse", rev)
    counts = [
        w["cover"](G if k == 6 else J, 2 * T, k, (mode, mode, n["old"]))
        for mode in (0, 1)
        for k in (6, 5, 4)
    ]
    assert counts == [(131, 666), (48, 109), (15, 15), (115, 501), (30, 70), (9, 9)]
    print("Normal and wedge modes", counts)


def applies(row):
    paths = n["base"]["depth"](row)
    return (
        row.count(0) == row.count(1) == 1
        and max(map(len, paths)) == 9
        and all(
            len({w[:i] for w in paths if len(w) >= j}) == 1
            for i, j in [(4, 6), (5, 7), (6, 9)]
        )
    )


def census():
    lib = runpy.run_path(str(HERE.parents[1] / "ace-v4/multiratio/replay.py"))
    direct = runpy.run_path(str(HERE.parent / "walk13/count.py"))["direct"]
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
            if len(t) == len(t[0]) == 1
            and max(lib["depths"](rows[i])) == 9
            and direct(t[0][0])
        }
        assert len(wins) == {11: 7, 12: 34, 13: 134}[k]
        assert {i for i, p in enumerate(rows) if n["applies"](p)} <= wins
        both = [set(r["remaining"]) for r in docs if r["facets"] == k]
        assert len(both) == 2 and wins <= both[0] & both[1]
        print("F", k, "fresh in either ledger, including ninth.py", len(wins))


if __name__ == "__main__":
    check()
    census()
