"""Earlier side leaves in the eleven-edge crossing comparison."""

from math import isqrt
import runpy
from fractions import Fraction as Q
from pathlib import Path

a = runpy.run_path(str(Path(__file__).with_name("crown.py")))
arc = a["arc"]
T, high, up = (arc[k] for k in ("T", "high", "up"))
cuts = a["f"]["cuts"]


def leaf(i, j, p, q, m, z, x, r, floor, v):
    if j >= 5:
        return up(r - v, 2)
    h = i - j
    dens = (min(p[1] * T // p[2], q[1] * T // q[2]), high((p, q), 0, T))
    X = high((p, p), T, 0) if x >= 0 else -high((q, q), -T, 0)
    # For a lower endpoint below (j-1)/j, the tangent is nonpositive.
    best = None
    start = [0, 32, 61, 69, 79][j]
    for t in range(100, start - 1, -1):
        R = t * T // 100
        # At all smaller radii the existing lower score v still holds.
        if best is not None and r * R - T * v <= best * 2 * T:
            break
        lo = (t - 1) * T // 100 if t > start else 0
        Z = max(floor, lo * (j * lo - (j - 1) * T) // T)
        if Z > R or (m > R and not (i == 4 and j == 3)):
            continue
        Q = h * m - (h - 1) * R if x >= 0 else R
        low = v
        if dens[0]:
            low = max(
                low,
                min(
                    min(z * den - x * X, 0) * R // den
                    + (max(z * den - x * X, 0) * Z + T * x * Q) // den
                    for den in dens
                ),
            )
        if z >= 0:
            low = max(low, z * Z - abs(x) * (isqrt(R * R - Z * Z) + 1))
        value = up(r * R - T * low, 2 * T)
        best = value if best is None else max(best, value)
    assert best is not None
    return best


def applies(t):
    h = max(a["lib"]["depths"](a["lib"]["parent_array"](t)))
    if h > 11:
        return False
    for _ in range(11 - h):
        t = (t,)
    for _ in range(3):
        if len(t) != 1:
            return False
        t = t[0]
    for _ in range(4):
        nonleaves = [v for v in t if v]
        if len(nonleaves) != 1:
            return False
        t = nonleaves[0]
    layer = [t]
    for _ in range(4):
        layer = [v for u in layer for v in u]
    return layer == [()]


def independent(p):
    paths = [()]
    for i, v in enumerate(p, 1):
        paths.append(paths[v] + (i,))
    h = max(map(len, paths))
    return (
        h <= 11
        and sum(len(q) == h for q in paths) == 1
        and all(
            len({q[:k] for q in paths if len(q) >= k + int(k >= h - 7)}) == 1
            for k in range(1, h - 3)
        )
    )


def check():
    if not __debug__:
        raise RuntimeError("assertions required")
    arc["stem"]["tr"]["constants"]()
    for j in range(1, 5):
        t = Q(4, 5) * (1 + Q(3, 5 * (7 - j)))
        assert 1 - j * (1 - t) > 0
        assert (max(1, t * j) + 2) * (1 - t) < Q(48, 100)
    assert 3 * 69 * 31 * 3 < 2 * 100**2
    assert cuts == [i * T // 100 for i in (100, 10, 16, 5, 13, 35, 55, 80)]
    trees = a["lib"]["trees_N"](13)
    hits = {i for i, t in enumerate(trees) if applies(t)}
    assert hits == {
        i for i, t in enumerate(trees) if independent(a["lib"]["parent_array"](t))
    }
    print("Early leaves", len(hits))
    counts = [arc["run"](i, 11, cuts, (3, 4, 5, 6), 0, leaf) for i in (4, 5, 6, 7)]
    print("Crossing counts", counts)
    assert counts == [2861, 319, 216, 218]


if __name__ == "__main__":
    check()
