from math import isqrt
from pathlib import Path
import runpy

base = Path(__file__).resolve().parent
arc = runpy.run_path(str(base / "arc.py"))
T, high, up = (arc[t] for t in ("T", "high", "up"))
cuts = arc["cuts"][:]
cuts[7] = 80 * T // 100


def leaf(i, j, p, q, m, z, x, r, floor, v):
    assert j == 4
    if i == 5:
        return up(r - v, 2)
    h = i - 4
    dens = (min(p[1] * T // p[2], q[1] * T // q[2]), high((p, q), 0, T))
    X = high((p, p), T, 0) if x >= 0 else -high((q, q), -T, 0)
    vals = []
    # The first interval covers all norms up to 79/100.
    for t in range(79, 101):
        R = t * T // 100
        lo = (t - 1) * T // 100 if t > 79 else 0
        Z = max(floor, lo * (4 * lo - 3 * T) // T)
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
        vals.append(up(r * R - T * low, 2 * T))
    return max(vals)


def applies(tree):
    for _ in range(4):
        if len(tree) != 1:
            return False
        tree = tree[0]
    path = ()
    for _ in range(6):
        path = (path,)
    return len(tree) == 2 and path in tree and () in tree


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    arc["stem"]["tr"]["constants"]()
    assert 8 * arc["C"](5, arc["PI"]) < 3 * T
    assert 4 * arc["C"](7, 3 * arc["PI"] // 4) < 3 * T
    assert cuts[4:] == [13 * T // 100, 35 * T // 100, 55 * T // 100, 80 * T // 100]
    lib = runpy.run_path(str(base.parents[1] / "ace-v4/multiratio/replay.py"))
    assert [i for i, t in enumerate(lib["trees_N"](13)) if applies(t)] == [12314]
    counts = [arc["run"](i, 11, cuts, (4,), 0, leaf) for i in [5, 6, 7]]
    print("T12314", counts, sum(counts))
    assert counts == [275, 107, 123]
