"""Alternative hull and interval checks, sharing the arc fan and cosine evaluator."""

from fractions import Fraction as Q
from math import isqrt
from pathlib import Path
import runpy

j = runpy.run_path(str(Path(__file__).with_name("joint.py")))
T, arc = j["T"], j["arc"]


def replay(i, M, p, q, N, h, budget, rows, dual, factors):
    n = len(rows)
    assert n == 2 * N + 1 and all(v >= 0 for v in dual)
    assert rows == [(-z, -x) for z, x, _, _ in arc["rays"](N, h)]

    def area(i, j):
        return rows[i][0] * rows[j][1] - rows[i][1] * rows[j][0]

    # Intersect the upper bounds from every bracketing pair directly.
    hull = list(map(Q, factors))
    for a in range(n - 2):
        for b in range(a + 2, n):
            d = area(a, b)
            if d == 0:
                assert a == 0 and b == n - 1
                continue
            assert d > 0
            for k in range(a + 1, b):
                v = factors[a] * area(k, b) + factors[b] * area(a, k)
                if v * hull[k].denominator < hull[k].numerator * d:
                    hull[k] = Q(v, d)
    budget += sum(u * (a - b) for u, a, b in zip(dual, factors, hull))
    # Dynamic program over disjoint intervals ending at or before t.
    # A state records exactly which labels remain available.
    best = [[Q(0)] * 4 for _ in range(n + 1)]
    for end in range(1, n + 1):
        best[end] = best[end - 1][:]
        z = x = 0
        offset = Q(0)
        for k in reversed(range(end)):
            z += dual[k] * T * rows[k][0]
            x += dual[k] * T * rows[k][1]
            offset += dual[k] * hull[k]
            r = isqrt(z * z + x * x) + 1
            axial = arc["high"]((p, q), z, x)
            costs = (Q(z + r, 2), Q(M * arc["score"](12 - i, axial, r), T))
            for label, cost in zip((1, 2), costs):
                for mask in (label, 3):
                    best[end][mask] = max(
                        best[end][mask], best[k][mask - label] + cost - offset
                    )
    return best[-1][3] < budget


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    arc["stem"]["tr"]["constants"]()
    for i, box, n, h in j["cases"]:
        assert arc["test"](i, box, paired=(replay, [(n, h)]))
    print("All-pairs hull and dynamic program", len(j["cases"]))
