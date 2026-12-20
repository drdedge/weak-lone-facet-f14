"""Joint lower hull and two disjoint winning intervals for T4765."""

from pathlib import Path
import runpy
from math import isqrt
from fractions import Fraction as F

base = Path(__file__).resolve().parent
arc = runpy.run_path(str(base / "arc.py"))
T, score, high, up = (arc[k] for k in ("T", "score", "high", "up"))


def joint(i, M, p, q, N, h, budget, rows, dual, factors):
    def det(a, b):
        u, v = rows[a]
        x, y = rows[b]
        return abs(u * y - v * x)

    stack = []
    for b in range(len(rows)):
        stack.append(b)
        while len(stack) > 2:
            x, y, z = stack[-3:]
            d = det(x, z)
            if (
                not d
                or d * factors[y] < det(y, z) * factors[x] + det(x, y) * factors[z]
            ):
                break
            stack.pop(-2)
    hull = factors[:]
    for x, z in zip(stack, stack[1:]):
        for y in range(x + 1, z):
            hull[y] = F(det(y, z) * factors[x] + det(x, y) * factors[z], det(x, z))
    budget += sum(d * (f - b) for d, f, b in zip(dual, factors, hull))
    if budget <= 0:
        return False
    n = len(rows)
    left = [[0] * (n + 1) for _ in range(2)]
    right = [[0] * (n + 1) for _ in range(2)]
    for a in range(n):
        Z = X = V = 0
        for b in range(a, n):
            z, x = rows[b]
            Z += dual[b] * z * T
            X += dual[b] * x * T
            V += hull[b] * dual[b]
            r = isqrt(Z * Z + X * X) + 1
            vals = [up(r + Z, 2), up(M * score(12 - i, high((p, q), Z, X), r), T)]
            for k, g in enumerate(vals):
                loss = g - V
                if loss >= budget:
                    return False
                left[k][b + 1] = max(left[k][b + 1], loss)
                right[k][a] = max(right[k][a], loss)
    for k in range(2):
        for a in range(1, n + 1):
            left[k][a] = max(left[k][a], left[k][a - 1])
            right[k][n - a] = max(right[k][n - a], right[k][n - a + 1])
    gain = max(left[k][j] + right[1 - k][j] for k in range(2) for j in range(n + 1))
    return gain < budget


# Each row includes a closed angle and radius box, then fan size and tilt.
cases = [
    (3, (3772, 3773, 608723956, 609049477), 24, 6),
    (4, (3357, 3358, 661783852, 662109373), 16, 6),
    (5, (3891, 3892, 666341145, 666666666), 16, 11),
    (3, (3772, 3773, 609374998, 609700518), 32, 6),
    (4, (3359, 3360, 664062499, 664388019), 32, 6),
    (5, (3945, 3946, 666341145, 666666666), 24, 6),
    (3, (3773, 3774, 611328123, 611653644), 64, 6),
    (4, (3361, 3362, 666341145, 666666666), 96, 6),
    (5, (3996, 3997, 666341145, 666666666), 64, 9),
]


def check():
    if not __debug__:
        raise RuntimeError("enable assertions")
    arc["stem"]["tr"]["constants"]()
    for i, box, n, h in cases:
        assert not arc["test"](i, box, free=1)
        assert arc["test"](i, box, paired=(joint, [(n, h)]))
        print(i, box, n, h)


if __name__ == "__main__":
    check()
