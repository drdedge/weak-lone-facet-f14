"""support27: our own exact check of the a27 pole-5/6 support table (tmp/a27support.json: multipliers mu
per b-interval x fifth-cotangent strip x time, heights h per b-node x strip x time).

Claim checked (derivation in README, item S27): for the pivot-3 arm, Q = k q, B3 = b e + c D + s w,
Z = -tJ + hD, and the fifth pole with cotangent y in the strip [y0, y1],
   g/2 + (j-1) mu |Z| + max_{y in strip} (a y + W)/sqrt(1+y^2) < 2 sqrt(j mu P(b)),
   a = mu t - b/2,  W^2 >= (1/2 + mu h)^2 + max(0, S^2 ((mu v)^2 - mu v - mu h/(2 or 1.97))),  v = .36 t,
which gives k q5.Z < 1 (j = 1, t = 0, 2.32) and k q6.Z < 1 (j = 2, the 18 time knots).  Each (mu, h)
is tested at both ends of its b-interval (left side convex in (b, h), right side concave in b).
usage: python3 -IB support27.py PROOF_DATA_ZIP LF66B_DIR [--perturb]   (--perturb: heights + 2%)
"""
import sys, json, zipfile
from fractions import Fraction as F
from math import isqrt, floor

sys.path.insert(0, sys.argv[2])
import geo27 as P

SC = 1 << 64
S = F(24, 100); BETA = F(36, 100)


def lo(x):
    return F(isqrt((x.numerator * SC * SC) // x.denominator), SC)


def hi(x):
    return lo(x) + F(1, SC)


def lhs(b, mu, h, t, j, y0, y1):
    g = hi(1 + b * b)
    v = BETA * t
    a = mu * t - b / 2
    tau = (mu * v) ** 2 - mu * v - mu * h / (2 if h >= 0 else F('1.97'))
    W = hi((F(1, 2) + mu * h) ** 2 + max(F(0), S * S * tau))
    assert W > 0
    # phi(y) = (a y + W)/sqrt(1+y^2) increases for y < a/W and decreases after
    if y0 is not None and a < y0 * W:
        y = y0
    elif y1 is not None and a > y1 * W:
        y = y1
    else:
        y = None
    if y is None:
        w = hi(a * a + W * W)
    else:
        num = W + a * y
        w = num / (lo(1 + y * y) if num >= 0 else hi(1 + y * y))
    out = g / 2 + w
    if j == 2:
        out += mu * hi(t * t * (1 + (BETA * S) ** 2) + h * h)
    return out


def main():
    zp = sys.argv[1]; perturb = '--perturb' in sys.argv
    with zipfile.ZipFile(zp) as zf:
        Bs, Ts, Ys, mu, U = json.loads(zf.read(P.SUP))
    assert Bs == P.B and Ts == P.T and Ys == P.Y
    assert len(mu) == len(P.B) - 1 and len(U) == len(P.B)
    times = [0, P.T[-1]] + P.T
    strips = list(zip(P.Y, P.Y[1:]))
    n = 0; bad = []; worst = None
    for i in range(len(P.B) - 1):
        for node in (i, i + 1):
            bi = P.B[node]; b = F(bi, 1000); Pb = F(P.scale(bi), 10 ** 6)
            for u, (y0, y1) in enumerate(strips):
                for jj, t0 in enumerate(times):
                    m = F(mu[i][u][jj], 10 ** 9); h = F(U[node][u][jj], 10 ** 6)
                    if perturb:
                        h += abs(h) / 50 + F(1, 10 ** 6)
                    assert m > 0
                    j = 1 if jj < 2 else 2
                    L = lhs(b, m, h, F(t0, 100), j, None if y0 is None else F(y0, 1000), None if y1 is None else F(y1, 1000))
                    R = 2 * lo(j * m * Pb)
                    n += 1
                    if not L < R:
                        bad.append((bi, u, jj))
                    else:
                        worst = R - L if worst is None else min(worst, R - L)
    print('endpoint tests', n, 'failed', len(bad), bad[:4], 'min gap', float(worst) if worst is not None else None)
    print('PASS' if not bad else 'FAIL')
    sys.exit(0 if not bad else 1)


if __name__ == '__main__':
    main()
