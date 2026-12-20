"""tail26 (copy of ../lf66/tail66.py for the a26 range: only B and the file name changed).
tail66: our own exact check of the 6+6 front/rear fifth-pole tail rows (tmp/a25tailcert.json),
i.e. the rows used for fifth cotangent y <= 0 (front, id y = -1) and y >= 1.2 (rear, id y = 1201)
for poles 5 (m = 1, times 0 and 2.32) and 6 (m = 2, the 18 knots).

Test (derivation in README.md, item R6; it is the conic-support estimate with an AM-GM multiplier
mu and a tangent point z of G_3, written from the geometry):
   A g + (m-1) mu |Z| + max_y [(mu t - D0 b) y + |D0 v2 + mu Y|]/sqrt(1+y^2)  <  2 sqrt(mu m P)
with D0 = z^2/(4z^2-1), A = 2 z D0, |D0 v2 + mu Y|^2 = (D0+mu h)^2 + s^2((mu v)^2 - 2 D0 mu v
- 2 D0 mu h/(1+c)), v = .36 t; the max over y uses a Lagrange multiplier (rear) or the closed
form (front).  Each (z, mu) pair is used at both ends of its b-interval with the stored node
heights (convex left side in (b,h), concave right side in b).
usage: python3 -IB tail66.py PROOF_DATA_ZIP [--perturb]   (--perturb: heights +2%, must FAIL)
"""
import sys, json, zipfile
from fractions import Fraction as F
from math import isqrt

SC = 10 ** 18


def lo(x):
    y = isqrt((x.numerator * SC * SC) // x.denominator)
    return F(y, SC)


def hi(x):
    return lo(x) + F(1, SC)


def scale(b):
    d = 10 ** 6 + b * b
    return 2 * d * 10 ** 9 // (isqrt(d * 10 ** 12) + b * 10 ** 6 + 1) - 1876


def margin(s0, s1, b, j, t, rear, pair, h):
    z, mu = [F(i, 10 ** 9) for i in pair]
    assert F(1, 2) < z < 1 and mu > 0
    h = F(h, 10 ** 6); t = F(t, 100); s0, s1, b = F(s0, 1000), F(s1, 1000), F(b, 1000)
    m = 1 if j < 2 else 2
    D0 = z * z / (4 * z * z - 1); A = 2 * z * D0
    a = mu * t - D0 * b
    v = F(9, 25) * t
    if h >= 0:
        # d^2 is nonincreasing in s^2 when mu v^2 <= D0 (2 v + h); else we would need more care
        if not mu * v * v <= D0 * (2 * v + h):
            return None
    def d2(s):
        c = hi(1 - s * s) if h >= 0 else lo(1 - s * s)
        return (D0 + mu * h) ** 2 + s * s * ((mu * v) ** 2 - 2 * D0 * mu * v - 2 * D0 * mu * h / (1 + c))
    dd = hi(max(d2(s0), d2(s1)))
    if rear:
        lam = max(F(0), (6 * dd - 5 * a) / 61)      # any lam >= 0 is valid (5u - 6v >= 0 for y >= 1.2)
        top = hi((a + 5 * lam) ** 2 + (dd - 6 * lam) ** 2)
    else:
        top = hi(min(a, F(0)) ** 2 + dd ** 2)
    lhs = A * hi(1 + b * b) + top
    if m == 2:
        lhs += mu * hi(h * h + t * t + (s1 * v) ** 2)
    rhs = 2 * lo(mu * m * F(scale(int(b * 1000)), 10 ** 6))
    return rhs - lhs


def main():
    zp = sys.argv[1]; perturb = '--perturb' in sys.argv
    with zipfile.ZipFile(zp) as zf:
        Bs, Ss, Ts, rows, proof = json.loads(zf.read('tmp/a25tailcert.json'))
    assert Bs == list(range(1000, 1401, 50)) and Ss[:14] == [0, 50, 80, 105, 125, 145, 160, 175, 190, 200, 210, 220, 230, 240]
    lengths = [0, 232] + Ts
    data = {}
    conc = 0
    for s, t, d, fr, re in rows:
        if perturb:
            fr = [x + abs(x) // 50 + 1 for x in fr]; re = [x + abs(x) // 50 + 1 for x in re]
        data[s, t, d] = fr, re
        for v in (fr, re):
            assert len(v) == len(lengths)
            for i in range(16):    # sixth-pole knots strictly concave (as stored)
                assert (v[i + 3] - v[i + 2]) * (Ts[i + 2] - Ts[i + 1]) > (v[i + 4] - v[i + 3]) * (Ts[i + 1] - Ts[i])
                conc += 1
    cnt = 0; bad = []; worst = None
    for s, t, d, e, fr, re in proof:
        for rear, p in enumerate([fr, re]):
            for b in (d, e):
                for j, x in enumerate(lengths):
                    g = margin(s, t, b, j, x, rear, p[j], data[s, t, b][rear][j])
                    cnt += 1
                    if g is None or g <= 0:
                        bad.append((s, t, b, j, rear)); continue
                    worst = g if worst is None else min(worst, g)
    print('rows', len(rows), 'segments', len(proof), 'endpoint tests', cnt, 'concavity tests', conc,
          'min margin', float(worst) if worst is not None else None, 'failed', len(bad), bad[:4])
    print('PASS' if not bad else 'FAIL')
    sys.exit(0 if not bad else 1)


if __name__ == '__main__':
    main()
