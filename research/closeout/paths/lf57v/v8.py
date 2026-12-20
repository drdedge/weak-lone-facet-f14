"""v8: exact check of the L3 positive budgets used by the 5+7 records (item V8), with our own code.

  a41q_* (46) and a41r_* (26)  long third pivot, b in [-.14, .80]: the budget tables M (4 x 17:
        b-end x z-end rows, 17 length knots) with the stored plans (per length interval: nb x nk
        small boxes, each with an x-partition of [0, 1] and a test pole per x-segment).
  h40high_* (20) 'bud'          long third pivot, b in [.80, 1.70]: pivot-only budgets (4 x 17).

Claim of a budget entry (README section 3): with Y = x J + h D (h >= 0 on the long side), measured
coordinate X = x + eps h (eps = .07), and the section S of the body by the plane,
      12 * integral over S of (X)_+^2   <=   M(b, z, k) / 10^7
for every pivot cotangent b, azimuth z and length factor k of the box, where M(b, z, k) is the
bilinear interpolation of the stored table in (b, k) at a z-end (and, between the two z-ends,
by the convexity argument of section 3).

Exactness: Fractions throughout; square roots and u = cos(arccot(b)/3) by integer bisection
(ang.sqrt_iv, ang.u3_iv), each used in the conservative direction.
The archive's checkers s41replay.py, h41control.py and h40review.py were read as text only.

usage: python3 -IB v8.py PROOF_DATA_ZIP {a41|high} [--neg]
  --neg: negative control; each table's smallest-gap entry is lowered to just below the computed
         bound (and, separately, every budget lowered by 0.1 %), and the check must fail.
"""
import sys, os, time
from fractions import Fraction as Fr
from itertools import product, pairwise

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import ang as A  # noqa: E402

EPS = Fr(7, 100)
BETA = A.BETA
B2 = A.B2
K = (1000, 1001, 1002, 1004, 1006, 1009, 1013, 1018, 1025, 1035, 1050, 1070, 1095, 1125, 1165, 1215, 1285)
A3 = (-140, -80, -20, 40, 90, 130, 170, 200, 230, 260, 290, 320, 350, 380, 410, 440, 480, 520, 560, 600, 650, 700, 750, 800)
T3 = (800, 850, 900, 1000, 1100, 1200, 1300, 1400, 1500, 1600, 1700)
D1, D2 = Fr(157644, 100000), Fr(3069, 10000)      # P(t) >= D1 + D2 (t - .8) for t >= .8


class Fail(Exception):
    pass


def need(c, msg):
    if not c:
        raise Fail(msg)


def sq(x):
    return A.sqrt_iv(x)


def pivot_data(b):
    """(H_up, V_lo, g_up) with H = g/u^3, V = g u^3, u = cos(arccot(b)/3)."""
    u = A.u3_iv(b)
    g = sq(1 + b * b)
    return g[1] / u.lo ** 3, g[0] * u.lo ** 3, g[1]


def check_tangent():
    """P(t) = 2(1+t^2)(sqrt(1+t^2) - t) is convex (P'' = 6(g-t)^2/g > 0, g = sqrt(1+t^2));
    P(.8) > D1 and P'(.8) > D2, P'(t) = 6t/(g+t) - 2.  So P(t) >= D1 + D2 (t - .8) for t >= .8."""
    t = Fr(4, 5)
    g = sq(1 + t * t)
    need(2 * (1 + t * t) * (g[0] - t) > D1, 'P(.8)')
    need(6 * t / (g[1] + t) - 2 > D2, "P'(.8)")


def cube_int(x0, x1, y0, y1):
    """exact integral over [x0, x1] of (4/eps)((x + eps h)^3 - x^3), h affine from y0 to y1
    (= 12 x^2 h + 12 eps x h^2 + 4 eps^2 h^3, integrated); Simpson is exact for cubics."""
    def F(x, h):
        return 4 * ((x + EPS * h) ** 3 - x ** 3) / EPS
    xm, hm = (x0 + x1) / 2, (y0 + y1) / 2
    return (x1 - x0) * (F(x0, y0) + 4 * F(xm, hm) + F(x1, y1)) / 6


class BoxQ:
    """one small box [b0, b1] x [z0, z1] x [k0, k1] with its x-plan."""

    def __init__(self, b0, b1, z0, z1, k0, k1, plan, stats):
        self.B = (b0, b1)
        self.Z = (z0, z1)
        self.Kk = (k0, k1)
        self.stats = stats
        self.cmin = sq(1 - z1)[0]
        self.safe = BETA * (z1 - z0) ** 2 / (8 * self.cmin ** 3)      # z-curvature allowance per unit x
        loss = (b1 - b0) ** 2 / 12                                     # V'' = 2u/(3 g^3) <= 2/3
        self.pd = []
        for b in self.B:
            H, V, G = pivot_data(b)
            need(V > loss, 'V_-')
            self.pd.append((H, V - loss, G))
        self.segs = self.parse(plan)

    def parse(self, plan):
        need(type(plan) is list and plan, 'plan')
        x = 0
        out = []
        for p in plan:
            need(type(p) is list and all(type(t) is int for t in p), 'plan ints')
            y, mode, *L = p
            need(x < y <= 10 ** 6 and mode in (1, 2, 3, 4), 'segment')
            if mode == 3:
                need(not L, 'mode 3 params')
                L = [0, 0, 0, 0]
            need(len(L) == 4 and min(L) >= 0, 'params')
            if mode == 4:
                need(L[1] == L[3] == 0, 'mode 4 params')
            elif mode in (1, 2):
                need(min(L) > 0, 'mode 1/2 params')
                if mode == 2:
                    need(2 * L[1] > 10 ** 9 and 2 * L[3] > 10 ** 9, 'v > 1/2')
            out.append((mode, Fr(x, 10 ** 6), Fr(y, 10 ** 6), (Fr(L[0], 10 ** 9), Fr(L[1], 10 ** 9)), (Fr(L[2], 10 ** 9), Fr(L[3], 10 ** 9))))
            self.stats['modes'][mode - 1] += 1
            if mode == 4 and max(L[0], L[2]) > 0:
                self.stats['modes'][4] += 1
            x = y
        need(x == 10 ** 6, 'x cover')
        return out

    def heights(self, mode, x, lam, v):
        """upper heights h_+(x) at the 8 corners (order: b, z, k), before the z allowance."""
        out = []
        for i, j, l in product(range(2), repeat=3):
            b, z, k = self.B[i], self.Z[j], self.Kk[l]
            H, V, G = self.pd[i]
            clo, chi = sq(1 - z)
            r = b + BETA * z
            if mode == 3:                            # pivot alone: h <= (kH - x(b + beta z))/c
                num = k * H - x * r
                val = num / (clo if num >= 0 else chi)
            elif mode == 4:                          # third test (L2, b_2 >= .8), delta = lam
                d = lam
                need(V * V > k * k * (max(Fr(0), b) ** 2 + z), 'L2.D > 0 forced')
                p = k * (1 + d) / V
                U = p * b - x
                need(U <= D2 * d, 'U <= .3069 delta')
                R = D1 * d - Fr(4, 5) * U
                rad = R * R - z * (p - BETA * x) ** 2
                need(R > 0 and rad > 0, 'R > sqrt(z)|W|')
                val = p * chi - sq(rad)[0]
            else:                                    # tests (i) L1 and (ii) L2 with multiplier lam
                p = lam * k
                need(p * self.cmin ** 2 > k * H - x * (b + BETA * self.Z[0]), 'pc > H_p(x)')
                if mode == 1:
                    U = p * (b + v * G) - x
                    R = 4 * lam * V - p * G / (2 * v) - U - 2
                else:
                    need(2 * v > 1, 'v > 1/2')
                    U = p * b - x
                    R = ((lam * V - 1) * (4 - 1 / (v * v)) - U) / (2 * v)
                rad = R * R - U * U - z * (p - BETA * x) ** 2
                need(R > 0 and rad > 0, 'R > |(U, sqrt z W)|')
                val = p * chi - sq(rad)[0]
            out.append(max(Fr(0), val))
        if mode == 4:                                # b-interpolation of V_- h_+ -> of h_+
            V0, V1 = self.pd[0][1], self.pd[1][1]
            for q in range(4):
                t = max(Fr(0), (V1 - V0) * (out[q + 4] - out[q])) / (4 * min(V0, V1))
                out[q] += t
                out[q + 4] += t
        return [h + x * self.safe for h in out]

    def costs(self):
        tot = []
        for i, j, l in product(range(2), repeat=3):
            b, z, k = self.B[i], self.Z[j], self.Kk[l]
            H = self.pd[i][0]
            clo, chi = sq(1 - z)
            r = b + BETA * z
            Aa = k * H / clo
            d = r / (clo if r >= 0 else chi)
            need(1 - EPS * d > 0 and k * H > b + BETA * self.Z[1], 'tail')
            tot.append(EPS ** 3 * Aa ** 4 / (1 - EPS * d))      # (a:tail), x < 0
        for mode, x0, x1, (l0, v0), (l1, v1) in self.segs:
            h0 = self.heights(mode, x0, l0, v0)
            h1 = self.heights(mode, x1, l1, v1)
            for c in range(8):
                tot[c] += cube_int(x0, x1, h0[c], h1[c])
        return tot


def check_a41(rec, stats, neg=None):
    key, M, spans = rec
    a, b, z0, z1 = key
    need(-140 <= a < b <= 800 and (z0, z1) in ((0, 40), (40, 80)), 'key')
    need(len(M) == 4 and all(len(r) == 17 and all(type(x) is int and 0 < x < 10 ** 9 for x in r) for r in M), 'M')
    need(len(spans) == 16, 'spans')
    Z = (Fr(z0, 1000), Fr(z1, 1000))
    least = None
    for j, ((ka, kb), item) in enumerate(zip(pairwise(K), spans, strict=True)):
        nb, nk, logs = item
        need(type(nb) is int and type(nk) is int and nb > 0 and nk > 0 and len(logs) == nb * nk, 'span')
        bs = [Fr(a * (nb - i) + b * i, 1000 * nb) for i in range(nb + 1)]
        ks = [Fr(ka * (nk - i) + kb * i, 1000 * nk) for i in range(nk + 1)]
        for u in range(nb):
            for w in range(nk):
                bx = BoxQ(bs[u], bs[u + 1], Z[0], Z[1], ks[w], ks[w + 1], logs[u * nk + w], stats)
                stats['boxes'] += 1
                for c, cost in enumerate(bx.costs()):
                    i, zz, l = c // 4, (c // 2) % 2, c % 2
                    x, t = u + i, w + l
                    # bilinear interpolation in (b, k) of M at this z-end (exact)
                    up = sum(wb * wk * M[2 * ib + zz][j + ik]
                             for ib, wb in enumerate((nb - x, x)) for ik, wk in enumerate((nk - t, t)))
                    gap = Fr(up, nb * nk * 10 ** 7) - cost
                    if neg is not None:
                        gap -= neg * Fr(up, nb * nk * 10 ** 7)
                    need(gap >= 0, ('budget below the bound', key, j, u, w, c, float(gap)))
                    least = gap if least is None else min(least, gap)
    return least


def check_high(t, stats, neg=None):
    l, r, z0, z1, lng = t['id']
    need(lng == 1 and 800 <= l < r <= 1700, 'id')
    bud = t['bud']
    need(len(bud) == 4 and all(len(x) == 17 for x in bud), 'bud')
    zs = (Fr(z0, 1000), Fr(z1, 1000))
    cmin = sq(1 - zs[1])[0]
    least = None
    for (b, z), row in zip(product((Fr(l, 1000), Fr(r, 1000)), zs), bud, strict=True):
        u = A.u3_iv(b)
        g = sq(1 + b * b)
        Hlo, Hup = g[0] / u.hi ** 3, g[1] / u.lo ** 3
        clo, chi = sq(1 - z)
        rr = b + BETA * z
        for m, kk in zip(row, K, strict=True):
            need(type(m) is int and m > 0, 'budget int')
            k = Fr(kk, 1000)
            Aa = k * Hup / clo                                   # A = kH/c (upper)
            # z-curvature allowance at x = 1 of H_p (a:curv), linear in x on [0, 1]
            E = max(Fr(0), BETA * (4 - zs[0]) - 3 * (k * Hlo - b)) * (zs[1] - zs[0]) ** 2 / (32 * cmin ** 5)
            dlo, dup = rr / chi, rr / clo
            Ux = EPS * Aa                                        # x + eps h at x = 0
            Vx = 1 + EPS * (Aa - dlo + E)                        # x + eps h at x = 1
            need(Vx > Ux > 0 and 1 - EPS * dup > 0, 'shape')
            mom = ((Ux + Vx) * (Ux ** 2 + Vx ** 2) - 1) / EPS + Ux ** 3 * Aa / (1 - EPS * dup)
            gap = Fr(m, 10 ** 7) - mom
            if neg is not None:
                gap -= neg * Fr(m, 10 ** 7)
            need(gap >= 0, ('high budget below the bound', t['id'], float(b), float(z), kk, float(gap)))
            least = gap if least is None else min(least, gap)
            stats['entries'] += 1
    return least


def main():
    ar = A.Arch(sys.argv[1])
    fam = sys.argv[2]
    negs = [None] if '--neg' not in sys.argv else [Fr(1, 1000)]
    check_tangent()
    t0 = time.time()
    for neg in negs:
        if fam == 'a41':
            for pre in ('q', 'r'):
                stats = {'boxes': 0, 'modes': [0] * 5}
                least = None
                n = 0
                for z in (0, 40):
                    for a, b in pairwise(A3):
                        if pre == 'r' and not 40 <= a <= 440:
                            continue
                        name = f'a41{pre}_{a}_{b}_{z}.json'
                        rec = ar.json(name)
                        need(rec[0] == [a, b, z, z + 40], 'key')
                        try:
                            g = check_a41(rec, stats, neg)
                        except Fail as e:
                            if neg is not None:
                                print('NEG-CONTROL rejected', name, str(e.args[0])[:160], flush=True)
                                n += 1
                                continue
                            raise
                        if neg is not None:
                            print('NEG-CONTROL NOT REJECTED', name)
                            raise SystemExit(3)
                        n += 1
                        least = g if least is None else min(least, g)
                        print(name, ar.sha(name)[:16], 'boxes so far', stats['boxes'], 'min gap e15', int(g * 10 ** 15), f'{time.time() - t0:.0f}s', flush=True)
                if neg is None:
                    print('TOTAL', 'a41' + pre, 'tables', n, 'boxes', stats['boxes'], 'segments by mode 1-4', stats['modes'][:4],
                          'mode-4 with delta>0', stats['modes'][4], 'min gap e15', int(least * 10 ** 15))
                else:
                    print('NEG-CONTROL', 'a41' + pre, 'rejected', n)
        else:
            stats = {'entries': 0}
            least = None
            n = 0
            for z in (0, 40):
                for a, b in pairwise(T3):
                    name = f'h40high_{a}_{z}.json'
                    t = ar.json(name)
                    try:
                        g = check_high(t, stats, neg)
                    except Fail as e:
                        if neg is not None:
                            print('NEG-CONTROL rejected', name, str(e.args[0])[:160], flush=True)
                            n += 1
                            continue
                        raise
                    if neg is not None:
                        print('NEG-CONTROL NOT REJECTED', name)
                        raise SystemExit(3)
                    n += 1
                    least = g if least is None else min(least, g)
                    print(name, ar.sha(name)[:16], 'min gap e10', int(g * 10 ** 10), flush=True)
            if neg is None:
                print('TOTAL high tables', n, 'entries', stats['entries'], 'min gap e10', int(least * 10 ** 10))
            else:
                print('NEG-CONTROL high rejected', n)
    print('PASS', fam, '(negative control)' if negs[0] is not None else '', f'{time.time() - t0:.0f}s')


if __name__ == '__main__':
    main()
