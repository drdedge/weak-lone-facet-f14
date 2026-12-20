"""ablate48s: which parts of the two meridian kernels (lf48b/m41.py) are actually needed to close
the z43radius box (300,1165,0) and the a51radius box.

Our code only.  It imports OUR port ../lf48b/m41.py (unchanged) and switches off optional
sub-bounds.  Switching off a correction can only weaken a kernel: every switched-off term is a
nonnegative deduction from an upper bound (savings, cut-off pieces) or an extra way to accept a
leaf (cube / solid tests, early exits).  So if the ablated kernel still closes a box, the soundness
of the box exclusion needs only the parts that remain switched on (PROOF.md section 2).

usage: ablate48s.py OUT.jsonl CONFIG [CONFIG ...]
  CONFIG = kernel:box:flags   kernel in {M,N}; box in {z43,a51}; flags comma list from
    M: nosave (saving = second_gain = 0), nogamma (no gamma<0 deduction in plane), nocube,
       noexit (only the axial-support exit 3 r G(-u) < 1 is kept as a non-integral leaf),
       noexitall (with noexit: no non-integral leaf at all)
    N: nosave (gain = predecessor = 0), nogamma (no gam<0 deduction in positive), nosolid,
       noexit (as above)
  negative-control configs: 'neg8' multiplies the comparison factor 8 by 9/8 (=9) in compare/check;
  box 'negbox' is the z43 box with b_L <= .40, k_L >= 1.000 (open in the full kernels);
  boxes 'z43a70', 'a51a70' lower the a_L bound from .78 to .70 (dependency controls);
  boxes 'z43cell', 'a51cell' are the boxes implied by the cell semantics alone (no S48k bound).
"""
import sys, os, json, time
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..', 'lf48b'))
import m41  # our own port (lf48b), unchanged
from m41 import M41, N41, U, LN, I64, i64, cdiv, up, down, divup, lowerN, zbound
from math import isqrt
sys.setrecursionlimit(100000)


class M41a(M41):
    flags = set()
    eight = 8

    def saving(self, a, t, projection):
        return 0 if 'nosave' in self.flags else M41.saving(self, a, t, projection)

    def second_gain(self, a, t, projection):
        return 0 if 'nosave' in self.flags else M41.second_gain(self, a, t, projection)

    def cube(self, a, b, g):
        return 0 if 'nocube' in self.flags else M41.cube(self, a, b, g)

    def plane(self, a, b, ga, t):
        if 'nogamma' not in self.flags:
            return M41.plane(self, a, b, ga, t)
        # M41.plane without the gamma<0 deduction (re-stated, otherwise identical)
        Xr, Ys = a['r'][0], a['s'][0]
        if not Xr or not Ys or Ys * 100 <= t * a['c'][1]:
            return I64
        H = up(up(U * U, Xr) * U - a['c'][0] * U, Ys)
        if H > 100 * U:
            return I64
        T = 1 + i64(cdiv(t * U * U * U, Xr * (100 * Ys - t * a['c'][1])))
        if T > 100 * U:
            return I64
        f = U + up(t * H, 100)
        cost = i64(cdiv((U + T) * (H + up(100 * U, t)) * f * f, U * U * U)) + 1
        cost -= (self.second_gain(a, t, (U, U)) + self.second_gain(b, -t, (-ga[1], -ga[0]))
                 + self.saving(a, t, (U, U)) + self.saving(b, -t, (-ga[1], -ga[0])))
        assert cost >= 0
        return i64(cost)

    def compare(self, a, b, g):
        if self.eight == 8:
            return M41.compare(self, a, b, g)
        # negative control: the same test with factor self.eight instead of 8
        QM = m41.QM
        radii = [0] * QM
        p = up(g[1] * (b['s'][0] if g[1] < 0 else b['s'][1]), U)
        q = down(g[0] * (b['s'][0] if g[0] > 0 else b['s'][1]), U)
        for j in range(QM):
            X, Y, E, det, ball = self.fan[j]
            ua = -X * (a['c'][1] if X < 0 else a['c'][0]) + Y * (a['s'][0] if Y < 0 else a['s'][1])
            ub = -X * (b['c'][1] if X < 0 else b['c'][0]) + Y * (q if Y < 0 else p)
            support = max(ball, max(up(a['r'][1] * self.value(ua, E, a['j']), U), up(b['r'][1] * self.value(ub, E, b['j']), U)))
            radii[j] = cdiv(U * U, max(U // 8, support))
        for m, t in enumerate((25, 19, 31, 12, 37, 6, 44, 53, 65, 3)):
            M = self.plane(a, b, g, t)
            if M > 50000 * U:
                continue
            s = 0
            last = -1
            for j in range(QM):
                X, Y, E, det, ball = self.fan[j]
                d = 100 * X - t * Y
                y = -1 if d < 0 else cdiv(radii[j] * d, 100 * E)
                if y >= 0 and last >= 0:
                    s += det * radii[j - 1] * radii[j] * (last * last + last * y + y * y)
                last = y
            negative = i64(cdiv(s, U ** 4))
            if negative > self.eight * M:
                self.report[3] = min(self.report[3], negative - self.eight * M)
                self.report[4 + m] += 1
                return 1
        return 0

    def recurse(self, d):
        if 'noexit' not in self.flags:
            return M41.recurse(self, d)
        rep = self.report
        rep[0] += 1
        v = d
        a = self.define(v[0], v[1], self.da)
        b = self.define(v[2], v[3], self.db)
        if 'noexitall' not in self.flags and 3 * a['r'][1] * self.value(-a['c'][0], 1, self.da) < U * U:
            rep[1] += 1
            return 1
        if self.compare(a, b, v[4]) or self.compare(b, a, v[4]) or self.cube(a, b, v[4]):
            rep[2] += 1
            return 1
        best = k = 0
        for j, cst in enumerate((4, 5, 4, 5, 2)):
            w = (v[j][1] - v[j][0]) * cst
            if w > best and v[j][1] - v[j][0] > self.step:
                best, k = w, j
        if not best or rep[0] > self.limit:
            for j in range(5):
                rep[14 + 2 * j] = v[j][0]
                rep[15 + 2 * j] = v[j][1]
            return 0
        mid = v[k][0] + (v[k][1] - v[k][0]) // 2
        left = list(d); left[k] = (v[k][0], mid)
        dd = list(d); dd[k] = (mid, v[k][1])
        return self.recurse(dd) and self.recurse(left)


class N41a(N41):
    flags = set()
    eight = 8

    def gain(self, p, g, gg, t, opposite):
        return 0 if 'nosave' in self.flags else N41.gain(self, p, g, gg, t, opposite)

    def predecessor(self, p, g, gh, t, opposite):
        return 0 if 'nosave' in self.flags else N41.predecessor(self, p, g, gh, t, opposite)

    def solid(self, p, q, g, h):
        return 0 if 'nosolid' in self.flags else N41.solid(self, p, q, g, h)

    def check(self, p, q, g, h):
        if self.eight == 8 and 'nogamma' not in self.flags:
            return N41.check(self, p, q, g, h)
        L = LN
        m = [0] * self.n
        qp = m41.upperN(h, q['u'], q['v'])
        qn = m41.upperN(-g, q['u'], q['v'])
        for j in range(self.n):
            x, y, e, _ = self.rays[j]
            z1 = -x * (p['b'] if x < 0 else p['a']) + y * (p['u'] if y < 0 else p['v'])
            z2 = -x * (q['b'] if x < 0 else q['a']) + (-y * qn if y < 0 else y * qp)
            H1 = cdiv(self.G(e, z1, p['off']) * p['R'], L) + 1
            H2 = cdiv(self.G(e, z2, q['off']) * q['R'], L) + 1
            val = max(max(H1, H2), max(cdiv((e - x * L) * self.factor, 2000) + 1, cdiv(m41.DN * L, 8)))
            m[j] = cdiv(L * L, val)
        best = None
        for k, t in enumerate(self.TILTS):
            cost = self.positive_ng(p, q, h, g, t) if 'nogamma' in self.flags else N41.positive(self, p, q, h, g, t)
            if cost >= 100000 * L:
                continue
            total = 0
            a, b = 0, -1
            for j in range(self.n):
                c = m[j]
                d = i64((100 * self.rays[j][0] - t * self.rays[j][1]) * c)
                if d >= 0 and b >= 0:
                    total += self.rays[j][3] * a * c * (d * d + d * b + b * b)
                a, b = c, d
            gn = i64(cdiv(total, 10000 * L * L * L))
            score = gn - self.eight * cost
            if score > 0:
                self.OUT[20 + k] += 1
                self.OUT[3] = min(self.OUT[3], score)
                return 1
            best = score if best is None else max(best, score)
        return -I64 - 1 if best is None else best

    def positive_ng(self, p, q, gam, glo, t):
        # N41.positive without the gam<0 cut-off deduction (re-stated, otherwise identical)
        L = LN
        if p['u'] == 0 or p['r'] <= 0:
            return I64
        Hmax = cdiv(L * L, p['r']) + 1 - p['a']
        w = p['u'] if p['b'] >= 0 else p['v']
        z = 100 * L - t * (cdiv(p['b'] * L, w) + 1)
        if z <= 0:
            return I64
        v = i64(L + cdiv(Hmax * t * L, 100 * p['u']) + 1)
        if v > 10 * L:
            return I64
        cost = cdiv(10000 * v * v * v * v, t * z * L * L) + 1
        if cost > 100000 * L:
            return I64
        cost -= (self.predecessor(p, L, L, t, 0) + self.predecessor(q, -gam, -glo, t, 1)
                 + self.gain(p, L, L, t, 0) + self.gain(q, -gam, -glo, t, 1))
        assert cost > 0
        return i64(cost)

    def visit(self, b):
        if 'noexit' not in self.flags:
            return N41.visit(self, b)
        # N41.visit with only the axial-support exit (3 G(-u) R < 1) kept as non-integral leaf;
        # the L3/L4/S3 predecessor-ratio exits are dropped (re-stated, otherwise identical)
        L = LN
        OUT = self.OUT
        OUT[0] += 1
        A, Bb = b
        p = self.pivot(A[0], Bb[0], A[2], Bb[2])
        q = self.pivot(A[1], Bb[1], A[3], Bb[3])
        da, db = self.da, self.db
        assert da == 2
        p['off'] = 4002
        q['off'] = 12006 if db == 2 else 8004
        if db == 3:
            q['r'] = cdiv(self.G3(q['a']) * A[3], L)
            q['R'] = cdiv((self.G3(q['b']) + 4) * Bb[3], L) + 1
        g, h = A[4], Bb[4]
        if 3 * self.G(L, -p['a'], p['off']) * p['R'] < L * L:
            OUT[1] += 1
            return 1
        if self.solid(p, q, g, h):
            OUT[2] += 1
            return 1
        score = self.check(p, q, g, h)
        if score <= 0:
            score = max(score, self.check(q, p, g, h))
        if score > 0:
            OUT[2] += 1
            return 1
        best = k = 0
        for i in range(5):
            w = Bb[i] - A[i]
            weight = (4 if i < 2 else (2 if i == 4 else 5)) * w
            if w > self.step and weight > best:
                best, k = weight, i
        if not best or OUT[0] > self.limit:
            OUT[4] = score
            for i in range(5):
                OUT[5 + 2 * i] = A[i]
                OUT[6 + 2 * i] = Bb[i]
            return 0
        z = cdiv(A[k] + Bb[k], 2)
        cA = list(A); cA[k] = z
        nB = list(Bb); nB[k] = z
        return self.visit((cA, list(Bb))) and self.visit((list(A), nB))


def box(name):
    if name == 'z43':
        return zbound(300, 1165, 0), 4
    if name == 'a51':
        x = zbound(200, 1165, 0)
        x[4] = -76000
        return x, 3
    if name == 'negbox':
        return zbound(400, 1000, 0), 4
    if name in ('z43cell', 'a51cell'):
        # boxes implied by the cell semantics alone (PROOF.md section 1): u_L >= cos(arccot .10),
        # a_L >= 1/1.285, u_S <= cos(arccot 1.334), a_S >= 1/1.285; no S48k bound is used
        h = 300 if name == 'z43cell' else 200
        x = zbound(h, 1165, 0)
        x[0] = isqrt((100 * U) ** 2 // (10 ** 6 + 100 ** 2))
        x[2] = (1000 * U) // 1285
        x[5] = isqrt((1334 * U) ** 2 // (10 ** 6 + 1334 ** 2)) + 1
        x[6] = (1000 * U) // 1285
        assert x[0] ** 2 * (10 ** 6 + 100 ** 2) <= (100 * U) ** 2 and x[2] * 1285 <= 1000 * U
        assert x[5] ** 2 * (10 ** 6 + 1334 ** 2) >= (1334 * U) ** 2
        if name == 'a51cell':
            x[4] = -76000
        return x, (4 if name == 'z43cell' else 3)
    if name == 'z43a70':      # dependency control: a_L >= .70 instead of the S48k bound .78
        x = zbound(300, 1165, 0)
        x[2] = 700000
        return x, 4
    if name == 'a51a70':
        x = zbound(200, 1165, 0)
        x[4] = -76000
        x[2] = 700000
        return x, 3
    raise SystemExit('box?')


def main():
    out = open(sys.argv[1], 'a')
    Mk = Nk = None
    for cfg in sys.argv[2:]:
        kern, bx, fl = (cfg.split(':') + [''])[:3]
        flags = set(f for f in fl.split(',') if f)
        b, dbM = box(bx)
        t = time.time()
        if kern == 'M':
            if Mk is None:
                Mk = M41a()
            Mk.flags = flags
            Mk.eight = 9 if 'neg8' in flags else 8
            ok, r = Mk.verify(b, 6, dbM, 666666, 100, 1000000 if bx.startswith('a51') else 400000)
            good = bool(ok) and r[0] + 1 == 2 * (r[1] + r[2]) and r[2] == sum(r[4:14]) + r[23]
            rec = dict(kernel='M', box=bx, flags=sorted(flags), closed=good, nodes=r[0], exits=r[1],
                       integral=r[2], min_margin=r[3], cube=r[23], sec=round(time.time() - t, 1))
        else:
            if Nk is None:
                Nk = N41a()
            Nk.flags = flags
            Nk.eight = 9 if 'neg8' in flags else 8
            dbN = 2 if dbM == 4 else 3
            ok, good, o = Nk.test(b + [2, dbN], 1000000 if bx.startswith('a51') else 400000)
            rec = dict(kernel='N', box=bx, flags=sorted(flags), closed=bool(good), nodes=o[0], exits=o[1],
                       integral=o[2], min_margin=o[3], solid=o[19], sec=round(time.time() - t, 1))
        out.write(json.dumps(rec) + '\n'); out.flush()
        print(json.dumps(rec), flush=True)


if __name__ == '__main__':
    main()
