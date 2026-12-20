"""Self-test of t61lib on exactly centred bodies: identities that must hold to working
precision (conemoment / centroid equations, (6.8), B^3(C1+C2) = M Z^3, the shear support,
(6.10) = (6.11) for y-independent rows, R = mass identities).  mp precision 50 digits."""
import os
import random
import sys
from fractions import Fraction as Fr

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import t61lib as T  # noqa: E402


def body_random(rng, n):
    while True:
        Q = []
        for _ in range(n):
            v = [Fr(rng.randint(-60, 60), 40) for _ in range(3)]
            if all(x == 0 for x in v):
                continue
            Q.append(tuple(v))
        if T.bounded(Q):
            return Q


def main():
    rng = random.Random(int(sys.argv[1]) if len(sys.argv) > 1 else 1)
    ctx = T.Ctx('mp', 40)
    m = ctx.mpmath
    worst = {}
    def rec(k, v):
        v = abs(v)
        worst[k] = max(worst.get(k, 0), v)
    bodies = [('simplex', [(Fr(1), Fr(1), Fr(1)), (Fr(-1), Fr(-1), Fr(1)), (Fr(-1), Fr(1), Fr(-1)), (Fr(1), Fr(-1), Fr(-1))]),
              ('cube', [(Fr(1), 0, 0), (Fr(-1), 0, 0), (0, Fr(1), 0), (0, Fr(-1), 0), (0, 0, Fr(1)), (0, 0, Fr(-1))])]
    for k in range(6):
        bodies.append(('rand%d' % k, body_random(rng, rng.randint(6, 12))))
    for name, Q0 in bodies:
        Q, keep = T.centre_exact([tuple(Fr(x) for x in q) for q in Q0])
        for f in range(3):
            fr = [tuple(Fr(rng.randint(-9, 9), 7) for _ in range(3)) for _ in range(3)]
            if T.det3(*fr) == 0:
                continue
            J, K, E = fr
            rows = T.frame_rows(Q, J, K, E)
            if any(r[1] == 0 for r in rows):
                continue
            S = T.Section([tuple(ctx.cv(x) for x in r) for r in rows], ctx).basics()
            for lam in (S.lam_lo, S.lam_hi, (S.lam_lo + S.lam_hi) / 2):
                Qs = S.sheared(lam)
                zp, zm = Qs[1], Qs[-1]
                rec('centroid1 Z+S+ + Z-S-', zp['Z'] * zp['S'] + zm['Z'] * zm['S'])
                rec('centroid2 Z+^2V+ - Z-^2V-', zp['Z'] ** 2 * zp['V'] - zm['Z'] ** 2 * zm['V'])
                for sg in (1, -1):
                    D = Qs[sg]
                    rec('(6.8a) B^3(C1+C2) - M Z^3', (D['B'] ** 3 * (D['C'][0] + D['C'][1]) - S.M * D['Z'] ** 3) / S.M)
                    rec('(6.8b) I - M Z q', (D['I'] - S.M * D['Z'] * D['q']) / S.M)
                # support: rho(th)(cos th + lam sin th) <= 1, equality at 0
                mx = -m.inf
                for k in range(-24, 25):
                    th = m.mpf(k) / 24 * m.pi
                    v = S.rho(th) * (m.cos(th) + lam * m.sin(th))
                    mx = max(mx, v)
                
                worst.setdefault('max over samples of x\' on L minus 1', -m.inf)
                worst['max over samples of x\' on L minus 1'] = max(worst['max over samples of x\' on L minus 1'], mx - 1)
                # A <= 2 (lem:eight; not needed by Thm 6.1, recorded)
                worst.setdefault('max A', 0)
                worst['max A'] = max(worst['max A'], S.A)
                # (6.10) = (6.11) on band cells, y-independent rows
                for A in S.assignments(Qs)[:1]:
                    for sg in (1, -1):
                        rows2 = S.trial_rows(Qs, A, sg)
                        Tt = m.mpf(rng.randint(5, 30)) / 10
                        tr = T.Trial(ctx, [(m.mpf(0), m.mpf(rng.randint(5, 10)) / 10), (Tt * m.mpf(0.4), m.mpf(0.5)), (Tt * m.mpf(0.9), m.mpf(0.08))])
                        c = m.mpf(rng.randint(0, 20)) / 10
                        gmax = max(l + c * t for t, l in tr.knots) * m.mpf('1.01')
                        gs = [gmax * k / 7 for k in range(8)]
                        for i in (0, 1):
                            a = tr.L_bands(rows2[i], c, gs)
                            b = T.L_direct(tr, rows2[i], c, gs, nsub=60, order=6)
                            rec('(6.10)-(6.11) relative', (a - b) / (abs(a) + 1))
            print(name, f, 'M=%s N=%s A=%s lam=[%s,%s]' % (m.nstr(S.M, 8), m.nstr(S.N, 8), m.nstr(S.A, 8),
                                                         m.nstr(S.lam_lo, 8), m.nstr(S.lam_hi, 8)), flush=True)
    print('--- worst absolute residuals (should be ~1e-30 or below; support line: <= 0) ---')
    for k, v in worst.items():
        print('%-50s %s' % (k, m.nstr(v, 5)))


if __name__ == '__main__':
    main()
