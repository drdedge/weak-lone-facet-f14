"""clamp: our own exact check of the fourth-cotangent exterior reduction (item R8) for the a24 range
(b in [.1,1], clamp x in [-.45, 1.55], P >= 1.535) and the a26 range (b in [1,1.4], clamp [-.55, .80],
P >= 1.654).  Derivation re-typed from the TEXT of tmp/c23clamp.md (see README, R8):
with w = g - b, z = sqrt(1+x^2) - |x|, U = 1 + z^2, L = w + z (x > 0) or 1 + wz (x < 0),
  A = L^2/(2wz),  H4 = P w U^2/(z L^2),  R4 = H4 (1 + delta/A),  R5 = H4 (1+y^2)/u (1 + delta/(A+u)),
and R4 - T x (x > 0), R4 (x < 0), R5 (x > 0, y in [0, 1.2]) decrease in z on the tail boxes, i.e.
N D' - N' D > 0 for the displayed N/D; delta in {0, 2} suffices (affine in delta).
Test: all tensor Bernstein coefficients > 0 on the (w, z, y) box, bisecting (w, z) up to 9 times.
usage: python3 -IB clamp.py [--perturb]   (--perturb: P lowered to 0.5, so the x > 0 level-4 test must fail)
"""
import sys
from fractions import Fraction as F
from math import comb
from collections import defaultdict


def padd(p, q, c=1):
    r = defaultdict(F, p)
    for k, v in q.items():
        r[k] += c * v
    return {k: v for k, v in r.items() if v}


def pmul(p, q):
    r = defaultdict(F)
    for a, u in p.items():
        for b, v in q.items():
            r[a[0] + b[0], a[1] + b[1], a[2] + b[2]] += u * v
    return {k: v for k, v in r.items() if v}


def ppow(p, n):
    r = {(0, 0, 0): F(1)}
    for _ in range(n):
        r = pmul(r, p)
    return r


def dz(p):
    return {(i, j - 1, k): j * v for (i, j, k), v in p.items() if j}


def const(c):
    return {(0, 0, 0): F(c)}


W = {(1, 0, 0): F(1)}; Z = {(0, 1, 0): F(1)}; Y = {(0, 0, 1): F(1)}


def target(sign, delta, step, P, T):
    L = padd(W, Z) if sign > 0 else padd(const(1), pmul(W, Z))
    U2 = ppow(padd(const(1), pmul(Z, Z)), 2)
    if step == 4:
        D = pmul(const(2), pmul(Z, ppow(L, 4)))
        N = pmul(const(2 * P), pmul(W, pmul(U2, padd(pmul(L, L), pmul(const(2 * delta), pmul(W, Z))))))
        if sign > 0:
            N = padd(N, pmul(const(T), pmul(padd(const(1), pmul(Z, Z), -1), ppow(L, 4))), -1)
    else:
        J = padd(pmul(const(2), Z), pmul(Y, padd(const(1), pmul(Z, Z), -1)))
        C = padd(pmul(L, L), pmul(W, J))
        N = pmul(U2, padd(C, pmul(const(2 * delta), pmul(W, Z))))
        D = pmul(pmul(L, L), pmul(J, C))
    return padd(pmul(N, dz(D)), pmul(dz(N), D), -1)


def bernstein(p, box):
    """tensor Bernstein coefficients of p on the box (exact)."""
    deg = [max((k[i] for k in p), default=0) for i in range(3)]
    q = dict(p)
    for j in range(3):
        a, b = box[j]; n = deg[j]
        r = defaultdict(F)
        for k, v in q.items():
            e = k[j]
            # x = a + (b-a) t : expand, then power->Bernstein in t
            for i in range(e + 1):
                c = v * comb(e, i) * a ** (e - i) * (b - a) ** i       # coefficient of t^i
                for h in range(i, n + 1):
                    r[k[:j] + (h,) + k[j + 1:]] += c * F(comb(h, i), comb(n, i))
        q = r
    return q, deg


def check(p, box, depth=0, stats=None):
    c, deg = bernstein(p, box)
    n = 1
    for d in deg:
        n *= d + 1
    vals = list(c.values()) + [F(0)] * (n - len(c))
    if min(vals) > 0:
        stats['leaves'] += 1
        return True
    if depth >= 9:
        return False
    j = depth % 2; a, b = box[j]; m = (a + b) / 2
    return all(check(p, box[:j] + (half,) + box[j + 1:], depth + 1, stats) for half in ((a, m), (m, b)))


def main():
    perturb = '--perturb' in sys.argv
    T = F(232, 100)
    ok_all = True
    for name, P, wbox, cases in [
            ('a24', F('1.535'), (F('.414'), F('.905')), [(1, F('.295'), F('1.55')), (-1, F('.647'), F('.45'))]),
            ('a26', F('1.654'), (F('.320'), F('.415')), [(1, F('.481'), F('.80')), (-1, F('.592'), F('.55'))])]:
        if perturb:
            P = F(1, 2)
        bl, bh = (F('.1'), F(1)) if name == 'a24' else (F(1), F('1.4'))
        # w = g - b solves w^2 + 2 w b = 1, decreasing in b: w(bh) >= wbox lo, w(bl) <= wbox hi
        assert wbox[0] ** 2 + 2 * wbox[0] * bh <= 1 <= wbox[1] ** 2 + 2 * wbox[1] * bl
        for sign, zmax, absx in cases:
            assert zmax ** 2 + 2 * zmax * absx > 1          # z(|x|) < zmax at the clamp, z decreasing in |x|
            box = (wbox, (F(0), zmax), (F(0), F('1.2')))
            for step in ([4, 5] if sign > 0 else [4]):
                for delta in (0, 2):
                    st = dict(leaves=0)
                    ok = check(target(sign, delta, step, P, T), box, 0, st)
                    ok_all &= ok
                    print(name, 'sign', sign, 'level', step, 'delta', delta, 'leaves', st['leaves'], 'PASS' if ok else 'FAIL', flush=True)
    print('PASS' if ok_all else 'FAIL')
    sys.exit(0 if ok_all else 1)


if __name__ == '__main__':
    main()
