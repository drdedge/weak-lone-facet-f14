"""sem48s: exact checks for claim 1 of S48l (cell -> meridian box semantics).  Our code only,
standard library, exact integers / Fractions.

S1  azimuth identity: for unit transverse v_L, v_S (exact rational points of the unit circle),
    D = (v_L - v_S)/|v_L - v_S|, Y = (v_L + v_S)/2, z = |Y|^2, c = sqrt(1 - z):
    v_L = cD + Y, v_S = -cD + Y, D.Y = 0 and v_L.v_S = 2z - 1  (arms.tex:155-160, principles.tex:143-146)
S2  the cell boxes (PROOF.md 1.3): every hole cell maps into them, by monotonicity of
    b -> b/sqrt(1+b^2) and k -> 1/k; endpoint inequalities exact
S3  the archive boxes (z43radius.bound, a51radius) versus the cell boxes: which coordinates
    the archive narrows with S48k bounds
S4  predecessor ball factors: (1+u)/(2u) <= 9/8 for u >= .8  (z41meridian.md:33)
S5  C_m(x) = cos^m(arccos(x)/m) is nondecreasing in m (float sanity on a grid; the proof is in
    PROOF.md 2.2)
Negative controls (must FAIL): N1 v_L.v_S = 1 - 2z; N2 a cell with b_L up to .31 in the
z43 cell box; N3 ball factor 9/8 at u = .79.
"""
import sys
from fractions import Fraction as F
from math import isqrt, cos, acos

U = 10 ** 6
K = [1000, 1001, 1002, 1004, 1006, 1009, 1013, 1018, 1025, 1035, 1050, 1070, 1095, 1125, 1165, 1215, 1285]


def circ(m):
    m = F(m)
    return ((1 - m * m) / (1 + m * m), 2 * m / (1 + m * m))


def dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def cos_le(b, num):
    """b/sqrt(1+b^2) <= num/U, exact (b Fraction)"""
    if b <= 0:
        return num >= 0 or b * b * U * U >= num * num * (1 + b * b)
    return num > 0 and b * b * U * U <= num * num * (1 + b * b)


def cos_ge(b, num):
    """b/sqrt(1+b^2) >= num/U, exact"""
    if b >= 0:
        return num <= 0 or b * b * U * U >= num * num * (1 + b * b)
    return num < 0 and b * b * U * U <= num * num * (1 + b * b)


def main():
    tally = [0, 0, 0, 0]

    def rep(name, passed, info='', control=False):
        if control:
            tally[2 if not passed else 3] += 1
            w = 'FAIL (as required)' if not passed else 'PASS (CONTROL DID NOT FAIL!)'
        else:
            tally[0 if passed else 1] += 1
            w = 'PASS' if passed else 'FAIL'
        print(f'{name}: {w} {info}', flush=True)

    # S1
    ok = bad = True
    n = 0
    for p in range(-12, 13):
        for q in range(-12, 13):
            vL, vS = circ(F(p, 5)), circ(F(q, 7))
            if vL == vS:
                continue
            n += 1
            Y = tuple((a + b) / 2 for a, b in zip(vL, vS))
            H = tuple((a - b) / 2 for a, b in zip(vL, vS))     # = c D
            z = dot(Y, Y)
            ok &= dot(H, H) == 1 - z and dot(H, Y) == 0 and dot(vL, vS) == 2 * z - 1
            ok &= all(a == h + y for a, h, y in zip(vL, H, Y)) and all(b == -h + y for b, h, y in zip(vS, H, Y))
            bad &= dot(vL, vS) == 1 - 2 * z
    rep('S1 v_L.v_S = 2z - 1, v_L = cD + Y, v_S = -cD + Y, D.Y = 0', ok, f'{n} exact pairs')
    rep('N1 v_L.v_S = 1 - 2z', bad, control=True)

    # S2 cell boxes
    uL_lo = isqrt((100 * U) ** 2 // (10 ** 6 + 100 ** 2))
    a_lo = (1000 * U) // 1285
    uS_hi = isqrt((1334 * U) ** 2 // (10 ** 6 + 1334 ** 2)) + 1
    boxes = {}
    for name, h, uS_lo in (('z43cell', 300, 0), ('a51cell', 200, -76000)):
        c = isqrt((h * U) ** 2 // (10 ** 6 + h * h)) + 1
        a_hi = (U * 1000 + 1165 - 1) // 1165
        boxes[name] = [uL_lo, c, a_lo, a_hi, uS_lo, uS_hi, a_lo, U, -U, -800000]
    print('   z43cell', boxes['z43cell'])
    print('   a51cell', boxes['a51cell'])
    assert K[14] == 1165 and K[16] == 1285

    def contains(box, bL, kL, bS, z):
        uL0, uL1, aL0, aL1, uS0, uS1, aS0, aS1, g0, g1 = box
        good = cos_ge(bL[0], uL0) and cos_le(bL[1], uL1)
        good &= F(aL0, U) <= 1 / F(kL[1], 1000) and 1 / F(kL[0], 1000) <= F(aL1, U)
        good &= cos_ge(bS[0], uS0) and cos_le(bS[1], uS1)
        good &= F(aS0, U) <= 1 / F(1285, 1000) and F(1) <= F(aS1, U)      # k_S in [1, 1.285]
        good &= F(g0, U) <= 2 * z[0] - 1 and 2 * z[1] - 1 <= F(g1, U)
        return good
    # the hole cells: L2S2 b_L in [.10,.20] u [.20,.30], k_L in K[14..16], b_S in [0,1.334],
    # z in [0,.04],[.04,.08],[.08,.10] (lf48d G8, lf48b assemble48); L2S3 b_L in [.10,.20],
    # k_L in K[14..16], b_S within [-.076,1.334]
    zs = [(F(0), F('.04')), (F('.04'), F('.08')), (F('.08'), F('.10'))]
    ks = [(K[14], K[15]), (K[15], K[16])]
    ok = all(contains(boxes['z43cell'], bl, k, (F(0), F('1.334')), z)
             for bl in [(F('.10'), F('.20')), (F('.20'), F('.30'))] for k in ks for z in zs)
    rep('S2a L2S2 hole cells (b_L <= .30, k_L >= 1.165) inside z43cell', ok, f'{2 * 2 * 3} cell classes')
    ok = all(contains(boxes['a51cell'], (F('.10'), F('.20')), k, (F('-.076'), F('1.334')), z) for k in ks for z in zs)
    rep('S2b L2S3 hole cells (b_L in [.10,.20], k_L >= 1.165) inside a51cell', ok)
    rep('N2 cell b_L in [.20,.31] inside z43cell', contains(boxes['z43cell'], (F('.20'), F('.31')), ks[0], (F(0), F('1.334')), zs[0]),
        control=True)

    # S3 archive boxes vs cell boxes
    arch = {'z43': [100000, 287348, 780000, 858370, 0, 800000, 780000, U, -U, -800000],
            'a51': [100000, 196117, 780000, 858370, -76000, 800000, 780000, U, -U, -800000]}
    names = ['u_L lo', 'u_L hi', 'a_L lo', 'a_L hi', 'u_S lo', 'u_S hi', 'a_S lo', 'a_S hi', 'gamma lo', 'gamma hi']
    for (an, A), cn in ((('z43', arch['z43'])), 'z43cell'), ((('a51', arch['a51'])), 'a51cell'):
        C = boxes[cn]
        narrower = [names[i] for i in range(10) if (A[i] > C[i] if i % 2 == 0 else A[i] < C[i])]
        wider = [names[i] for i in range(10) if (A[i] < C[i] if i % 2 == 0 else A[i] > C[i])]
        rep(f'S3 archive box {an} is inside {cn}', not wider, f'narrower in: {narrower}')

    # S4 ball factor
    ok = all((1 + F(u, 1000)) / (2 * F(u, 1000)) <= F(9, 8) for u in range(800, 1001))
    rep('S4 (1+u)/(2u) <= 9/8 on u in [.8, 1] (decreasing; grid of 201 exact values)', ok)
    rep('N3 (1+u)/(2u) <= 9/8 at u = .79', (1 + F('.79')) / (2 * F('.79')) <= F(9, 8), control=True)

    # S5 C_m nondecreasing in m (float sanity)
    worst = min(cos(acos(x / 500) / (m + 1)) ** (m + 1) - cos(acos(x / 500) / m) ** m
                for x in range(-500, 501) for m in range(1, 8))
    rep('S5 C_(m+1)(x) >= C_m(x), m = 1..7, x grid (float sanity)', worst >= -1e-15, f'min difference {worst:.3e}')

    good = tally[1] == 0 and tally[3] == 0
    print(f'SUMMARY: checks {tally[0]} pass / {tally[1]} fail; controls {tally[2]} fail as required / {tally[3]} did not fail')
    print('ALL OK' if good else 'NOT OK')
    sys.exit(0 if good else 1)


if __name__ == '__main__':
    main()
