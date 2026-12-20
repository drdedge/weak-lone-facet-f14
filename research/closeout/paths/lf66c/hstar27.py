"""Item 4: validity of the a27 scale minorant H* (pivot 3 after b2 >= 1.4).

Proof in README section 'H*'.  This script checks every computation the proof rests on.
  (a) high-precision (60 digit) finite-difference check of dH/db = cos(4phi)/cos^4(phi) and
      H'' = 4/(3 g^3 z^5) for H = g/z^3 (z = cos(theta/3), b = cot theta), in the z-parametrisation
      (no trigonometric library calls); also the cap form H'' = 2C(1+L^2)/(1+Lb)^3;
  (b) the junction b* = cot(3 alpha/2): both one-sided derivatives agree (C^1), 60 digits;
  (c) exact rational checks (Fractions, isqrt enclosures; our own code) at all 41 knots of
      P (P from ../lf66b/geo27.scale, which reproduces all 82 a27 records):
        P <= Htrue - .001  with Htrue = cap if b <= b* (cap valid there) else g/z^3,
        Htrue < P + .001001,  1.255 P > 1.25 (P + .001001),  b* in (.745, .746) and knot .74 < b*,
      and on each knot interval the chord error  Mmax h^2/8 < .001  with Mmax the larger of the
      two second-derivative bounds (cap at the left end; 4/(3 zmin^5), zmin > .85);
  (d) negative controls: P + .0005 at one knot fails (c); using the cap value at knot .78 (> b*,
      where the cap form is invalid) is rejected by the validity test.
usage: python3 -IB hstar27.py LF66B_DIR
"""
import sys
from fractions import Fraction as F
from math import isqrt
from decimal import Decimal as Dm, getcontext

sys.path.insert(0, sys.argv[1])
import geo27  # our own (lf66b) re-typed scale

getcontext().prec = 60
L = F(7, 5)
DD = 10 ** 18


def sq_enc(x):          # enclosure of sqrt(x) for Fraction x >= 0
    z = isqrt(x.numerator * DD * DD // x.denominator)
    lo = F(z, DD); hi = F(z + 1, DD)
    assert lo * lo <= x <= hi * hi
    return lo, hi


def T3(z):
    return 4 * z ** 3 - 3 * z


def zinv(q):            # enclosure of z in [1/2,1] with T3(z) = q, q in [-1,1]
    lo, hi = F(1, 2), F(1)
    for _ in range(70):
        m = (lo + hi) / 2
        if T3(m) <= q:
            lo = m
        else:
            hi = m
        lo = F(int(lo * 2 ** 80), 2 ** 80); hi = F(-((-hi.numerator * 2 ** 80) // hi.denominator), 2 ** 80)
    assert T3(lo) <= q <= T3(hi)
    return lo, hi


def gz_enc(b):          # enclosure of g/z^3
    glo, ghi = sq_enc(1 + b * b)
    qlo = min(b / glo, b / ghi); qhi = max(b / glo, b / ghi)
    zlo = zinv(qlo)[0]; zhi = zinv(qhi)[1]
    return glo / zhi ** 3, ghi / zlo ** 3, zlo


def cap_enc(b):
    a = 1 + L * L
    slo, shi = sq_enc(a)
    Clo, Chi = 2 * a / (shi + L), 2 * a / (slo + L)
    w = (1 + b * b) / (1 + L * b)
    return Clo * w, Chi * w, Chi


def bstar_ok():
    # b* = cot(3a/2), a = arccot L.  cot(3a/2) in (l,h) iff cos(3a) between ...; use
    # the archive's criterion re-derived: with v = cos a, cos(2 theta) for theta = 3a/2 is
    # cos 3a = 4v^3 - 3v; cot^2 theta = (1 + cos 2theta)/(1 - cos 2theta).  Test b^2 vs that.
    a = 1 + L * L
    slo, shi = sq_enc(a)
    vlo, vhi = L / shi, L / slo                      # cos(alpha)
    c3lo, c3hi = T3(vlo), T3(vhi)                    # cos(3 alpha), T3 increasing for v > 1/2
    assert vlo > F(1, 2)
    def cot2(c):
        return (1 + c) / (1 - c)
    lo_ok = F(745, 1000) ** 2 < cot2(c3lo)           # cot^2 increasing in c
    hi_ok = F(746, 1000) ** 2 > cot2(c3hi)
    # cot(3a/2) > 0 since 3a/2 < pi/2 (alpha < pi/3 as L > 1/sqrt3)
    return lo_ok and hi_ok


def check(perturb=None):
    B = geo27.B
    assert len(B) == 41 and B[0] == -20 and B[-1] == 1300
    BS = F(745, 1000)                                # lower bound of b*; knots <= .74 use cap
    ok = True; minslack = None; worst = None
    vals = {}
    for i in B:
        b = F(i, 1000)
        P = F(geo27.scale(i), 10 ** 6)
        if perturb == 'P' and i == 300:
            P += F(5, 10000)
        if i <= 740:
            assert b < BS
            lo, hi, _ = cap_enc(b)
        else:
            lo, hi, _ = gz_enc(b)
        if perturb == 'capfar' and i == 780:
            # use the cap value beyond b*: must be rejected by the validity rule
            if not (b < BS):
                print('control capfar: cap form requested at b = .78 > b*: rejected (validity test)')
                ok = False
        slack = lo - F(1, 1000) - P
        vals[i] = (P, lo, hi)
        if slack < 0 or not (hi < P + F(1001, 10 ** 6)) or not (F(1255, 1000) * P > F(125, 100) * (P + F(1001, 10 ** 6))):
            ok = False
            print('knot fail', i, float(slack))
        if minslack is None or slack < minslack:
            minslack, worst = slack, i
    a = 1 + L * L
    _, _, Chi = cap_enc(F(0))
    zmin = F(85, 100)
    assert T3(zmin) < F(-20, 1000) / sq_enc(1 + F(20, 1000) ** 2)[1]    # z > .85 for b >= -.02
    maxerr = F(0)
    for i, j in zip(B, B[1:]):
        l, h = F(i, 1000), F(j, 1000)
        M = max(2 * Chi * a / (1 + L * l) ** 3, F(4, 3) / zmin ** 5)
        err = M * (h - l) ** 2 / 8
        maxerr = max(maxerr, err)
        if not err < F(1, 1000):
            ok = False; print('chord fail', i, j, float(err))
    return ok and bstar_ok(), minslack, worst, maxerr


def hp_checks():
    # z-parametrisation: cos th = T3(z), sin th = S = sqrt(1 - T3^2), b = T3/S, g = 1/S
    def bH(z):
        c = 4 * z ** 3 - 3 * z
        S = (1 - c * c).sqrt()
        return c / S, 1 / (S * z ** 3), S
    out = []
    for zs in ['0.86', '0.9', '0.95', '0.99']:
        z = Dm(zs); e = Dm('1e-18')
        (b0, H0, S0), (b1, H1, _), (b2, H2, _) = bH(z - e), bH(z), bH(z + e)
        # derivatives w.r.t. b via z: dH/db = H_z / b_z, d2H/db2 = (d/dz(H_z/b_z))/b_z
        bz = (b2 - b0) / (2 * e); Hz = (H2 - H0) / (2 * e)
        d1 = Hz / bz
        c4 = 8 * z ** 4 - 8 * z ** 2 + 1
        d1_formula = c4 / z ** 4
        # second derivative from first derivatives at z +- e
        def d1at(zz):
            (ba, Ha, _), (bb, Hb, _) = bH(zz - e), bH(zz + e)
            return ((Hb - Ha) / (2 * e)) / ((bb - ba) / (2 * e))
        e2 = Dm('1e-12')
        bm = bH(z - e2)[0]; bp = bH(z + e2)[0]
        d2 = (d1at(z + e2) - d1at(z - e2)) / (bp - bm)
        g = 1 / bH(z)[2]
        d2_formula = Dm(4) / (3 * g ** 3 * z ** 5)
        out.append((zs, float(d1 - d1_formula), float((d2 - d2_formula) / d2_formula)))
    # cap form second derivative at b = .3 by finite differences (exact rational arithmetic)
    def capf(b):
        return (1 + b * b) / (1 + L * b)
    b = F(3, 10); h = F(1, 10 ** 6)
    fd = (capf(b + h) - 2 * capf(b) + capf(b - h)) / h ** 2
    exact2 = 2 * (1 + L * L) / (1 + L * b) ** 3
    capdev = float(fd - exact2)
    # junction C^1: theta* = 3 alpha / 2, phi* = alpha/2.  Left (cap side, b < b*) derivative:
    # C (2b(1+Lb) - L(1+b^2))/(1+Lb)^2 ; right: cos(4phi)/cos^4(phi).
    Ld = Dm(7) / Dm(5)
    sq = (1 + Ld * Ld).sqrt()
    ca = Ld / sq                                    # cos alpha
    cphi = ((1 + ca) / 2).sqrt()                    # cos(alpha/2)
    c4 = 8 * cphi ** 4 - 8 * cphi ** 2 + 1
    right = c4 / cphi ** 4
    # b* = cot(3 alpha/2): cos(3a/2) = 4c^3-3c with c = cos(a/2)
    c3 = 4 * cphi ** 3 - 3 * cphi
    bstar = c3 / (1 - c3 * c3).sqrt()
    Cd = 2 * (1 + Ld * Ld) / (sq + Ld)
    left = Cd * (2 * bstar * (1 + Ld * bstar) - Ld * (1 + bstar * bstar)) / (1 + Ld * bstar) ** 2
    # also continuity of values
    vcap = Cd * (1 + bstar * bstar) / (1 + Ld * bstar)
    vgz = (1 + bstar * bstar).sqrt() / cphi ** 3
    return out, capdev, float(bstar), float(left - right), float(vcap - vgz)


if __name__ == '__main__':
    out, capdev, bstar, dj, vj = hp_checks()
    for zs, e1, e2 in out:
        print(f'z={zs}: dH/db - cos4phi/cos^4phi = {e1:.2e};  relative error of H\'\' vs 4/(3g^3z^5) = {e2:.2e}')
    print(f'cap form: finite difference minus 2(1+L^2)/(1+Lb)^3 at b=.3: {capdev:.2e}')
    print(f'b* = {bstar:.15f}; junction derivative difference {dj:.2e}; value difference {vj:.2e}')
    ok, ms, w, me = check()
    print('knots + chords + b*:', 'PASS' if ok else 'FAIL', 'min slack Htrue - .001 - P =', float(ms), 'at', w,
          'max chord error', float(me))
    for ctl in ('P', 'capfar'):
        okc, *_ = check(ctl)
        print('control', ctl, ':', 'FAILS as required' if not okc else 'DID NOT FAIL (bad control)')
    assert ok and all(abs(e1) < 1e-20 and abs(e2) < 1e-6 for _, e1, e2 in out) and abs(dj) < 1e-40 and abs(vj) < 1e-40
