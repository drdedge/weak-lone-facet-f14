"""Independent closed-cover check for the T5888 and T6597 band menus.

Run: python3 -IBS covercheck.py <archive>/research/f13_final
(stdlib only; exact Fractions; reads menu files, executes nothing from the archive)

For every angular strip Q in [i, i+1]/1000 it computes, with its own rational
bounds (alternating series for atan and cos, pi by Machin's formula), an
interval [lo, hi] that contains every admissible norm n of the anchor row,
and checks that the CLOSED bands [l, h] of the menu whose Q-range contains
the strip cover [lo, hi] (overlap at a shared endpoint is enough, so a tie
body sitting on a band boundary is covered). Admissible-n bounds:

  upper menus (Q3 in [.5,2.9]):     1/3 <= n <= F_3(theta)
  first crossing at depth j:        n >= 1/3 / F_g(pi - theta),  g = suffix factors
                                    n <= F_j(theta),  n <= c_j * cos(theta - theta0)
  with F_k(phi) = cos^k(phi/k); c_j = F_{j-1}(theta0) on the improved range,
  1 otherwise (LOW39 l.24-30, SHORT l.15-20).
These bounds are re-derived in README.md s.2 from the weak links alone.
"""
import sys, json
from fractions import Fraction as F
from pathlib import Path

PI_LO, PI_HI = F(333, 106), F(355, 113)   # replaced below by Machin brackets
SCALE = 1 << 96          # outward rounding grid 2^-96 keeps Fractions small

def dn(x):
    return F((x.numerator * SCALE) // x.denominator, SCALE)

def upr(x):
    return F(-((-x.numerator * SCALE) // x.denominator), SCALE)

def atan_bounds(x, n=60):
    """Rational lo <= atan(x) <= hi for x >= 0 (alternating series, x <= 1)."""
    x = F(x)
    if x < 0:
        lo, hi = atan_bounds(-x, n)
        return -hi, -lo
    if x > 2:
        lo, hi = atan_bounds(1 / x, n)
        return dn(PI_LO / 2 - hi), upr(PI_HI / 2 - lo)
    if x > F(1, 2):    # atan x = pi/4 + atan((x-1)/(x+1)), |(x-1)/(x+1)| <= 1/3
        lo, hi = atan_bounds((x - 1) / (x + 1), n)
        return dn(PI_LO / 4 + lo), upr(PI_HI / 4 + hi)
    x = dn(x) if x.denominator > SCALE else x
    s_lo = s_hi = F(0); p = x; x2 = x * x
    prev = None
    for k in range(n):
        t = p / (2 * k + 1)
        if k % 2 == 0: s_lo, s_hi = dn(s_lo + t), upr(s_hi + t)
        else: s_lo, s_hi = dn(s_lo - t), upr(s_hi - t)
        p = upr(p * x2) if k % 2 == 0 else dn(p * x2)
        if t < F(1, 1 << 90): break
    # remainder of an alternating series is below the next term; widen by it
    return dn(s_lo - t), upr(s_hi + t)

# pi by Machin's formula from the rigorous atan brackets above
_a = atan_bounds(F(1, 5)); _b = atan_bounds(F(1, 239))
PI_LO, PI_HI = dn(16 * _a[0] - 4 * _b[1]), upr(16 * _a[1] - 4 * _b[0])
assert F(333, 106) < PI_LO < PI_HI < F(355, 113)

def cos_up(y):
    """Upper bound for cos(y), 0 <= y <= 2: Taylor sum to an even-index term."""
    y = F(y); s = F(1); term = F(1); y2 = y * y
    for k in range(1, 26):
        term = term * y2 / ((2 * k - 1) * (2 * k))
        s = s - term if k % 2 else s + term
        s = upr(s); term = upr(term)
        if k % 2 == 0 and term < F(1, 1 << 90): break
    return s

def theta_bounds(Q):
    lo, hi = atan_bounds(F(Q))
    return 2 * lo, 2 * hi

def Fk_up(k, phi_lo):
    """Upper bound on cos^k(phi/k) given phi >= phi_lo, 0 <= phi <= pi."""
    c = min(F(1), cos_up(max(F(0), phi_lo) / k))
    assert c > 0
    r = F(1)
    for _ in range(k): r = upr(r * c)
    return r

def cos_diff_exact(Q, Q0):
    """cos(theta(Q) - theta(Q0)) exactly."""
    Q, Q0 = F(Q), F(Q0)
    c, s = (1 - Q * Q) / (1 + Q * Q), 2 * Q / (1 + Q * Q)
    c0, s0 = (1 - Q0 * Q0) / (1 + Q0 * Q0), 2 * Q0 / (1 + Q0 * Q0)
    return c * c0 + s * s0

JOINTS = [0]   # junctions where coverage needs a CLOSED shared endpoint (l == reach)

def cover(bands, lo, hi):
    """Closed union of [l,h] (sorted) reaches from lo to hi?"""
    reach = None
    for l, h in sorted(bands):
        if reach is None:
            if l > lo: return False
            reach = h
        else:
            if l > reach: break
            if l == reach and h > reach: JOINTS[0] += 1
            reach = max(reach, h)
        if reach >= hi: return True
    return reach is not None and reach >= hi

def check_upper(name, rows, Qmin=500, Qmax=2900):
    # beyond Qmax: n <= F_3 < 1/3
    tlo, _ = theta_bounds(F(Qmax, 1000))
    assert Fk_up(3, tlo) < F(1, 3), name
    bad = []
    for i in range(Qmin, Qmax):
        tlo, _ = theta_bounds(F(i, 1000))
        hi = Fk_up(3, tlo)
        lo = F(1, 3)
        if hi < lo: continue
        bands = [(F(r[2], 1000), F(r[3], 1000)) for r in rows if r[0] <= i and r[1] >= i + 1]
        if not cover(bands, lo, hi): bad.append(i)
    return bad

def check_first(name, rows, j, g, Q0, nmin, improve_from, Qmin=650, Qmax=2550):
    _, t0hi = theta_bounds(Q0)
    t0lo, _ = theta_bounds(Q0)
    bad = []
    # beyond Qmax: cos(theta-theta0) < 1/3 (scalar_lemmas L3); checked exactly here too
    assert cos_diff_exact(F(Qmax, 1000), Q0) < F(1, 3)
    for i in range(Qmin, Qmax):
        a, b = F(i, 1000), F(i + 1, 1000)
        ta_lo, _ = theta_bounds(a)
        _, tb_hi = theta_bounds(b)
        # lower bound on n from the witness: n >= 1/(3 F_g(pi - theta)), F_g increasing in theta
        Fg = Fk_up(g, PI_LO - tb_hi)
        lo = max(F(nmin), 1 / (3 * Fg))
        hj = Fk_up(j, ta_lo)
        cd = cos_diff_exact(a, Q0)        # decreasing in theta for theta >= theta0
        if improve_from is not None and i >= improve_from:
            cd = cd * Fk_up(j - 1, t0lo)
        hi = min(hj, cd)
        if hi < lo: continue
        bands = [(F(r[3], 1000), F(r[4], 1000)) for r in rows if r[1] <= i and r[2] >= i + 1]
        if not cover(bands, lo, hi): bad.append((i, float(lo), float(hi)))
    return bad

def ints(path):
    return [tuple(map(int, l.split())) for l in Path(path).read_text(encoding='utf-8-sig').splitlines() if l.strip()]

if __name__ == '__main__':
    R = Path(sys.argv[1])
    out = []
    # T5888 upper: tilted.txt columns i j l h ...
    rows = ints(R / 'tilted.txt')
    out.append(('T5888 upper Q3 in [.5,2.9] (tilted.txt, %d bands)' % len(rows), check_upper('tilted', rows)))
    # T6597 upper: schedule39(.json, b.json)
    rows = [tuple(r) for nm in ('schedule39.json', 'schedule39b.json') for r in json.loads((R / 'turns' / nm).read_text())]
    out.append(('T6597 upper Q3 in [.5,2.9] (schedule39 + 39b, %d bands)' % len(rows), check_upper('sched39', rows)))
    # T5888 lower, signed menus: s50m4 (j=4, theta0=2atan .5), s50m5 (j=5, n>=.6, theta0=2atan .65); long arm 10 -> g = 11-j
    rows = ints(R / 'forks' / 's50m4.txt')
    out.append(('T5888 Q3<=.5, j=4 signed (s50m4, %d bands)' % len(rows), check_first('s50m4', rows, 4, 7, F(1, 2), F(1, 3), None)))
    rows = ints(R / 'forks' / 's50m5.txt')
    out.append(('T5888 Q3<=.5, j=5 n>=.6 signed (s50m5, %d bands)' % len(rows), check_first('s50m5', rows, 5, 6, F(65, 100), F(6, 10), None)))
    # T6597 lower early menus: long arm 9 -> g = 10-j; improvement from .720 (j=4), .900 (j=5)
    for j, tags, Q0, nmin, imp in ((4, ('initial', 'middle', 'final'), F(1, 2), F(1, 3), 720), (5, ('initial', 'middle'), F(65, 100), F(6, 10), 900)):
        rows = [r for t in tags for r in ints(R / f'm{j}{t}.txt')]
        out.append((f'T6597 Q3<=.5, j={j} early (m{j}*, {len(rows)} bands)', check_first(f'm{j}', rows, j, 10 - j, Q0, nmin, imp)))
    # negative control: drop the band that covers strip Q=.700 at its lowest n in tilted.txt
    rows = ints(R / 'tilted.txt')
    victim = min((r for r in rows if r[0] <= 700 < r[1]), key=lambda r: r[2])
    bad = check_upper('control', [r for r in rows if r != victim])
    print('negative control (one tilted band removed):', 'detected' if bad else 'NOT DETECTED', len(bad), 'strips')
    assert bad
    print('closed shared-endpoint junctions used by the covers (strip-band pairs):', JOINTS[0])
    ok = True
    for name, bad in out:
        print(('PASS ' if not bad else 'FAIL ') + name + ('' if not bad else f'  uncovered strips: {len(bad)} first {bad[:5]}'))
        ok &= not bad
    print('ALL COVERS CLOSED' if ok else 'SOME COVER FAILED')
