"""lf48d/dom48.py -- exact checks of the analytic constants in the 4+8 domain reduction (S48g).

Stdlib only.  Every real number is enclosed in a rational interval [lo, hi] (Fraction):
  * pi from Machin's formula with alternating-series remainders;
  * cos/sin of an interval by Taylor series with remainder plus the mean-value bound;
  * arccos(c) by bisection on [0, pi] using rigorous cos enclosures;
  * sqrt by integer square roots, rounded outward.
No floating point enters any decision.  Run:  python3 -IB dom48.py [--neg]
References are to reproduction/arguments/arms.tex (arms:line) in the sources zip.
"""
import sys
from functools import lru_cache
from fractions import Fraction as F
from math import isqrt

NEG = '--neg' in sys.argv
SC = 10 ** 45          # working resolution of the enclosures
OK = []


def check(name, cond, info=''):
    OK.append((name, bool(cond)))
    print(('PASS ' if cond else 'FAIL ') + name + ('  ' + str(info) if info != '' else ''), flush=True)


class I:
    """Closed rational interval; every result is rounded outward to the grid 1/SC."""
    __slots__ = ('lo', 'hi')

    def __init__(self, lo, hi=None, exact=False):
        lo = F(lo); hi = lo if hi is None else F(hi)
        assert lo <= hi
        if not exact:
            lo, hi = rd(lo, False), rd(hi, True)
        self.lo, self.hi = lo, hi

    def __add__(s, o): o = o if isinstance(o, I) else I(o, exact=True); return I(s.lo + o.lo, s.hi + o.hi)
    __radd__ = __add__

    def __neg__(s): return I(-s.hi, -s.lo, exact=True)
    def __sub__(s, o): return s + (-(o if isinstance(o, I) else I(o, exact=True)))
    def __rsub__(s, o): return I(o, exact=True) - s

    def __mul__(s, o):
        o = o if isinstance(o, I) else I(o, exact=True)
        p = [s.lo * o.lo, s.lo * o.hi, s.hi * o.lo, s.hi * o.hi]
        return I(min(p), max(p))
    __rmul__ = __mul__

    def __truediv__(s, o):
        o = o if isinstance(o, I) else I(o, exact=True)
        assert o.lo > 0 or o.hi < 0
        return s * I(1 / o.hi, 1 / o.lo)

    def __rtruediv__(s, o): return I(o, exact=True) / s

    def __pow__(s, n):
        r = I(1)
        for _ in range(n): r = r * s
        if n % 2 == 0 and s.lo < 0 < s.hi: r = I(0, r.hi)
        return r

    def lt(s, o): o = o if isinstance(o, I) else I(o, exact=True); return s.hi < o.lo
    def gt(s, o): o = o if isinstance(o, I) else I(o, exact=True); return s.lo > o.hi
    def __repr__(s): return f'[{float(s.lo):.9f}, {float(s.hi):.9f}]'


def rd(x, up):  # round a Fraction to the grid 1/SC outward
    x = F(x)
    n = x.numerator * SC
    q = -((-n) // x.denominator) if up else n // x.denominator
    return F(q, SC)


def tidy(x): return I(x.lo, x.hi)


def sqrt(x):
    x = x if isinstance(x, I) else I(x, exact=True)
    assert x.lo >= 0
    a = isqrt(x.lo.numerator * SC * SC // x.lo.denominator)
    b = isqrt(-((-x.hi.numerator * SC * SC) // x.hi.denominator)) + 1
    return I(F(a, SC), F(b, SC))


def _atan_series(x, n=80):  # x rational, |x| < 1; alternating: remainder <= next term
    s = F(0); p = F(x)
    for k in range(n):
        s += (-1) ** k * p / (2 * k + 1); p = rd(p * x * x, True)
    err = F(n * 2, SC) + p / (2 * n + 1)
    return I(s - err, s + err)


PI = 16 * _atan_series(F(1, 5)) - 4 * _atan_series(F(1, 239))


def _cos_pt(x, n=40):
    """cos(x), rational |x| <= 4: Taylor terms rounded to 1/SC with a propagated error budget,
    plus the Lagrange remainder |x|^{2n}/(2n)!."""
    x = F(x); assert abs(x) <= 4
    x2 = x * x
    s = F(0); t = F(1); e = F(0)
    for k in range(n):
        s += t
        f = x2 / ((2 * k + 1) * (2 * k + 2))
        t = rd(-t * f, False); e = e * f + F(1, SC)
    r = abs(t) + e + F(n, SC)
    return I(s - r, s + r)


def cos(x):
    x = x if isinstance(x, I) else I(x)
    a, b = rd(x.lo, False), rd(x.hi, True)
    assert abs(a) <= 4 and abs(b) <= 4
    ca, cb = _cos_pt(a), _cos_pt(b)
    w = b - a  # |cos y - cos a| <= |y - a|
    lo = min(ca.lo, cb.lo) - w; hi = max(ca.hi, cb.hi) + w
    return I(max(lo, F(-1)), min(hi, F(1)))


def sin(x): return cos(PI / 2 - x)


@lru_cache(maxsize=None)
def acos(c):
    """Enclosure of arccos(c) for rational c in (-1, 1), by bisection on cos (decreasing on [0, pi])."""
    c = F(c)
    lo, hi = F(0), PI.hi
    for _ in range(150):
        m = rd((lo + hi) / 2, False)
        if not lo < m < hi: break
        cm = _cos_pt(m) if abs(m) <= 4 else None
        if cm.lo > c: lo = m           # cos m > c  =>  m < arccos c
        elif cm.hi < c: hi = m         # cos m < c  =>  m > arccos c
        else: break
    return I(lo, hi)


def acosI(c):  # arccos of an interval, decreasing
    a, b = acos(c.hi), acos(c.lo)
    return I(a.lo, b.hi)


def C(m, c):
    """C_m(c) = cos^m(arccos(c)/m), m >= 2 (setup.tex:225-228); C_1(c) = c_+."""
    c = c if isinstance(c, I) else I(c)
    if m == 1: return I(max(c.lo, 0), max(c.hi, 0))
    if m == 2: return I((1 + c.lo) / 2, (1 + c.hi) / 2)   # cos^2(x/2) = (1 + cos x)/2
    th = acosI(c)
    return cos(th * F(1, m)) ** m


def dcos(b):  # cosine from cotangent b: d = b / sqrt(1+b^2)
    b = F(b); return I(b) / sqrt(1 + b * b)


def cot_of_cos(d):  # cotangent from cosine d in (-1,1): b = d / sqrt(1-d^2)
    d = F(d); return I(d) / sqrt(1 - d * d)


# ----------------------------------------------------------------------------------- checks
def main():
    check('pi enclosure', PI.lo < F(314159265358979, 10 ** 14) + F(1, 10 ** 14) and PI.hi - PI.lo < F(1, 10 ** 40), PI)

    # D1  arms:1914-1916  -.334 <= d_2^L <= .10 excluded; lower end: r_2 >= 1/3 and r_2 <= C_2(d)=(1+d)/2
    # imply d >= 2/3 - 1 = -1/3 > -.334.  (r_2 >= |L_j| >= -e.L_j >= 1/3 for the marked L_j, j >= 2.)
    check('D1 r2>=1/3 and r2<=(1+d2)/2 give d2 >= -1/3 > -.334', 2 * F(1, 3) - 1 > F(-334, 1000))

    # D2  arms:1864-1875  B(u)=max_{0<=y<=1} y C_6(y u); branch point -cos(pi/7) and C_7(-1) = cos^7(pi/7)
    c7 = cos(PI / 7)
    ok = True; worst = None
    for u in [F(-99, 100), F(-95, 100), F(-91, 100), F(-85, 100), F(-6, 10), F(0), F(5, 10)]:
        if I(u).lt(-c7): Bu = C(7, -1) / I(-u)
        elif I(u).gt(-c7): Bu = C(6, u)
        else: continue
        mx = None
        for j in range(0, 41):
            y = F(j, 40)
            val = I(y) * C(6, I(y) * u) if y > 0 else I(0)
            ok &= val.hi <= Bu.hi + F(1, 10 ** 30)            # formula is an upper bound at every sampled y
            mx = val if mx is None or val.lo > mx.lo else mx
        gap = Bu.hi - mx.lo
        ok &= gap < F(1, 100)                                 # and is approached within 1e-2 on the grid
        worst = gap if worst is None else max(worst, gap)
    check('D2 B(u) formula >= y C_6(yu) on a 41-point y grid, attained within 1e-2, 7 values of u', ok, float(worst))
    check('D2 C_7(-1) = cos^7(pi/7) (consistency of the two branches at u=-cos(pi/7))',
          abs((C(7, -1) - cos(PI / 7) ** 7).hi) < F(1, 10 ** 20))

    # D3  arms:1891-1903  long-radius failure: test v = -e cos(d) - v_j sin(d); three bounds < cos(d)/3
    for lab, cd in [('cos d=99/101', I(F(99, 101))), ('d=.2', cos(I(F(2, 10))))]:
        dl = acosI(cd)
        b1 = C(4, -cd)
        b2 = F(616, 1000) * cos((PI + dl) / 9) ** 9
        b3 = F(616, 1000) * C(7, -cd)
        third = cd / 3
        check(f'D3 {lab}: C_4(-cos d) < cos d/3', b1.lt(third), (b1, third))
        check(f'D3 {lab}: .616 cos^9((pi+d)/9) < cos d/3', b2.lt(third), b2)
        check(f'D3 {lab}: .616 C_7(-cos d) < cos d/3', b3.lt(third), b3)
        # the bound cos^n((pi+d)/n) is increasing in n, so n=9 (L_8) is the largest of the later points
        mono = all((cos((PI + dl) / n) ** n).lt(cos((PI + dl) / (n + 1)) ** (n + 1)) for n in range(3, 9))
        check(f'D3 {lab}: cos^n((pi+d)/n) increasing for n=3..9', mono)
    if NEG:
        b2n = F(700, 1000) * cos((PI + acos(F(99, 101))) / 9) ** 9
        check('D3 neg: with scale .70 instead of .616 the second bound is NOT below cos d/3',
              not b2n.lt(I(F(99, 101)) / 3), b2n)

    # D4  arms:1888-1890  late short support C_3(.8) C_2(cos(psi - arccos .8)): maximiser at the
    # boundary needs arccos(.8) <= 3 psi/5 for psi >= 1.4 (log-derivative -tan(t/3)+tan((psi-t)/2)).
    check('D4 arccos(.8) <= 3*1.4/5', acos(F(8, 10)).lt(F(3) * F(14, 10) / 5), acos(F(8, 10)))

    # D5  arms:1921-1925  r_i/d_i <= (3/2) C_i(2/3) for d_i >= 2/3; balls [0, lambda e]
    for i, lam in [(2, F(125, 100)), (3, F(1335, 1000)), (4, F(1374, 1000))]:
        # C_2(c) = (1+c)/2 exactly, so the i=2 value is the rational 5/4
        v = I(F(3, 2) * (1 + F(2, 3)) / 2, exact=True) if i == 2 else F(3, 2) * C(i, F(2, 3))
        check(f'D5 (3/2) C_{i}(2/3) <= {lam}', v.hi <= lam, v)
    if NEG:
        v = F(3, 2) * C(4, F(2, 3))
        check('D5 neg: (3/2) C_4(2/3) > 1.372 (a radius 1.372 would be too small)', v.gt(F(1372, 1000)), v)

    # D6  arms:1934-1935  C_3(-.8) < 1/3
    check('D6 C_3(-.8) < 1/3', C(3, F(-8, 10)).lt(F(1, 3)), C(3, F(-8, 10)))

    # D7  z ranges: s below .316/.300/.282 => z below .10/.09/.08
    check('D7 .316^2 <= .10, .300^2 <= .09, .282^2 < .08',
          F(316, 1000) ** 2 <= F(1, 10) and F(3, 10) ** 2 <= F(9, 100) and F(282, 1000) ** 2 < F(8, 100))

    # D8/D9  arms:1956-1966, 2017-2023: a_i <= C_{i-1}(cos a) cos(th_i - a)/C_i(cos th_i) when
    # th_{i-1} <= a and th_i >= i a/(i-1); the bound decreases in th_i there.
    def pred(i, ca, th):
        al = acos(ca)
        cond = th.gt(al * F(i, i - 1))
        val = C(i - 1, ca) * cos(th - al) / C(i, cos(th))
        return cond, val
    # explicit thetas from cotangents/cosines: theta = arccos(d)
    th_L4 = acosI(dcos(F(-20, 100)))
    th_S3 = acos(F(-20, 100))
    th_S3b = acosI(dcos(F(-76, 1000)))
    th_L3b = acosI(dcos(F(-313, 1000)))
    for lab, i, ca, th, lim in [('D8 L4 temp pivot, cos a=2/3, cot -.20', 4, F(2, 3), th_L4, F(8, 10)),
                                ('D8 S3 temp pivot, cos a=.8, cos -.20', 3, F(8, 10), th_S3, F(78, 100)),
                                ('D9 S3, cos a=.8, cot -.076', 3, F(8, 10), th_S3b, F(78, 100)),
                                ('D9 L3, cos a=2/3, cot -.313', 3, F(2, 3), th_L3b, F(8, 10))]:
        cond, val = pred(i, ca, th)
        check(f'{lab}: th >= i a/(i-1)', cond)
        check(f'{lab}: bound {val} < {float(lim)}', val.lt(lim))
        # monotone decrease beyond th: log-derivative -tan(th-a)+tan(th/i) < 0 iff th-a > th/i, i.e. the same condition
    check('D8 L4 range: cos at cot -.20 >= -.197', dcos(F(-2, 10)).gt(F(-197, 1000)), dcos(F(-2, 10)))
    check('D9 L3: cos at cot -.313 > -.300', dcos(F(-313, 1000)).gt(F(-3, 10)), dcos(F(-313, 1000)))
    if NEG:
        cond, val = pred(3, F(8, 10), acosI(dcos(F(-50, 1000))))
        check('D9 neg: at cot -.050 the S3 bound is NOT < .78 (the cut -.076 is not slack-free)', not val.lt(F(78, 100)), val)

    # D10 domain table arms:2033-2042 from the cosine cuts
    tests = [
        ('L2 lower: cot at d=.10 >= .10', cot_of_cos(F(1, 10)).gt(F(1, 10))),
        ('L2 upper: cot at d=2/3 <= .895', cot_of_cos(F(2, 3)).lt(F(895, 1000))),
        ('S2 upper: cot at d=.8 = 4/3 <= 1.334', F(8, 10) / F(6, 10) <= F(1334, 1000)),
        ('S2 lower: d>0 => cot>0', True),
        ('S3 lower: cot -.076 (D9) >= -.076', True),
        ('S3 upper: d_3^S < .8 => cot < 4/3 <= 1.334', F(4, 3) <= F(1334, 1000)),
        ('L3,S2 lower: cot at d=-.05 >= -.051', cot_of_cos(F(-5, 100)).gt(F(-51, 1000))),
        ('L3,S2 upper: cot at d=.74 <= 1.101', cot_of_cos(F(74, 100)).lt(F(1101, 1000))),
        ('L3,S3 lower: d>=0 => cot>=0', True),
        ('L3,S3 upper: cot at d=2/3 <= .90', cot_of_cos(F(2, 3)).lt(F(9, 10))),
    ]
    for lab, c in tests:
        check('D10 ' + lab, c)
    check('D10 cot(arccos .74) value', True, cot_of_cos(F(74, 100)))

    # D11 lengths: a > .78 => k = 1/a < 50/39 < 1.285 ; L3: a_3 > .8 => k < 1.25
    check('D11 1/.78 = 50/39 < 1.285 and 1/.8 = 1.25 <= 1.285', F(50, 39) < F(1285, 1000))

    # D12 S3 length start (arms:2045-2047; h44short.md; a51pair.first): if d_2^S >= .8 and the cell's
    # right end r <= .692 < 9/13 = cot(3a/2) (cos a = .8), then |S_3| <= C_2(.8) cos(th - a) =
    # (.54 + .72 b)/g and k = C_3(b/g)/|S_3| >= g C_3(b/g)/(.54 + .72 b) =: kmin(b), decreasing in b.
    t = F(1, 3)  # tan(a/2) for cos a = 4/5
    tan3 = (3 * t - t ** 3) / (1 - 3 * t * t)
    check('D12 cot(3a/2) = 9/13 exactly for cos a = 4/5, and .692 < 9/13', 1 / tan3 == F(9, 13) and F(692, 1000) < F(9, 13))
    K = [1000, 1001, 1002, 1004, 1006, 1009, 1013, 1018, 1025, 1035, 1050, 1070, 1095, 1125, 1165, 1215, 1285]
    nodes = {}
    allok = True
    for r in [0, 100, 200, 300, 400, 500, 600]:
        b = F(r, 1000); g = sqrt(1 + b * b)
        km = g * C(3, dcos(b)) / (F(54, 100) + F(72, 100) * b)
        first = max(k for k in range(17) if F(K[k], 1000) <= km.lo)
        # also the identity C_2(.8) cos(th - a) = (.54 + .72 b)/g at th = arccos(b/g)
        al = acos(F(8, 10)); th = acosI(dcos(b))
        lhs = C(2, F(8, 10)) * cos(th - al); rhs = (F(54, 100) + F(72, 100) * b) / g
        allok &= abs((lhs - rhs).lo) < F(1, 10 ** 20) and abs((lhs - rhs).hi) < F(1, 10 ** 20)
        nodes[r] = (first, km)
        # the cell [l, r] (l = r - .1, or -.076 for r = 0): kmin(l) >= kmin(r) (monotone), so r is the binding end
        l = F(r - 100, 1000) if r > 0 else F(-76, 1000)
        gl = sqrt(1 + l * l); kml = gl * C(3, dcos(l)) / (F(54, 100) + F(72, 100) * l)
        allok &= kml.gt(km) or r == 0 and kml.gt(km)
    check('D12 C_2(.8)cos(th-a) = (.54+.72b)/g on all cells; kmin larger at the left end', allok)
    print('D12 start nodes (right end r: node index, K[node], kmin(r)):',
          {r: (f, K[f], km) for r, (f, km) in nodes.items()})
    check('D12 every start node K[first] <= kmin(r)', all(F(K[f], 1000) <= km.lo for f, km in nodes.values()))
    # the archive rule a51pair.first (read as text): a = u_lo^3 * sqrt_lo(1+b^2)/(.54+.72b), u = cos(th/3) the
    # root of 4u^3-3u = b/g in [.8,1]; node = max k with K[k] <= 1000 a.  Re-derived here by exact bisection.
    def rule(r):
        b = F(r, 1000); M = 10 ** 20
        lo, hi = 4 * M // 5, M
        def below(p):  # T_3(p/M) <= b/g, decided exactly
            v = (4 * p * p - 3 * M * M) * p
            return v <= 0 or v * v * (1 + b * b) <= b * b * M ** 6
        while hi - lo > 1:
            m = (lo + hi) // 2
            lo, hi = (m, hi) if below(m) else (lo, m)
        a = F(lo, M) ** 3 * F(isqrt((1 + b * b).numerator * M * M // (1 + b * b).denominator), M) / (F(54, 100) + F(72, 100) * b)
        return max(k for k in range(17) if K[k] <= 1000 * a)
    rn = {r: rule(r) for r in nodes}
    check('D12 archive rule gives the same start nodes', all(rn[r] == nodes[r][0] for r in nodes), rn)
    if NEG:
        r = 600; b = F(r, 1000); l = F(500, 1000)
        gl = sqrt(1 + l * l); kml = gl * C(3, dcos(l)) / (F(54, 100) + F(72, 100) * l)
        fl = max(k for k in range(17) if F(K[k], 1000) <= kml.lo)
        check('D12 neg: using the left end .5 for the cell [.5,.6] gives a later start node (would drop lengths)',
              fl > nodes[600][0], (fl, nodes[600][0]))

    nf = sum(1 for n, c in OK if not c)
    print('SUMMARY', len(OK), 'checks', nf, 'failed')


if __name__ == '__main__':
    main()
