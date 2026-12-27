"""Independent exact-rational check of Lemma W wall times (nsreview).
Interval arithmetic in Fractions; sqrt by integer isqrt brackets; C_m via the Chebyshev
branch T_m(u)=c on [cos(pi/m),1].  Adaptive bisection in (b,z) until
r*|X_h|*C_m(cos) < 1/T on every box (strict), h chosen by float search per box.
Model (Lemma W, ../nonstrict13_audit): e=(1,0,0), D=(0,1,0), w=(0,0,1); pivot n=(b, side*c, s)/g,
g=sqrt(1+b^2), c=sqrt(1-z), s=sqrt z; J=(1,0,beta s), K=D-tau J; X_h=-J+hK;
pivot length r <= C_i(b/g) (k=1).  Bound: -q.J <= r |X_h| C_m(n.X_h/|X_h|)."""
import sys, math
from fractions import Fraction as F
from math import isqrt
S = 10**15
def sqlo(x):
    x = F(x); assert x >= 0
    return F(isqrt(x.numerator*S*S//x.denominator), S)
def sqhi(x):
    x = F(x); v = isqrt(-(-x.numerator*S*S//x.denominator))
    if F(v*v, S*S) < x: v += 1
    return F(v, S)
PI_LO, PI_HI = F(314159265358979, 10**14), F(314159265358980, 10**14)
def coshi(x):  # upper bound of cos x, 0<=x<=1
    return 1 - x*x/2 + x**4/24
def cheb(m, u):
    a, b = F(1), u
    if m == 0: return a
    for _ in range(m-1): a, b = b, 2*u*b - a
    return b
def Cm_hi(m, c):
    c = F(c)
    if m == 1: return max(c, F(0))
    if c >= 1: return F(1)
    cl = coshi(PI_LO/m)          # >= cos(pi/m)
    if cl > 1: cl = F(1)
    if cheb(m, cl) >= c: return cl**m
    lo, hi = cl, F(1)
    for _ in range(48):
        mid = (lo+hi)/2
        if cheb(m, mid) >= c: hi = mid
        else: lo = mid
    return hi**m
def imul(a, b):
    p = [a[0]*b[0], a[0]*b[1], a[1]*b[0], a[1]*b[1]]; return (min(p), max(p))
def F_hi(b0, b1, z0, z1, beta, tau, i, m, side, h):
    # g in [glo, ghi]
    glo = F(1) if b0 <= 0 <= b1 else sqlo(1 + min(b0*b0, b1*b1))
    ghi = sqhi(1 + max(b0*b0, b1*b1))
    d_hi = b1 / (sqlo(1 + b1*b1) if b1 >= 0 else sqhi(1 + b1*b1))
    r = Cm_hi(i, d_hi)
    a = 1 + h*tau
    assert a > 0
    nx_lo = sqlo(a*a*(1 + beta*beta*z0) + h*h); nx_hi = sqhi(a*a*(1 + beta*beta*z1) + h*h)
    c_lo, c_hi = sqlo(1 - z1), sqhi(1 - z0)
    num_hi = -a*(b0 + beta*z0) + max(side*h*c_lo, side*h*c_hi)
    if num_hi >= 0: cos_hi = num_hi / (glo*nx_lo)
    else: cos_hi = num_hi / (ghi*nx_hi)
    return r * nx_hi * Cm_hi(m, min(cos_hi, F(1)))
def Fpt(b, z, beta, tau, i, m, side, h):
    g = math.hypot(1, b); d = b/g
    C = lambda mm, c: max(c, 0) if mm == 1 else math.cos(math.acos(max(-1, min(1, c)))/mm)**mm
    a = 1 + h*tau; nx = math.sqrt(a*a*(1+beta*beta*z) + h*h)
    return C(i, d) * nx * C(m, (-a*(b+beta*z) + side*math.sqrt(1-z)*h)/(g*nx))
def besth(b, z, *p):
    best = min((Fpt(b, z, *p, k/50), k/50) for k in range(-400, 401))[1]
    best = min((Fpt(b, z, *p, best + k/5000), best + k/5000) for k in range(-100, 101))[1]
    return F(round(best*2000), 2000)
def certify(b0, b1, z0, z1, T, beta, tau, i, m, side, depth=0, stats=None):
    p = (beta, tau, i, m, side)
    h = besth(float(b0+b1)/2, float(z0+z1)/2, *p)
    f = F_hi(b0, b1, z0, z1, *p, h)
    if f * T < 1:
        stats['boxes'] += 1; stats['minwall'] = min(stats['minwall'], 1/f); return True
    if depth > 30: return False
    if (b1-b0) >= 4*(z1-z0) or z1 == z0:
        bm = (b0+b1)/2
        return certify(b0, bm, z0, z1, T, *p, depth+1, stats) and certify(bm, b1, z0, z1, T, *p, depth+1, stats)
    zm = (z0+z1)/2
    return certify(b0, b1, z0, zm, T, *p, depth+1, stats) and certify(b0, b1, zm, z1, T, *p, depth+1, stats)
CASES = [  # name, beta, tau, pivot i, order m, side, b-band, zmax, cutoff (max over the text's cutoffs on the band)
 ("4+8 L8/L2 b[.10,.20]", '.6', '.16', 2, 7, 1, ('.10', '.20'), '.10', '2.25'),
 ("4+8 L8/L2 b[.20,.30]", '.6', '.16', 2, 7, 1, ('.20', '.30'), '.10', '2.20'),
 ("4+8 L8/L2 b[.30,.40]", '.6', '.16', 2, 7, 1, ('.30', '.40'), '.10', '2.145'),
 ("4+8 L8/L2 b[.40,.50]", '.6', '.16', 2, 7, 1, ('.40', '.50'), '.10', '2.095'),
 ("4+8 L8/L2 b[.50,.60]", '.6', '.16', 2, 7, 1, ('.50', '.60'), '.10', '2.06'),
 ("4+8 L8/L2 b[.60,.70]", '.6', '.16', 2, 7, 1, ('.60', '.70'), '.10', '2.04'),
 ("4+8 L8/L2 b[.70,.895]", '.6', '.16', 2, 7, 1, ('.70', '.895'), '.10', '2.03'),
 ("4+8 L8/L3", '.6', '.16', 3, 6, 1, ('-.051', '1.101'), '.10', '2.026'),
 ("4+8 L7/L2", '.6', '.16', 2, 6, 1, ('.10', '.895'), '.10', '2.25'),
 ("4+8 L7/L3", '.6', '.16', 3, 5, 1, ('-.051', '1.101'), '.10', '2.25'),
 ("4+8 L6/L2", '.6', '.16', 2, 5, 1, ('.10', '.895'), '.10', '2.32'),
 ("4+8 L6/L3", '.6', '.16', 3, 4, 1, ('-.051', '1.101'), '.10', '2.32'),
 ("4+8 S4/S2", '.6', '.16', 2, 3, -1, ('0', '1.334'), '.10', '2.32'),
 ("4+8 S4/S3", '.6', '.16', 3, 2, -1, ('-.076', '1.334'), '.10', '2.32'),
 ("5+7 L7/L2", '.6', '.07', 2, 6, 1, ('.10', '.80'), '.08', '2.14'),
 ("5+7 L7/L3 b<=.8", '.6', '.07', 3, 5, 1, ('-.14', '.80'), '.08', '2.14'),
 ("5+7 L7/L3 b>=.8", '.6', '.07', 3, 5, 1, ('.80', '1.70'), '.08', '2.32'),
 ("5+7 L6/L2", '.6', '.07', 2, 5, 1, ('.10', '.80'), '.08', '2.32'),
 ("5+7 L6/L3", '.6', '.07', 3, 4, 1, ('-.14', '1.70'), '.08', '2.32'),
 ("5+7 S5/S2", '.6', '.07', 2, 4, -1, ('.08', '1.334'), '.08', '2.32'),
 ("5+7 S5/S3", '.6', '.07', 3, 3, -1, ('-.09', '1.62'), '.08', '2.32'),
 ("6+6 p6/p2", '.36', '0', 2, 5, 1, ('.10', '1.4'), '.0576', '2.32'),
 ("6+6 p6/p3", '.36', '0', 3, 4, 1, ('-.02', '1.3'), '.0576', '2.32'),
]
if __name__ == '__main__':
    sel = sys.argv[1] if len(sys.argv) > 1 else ''
    for name, beta, tau, i, m, side, (bl, bh), zm, T in CASES:
        if sel and sel not in name: continue
        st = {'boxes': 0, 'minwall': F(10**9)}
        b0, b1, zmax, Tq = F(bl), F(bh), F(zm), F(T)
        nb = max(1, int((b1-b0)/F(1, 40)))
        ok = all(certify(b0+(b1-b0)*k/nb, b0+(b1-b0)*(k+1)/nb, F(0), zmax, Tq, F(beta), F(tau), i, m, side, 0, st)
                 for k in range(nb))
        print(f"{name}: cutoff {T}  {'CERTIFIED wall > cutoff' if ok else 'NOT certified'}  "
              f"boxes {st['boxes']}  min box bound {float(st['minwall']):.5f}", flush=True)
