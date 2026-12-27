"""Independent exact checks for group (2): SHORT3, the ANCHOR39 'rough' credit and LEAF.

Run from /tmp:  python3 -IBS <this folder>/check_short.py [seed] [count]

Nothing from research/f13_final is imported.  short3_box, rough_box and leaf_cell are
transliterations of

  paths/short3.rs:6-85        (charge, dual, check; REFINE true and false)
  paths/short3.py:9-24        (integer interface)
  turns/anchor39.py:82-103    (rough)
  leaf.rs:26-129, leaf.py     (savings, one bisection cell)

with Rust truncating '/' reproduced sign by sign.  Each returns the lower bound that the
reader would certify on a cell; it is compared in exact arithmetic with the true value of
the quantity the proof says it bounds, on explicit three-row short chains e->A->B->C with
weak links (half of them exact ties), on random closed cells containing the true
parameters (c,d,eta,u) or (Z,X).

  S1  D(A) dual menu and D(B) <= true p*max(D(A),D(B))   (positive left-tail saving)
  S2  per knot: reader bill >= 1000 * true blended maximum (ordinary g=0 and physical g>0,
      with the true b = K*max(0,1-Y_C/Y_*) when Y_C >= 0; Y_C < 0 needs C.W <= h/4)
  S3  whole cell: reader value <= true credit  (sum over knots plus the positive saving)
  S4  'rough': gain(x_lo)+value(x_hi) <= true credit with full floors
  S5  LEAF cell likewise (S1-S3 for leaf.rs)
  S6  V lower bound and its minimisation: exact rational evaluation of
      A.(1,lambda) >= V and min_x of the D(A) quotient = 256 q^3 (V0-1)/(27 V0^4)
"""
import sys
from fractions import Fraction as F
from math import isqrt, floor, ceil, cos, sin
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
from exact import T, up, dot, sub, scale, norm2, child, random_factor, unit_near, rng as mkrng

M = 10**6
UNIT = T // M
S = 2 * 10**6
SUNIT = T // S


def tdiv(a, b):
    """Rust integer '/' (truncation toward zero)."""
    q = abs(a) // abs(b)
    return q if (a >= 0) == (b > 0) else -q


MUT = set()   # negative controls only


def sqp(n):
    return isqrt(max(n, 0)) + 1


# ------------------------------------------------------------ short3.rs transliteration
def charge(price, t, z, x):
    r = x - t + (t * z) // M
    if x <= 0 or r <= 0:
        return 0
    y = x + up(t * z, M)
    f = M * M * r**4 // (y * x**3)
    return price * f // (3000 * t)


def dual(price, t, c, d, e, refine):
    if e <= 0 or d <= 0:
        return 0

    def fee(j):
        u = M - up(t * j, 80)
        if u <= 0:
            return 0
        p = c + (d * j) // 80
        if p * e <= M * M:
            return 0
        h = sqp(M * M - e * e)
        k = sqp(M * M + (M * j // 80) ** 2 - p * p)
        v = min(tdiv(M * M + p * e - h * k, 2 * M), 4 * M // 3)
        if v <= M:
            return 0
        f = (M * 256 * u**3 * (v - M)) // (81 * v**4)
        return price * M * f // (1000 * t)
    best, j = 0, 0
    for k in range(48, 193, 8):
        v = fee(k)
        if v > best:
            best, j = v, k
    if refine and best > 0:
        for h in (4, 2, 1):
            for k in (j - h, j + h):
                v = fee(k)
                if v > best:
                    best, j = v, k
    return best


def short3_box(rays, box, t, g, price, refine, trimmed=None):
    """Returns (value, credit, bills) or None if the cell is trimmed empty."""
    l, h = list(box[0]), list(box[1])
    h[1] = min(h[1], sqp(M * M - min(max(0, l[0]), h[0]) ** 2))
    l[2] = max(l[2], -h[0])
    l[0] = max(l[0], -h[2])
    if l[1] > h[1] or l[2] > h[2] or l[0] > h[0]:
        if trimmed is not None:
            trimmed[:] = [l, h]
        return None
    if trimmed is not None:
        trimmed[:] = [l, h]
    c, d, e, u = l
    cc, dd, ee, uu = h
    lo = max(c + e, 0) // 2
    hi = (cc + ee + 1) // 2
    bz = tdiv(c * (hi if c < 0 else lo), M) - 1
    bx = tdiv(d * (hi if d < 0 else lo), M) - 1
    credit = max(dual(price, t, c, d, e, refine), charge(price, t, bz, bx))
    vv = sqp(M * M - min(max(0, u), uu) ** 2)
    edge = dd + up(t * cc, M)
    fee = 0
    if g > 0:
        k = vv + up(t * uu, M)
        low = max(t, (lo * (d + (t * c) // M)) // M)
        y = up(max(edge + k, 0) * hi, 2 * M)
        fee = tdiv(g * max(low - y, 0), low)
        if 'fee' in MUT:
            fee = 3 * fee + M // 50
    net = 0
    su, sv = sqp(M * M - u * u), sqp(M * M - uu * uu)
    bills = []
    for (az, ax, ah, ar, af, ao, aw) in rays:
        q = az * (c if az < 0 else cc) + ax * dd
        first = max(ao, max(up(up(q, M) * hi, M), 0))
        if az * M < u * ar - 2 * M:
            value = az * u + ax * su
        elif az * M > uu * ar + 2 * M:
            value = az * uu + ax * sv
        else:
            value = ar * M
        v = up(up(q + value, M) * hi, 2 * M)
        top = max(first, up(ah, 4))
        if top >= v:
            bill = 1000 * top
        else:
            y = ah * fee
            bill = (588 * v + 68 * max(top, v - tdiv(y * 80, M * 1000))
                    + 83 * max(top, v - tdiv(y * 140, M * 1000))
                    + 125 * max(top, v - tdiv(y * 300, M * 1000))
                    + 136 * max(top, v - tdiv(y * 800, M * 1000)))
        bills.append(bill)
        net += aw * (1000 * af - bill)
    return net // (M * 1000) + credit * (T // M), credit, bills


def short3_rows(rays, other, tau):           # short3.py:12-18
    rows = []
    for (z, x, f, w), (o, r) in zip(rays, other):
        if x >= 0:
            continue
        assert x % UNIT == z % UNIT == 0 and w >= 0
        assert -T <= x and z * T == (abs(x) - T) * T - tau * x
        rr = up(r, UNIT) * UNIT
        assert (rr - 2 * UNIT) ** 2 <= z * z + x * x <= rr**2 and min(f, o) >= 0
        rows.append((z // UNIT, -x // UNIT, (T + x) // UNIT, up(r, UNIT), f // UNIT, up(min(f, o), UNIT), w))
    return rows


# ------------------------------------------------------------ anchor39.rough transliteration
def rough_boxes(rays, other, tau, coefficient=6800, N=96, H=24):
    """Yields (p,q,xlo,xhi,lower) for every (Z-bin, X-interval) cell of rough()."""
    data = [(z, -x, f, w, o, r) for (z, x, f, w), (o, r) in zip(rays, other) if x < 0 and f > o]
    for i in range(-N // 8, N):
        p, q = i * T // N, up((i + 1) * T, N)
        R = up(T + isqrt(T * T + 8 * q * T) + 1, 4)
        X = isqrt(R * R - min(abs(p), abs(q)) ** 2) + 1
        rows = [(x, f, w, o, max(z * p, z * q), r * R) for z, x, f, w, o, r in data]

        def value(y):
            return sum(w * max(0, f - max(o, up(2 * (d + x * y), 2 * T), up(d + x * y + e, 2 * T)))
                       for x, f, w, o, d, e in rows) // T
        for uidx in range(H):
            x = uidx * X // H
            v = x * T - tau * (T - p)
            gain = 0 if v <= 0 else coefficient * v**4 // (3000 * tau * T * (tau * p + x * T) * x**3)
            fee = value(up((uidx + 1) * X, H))
            yield p, q, x, up((uidx + 1) * X, H), R, gain + fee


# ------------------------------------------------------------ leaf.rs transliteration
def sqrt_up(x):
    assert x >= 0
    return isqrt(x) + 1


def side(y):
    return sqrt_up(S * S - y * y)


def savings(c, d, e, lo, hi, t):
    m = S
    paid = 0
    if d > 0:
        x = lo * d // S
        z = (c * (hi if c < 0 else lo)) // S
        v = t * z + x * S
        if v > t * S:
            delta = (v - t * S) // S
            ratio = m * delta**4 // (up(v, S) * x**3)
            paid = m * ratio // (3 * t)
    if d <= 0 or e <= 0:
        return paid
    h = side(e)
    for i in range(17, 89):
        p = c + d * i // 32
        if p * e <= S * S:
            continue
        q = S - up(i * t, 32)
        if q <= 0:
            break
        k = sqrt_up(S * S + (i * S // 32) ** 2 - p * p)
        v = min(tdiv(S * S + p * e - h * k, 2 * S), 4 * S // 3)
        if v <= S:
            continue
        ratio = 256 * m * q**3 * (v - m) // (81 * v**4)
        paid = max(paid, m * ratio // t)
    return paid


def leaf_probes(rays, other, tau):           # leaf.py:11-15 then leaf.rs:70-81
    t = tau // SUNIT
    out = []
    base = 0
    for (z, x, f, w), (o, r) in zip(rays, other):
        if x >= 0:
            continue
        xs, fs, os_, ww = -x // SUNIT, f // SUNIT, -(-min(f, o) // SUNIT), w
        assert 1 <= xs <= S and t * xs % S == 0
        hh = S - xs
        zz = t * xs // S - hh
        rr = sqrt_up(zz * zz + xs * xs)
        oo = max(os_, up(hh, 4))
        base += ww * (fs - oo)
        out.append((zz, xs, rr, hh, oo, ww))
    return t, base, out


def leaf_cell(t, g, price, base, probes, cell):
    (c, b), (d, y), (e, r), (u, v) = cell
    c = max(c, -r)
    e = max(e, -b)
    if c > b or e > r:
        return None
    wmax = side(min(max(0, c), b))
    y = min(y, wmax)
    if y < d or (d < -wmax and cell[1][1] < -wmax):
        return None
    d = max(d, -wmax)
    low = max(c + e, 0) // 2
    high = up(b + r, 2)
    plus = savings(c, d, e, low, high, t)
    left = max(t, (low * (d + (t * c) // S)) // S)
    right = up(max(high * (y + up(t * b, S) + side(min(max(0, u), v)) + up(t * v, S)), 0), 2 * S)
    shift = g * max(left - right, 0) // left
    lu, lv = side(u), side(v)
    credit = base * 1000
    costs = []
    for (az, ax, ar, ah, ao, aw) in probes:
        p = max(az * c, az * b) + ax * y
        if az * S < u * ar - S:
            q = az * u + ax * lu
        elif az * S > v * ar + S:
            q = az * v + ax * lv
        else:
            q = ar * S
        best = max(up(high * up(max(p, 0), S), S), ao)
        tip = up(high * up(max(p + q, 0), S), 2 * S)
        delta = tip - best
        cost = 1000 * (best - ao)
        if delta > 0:
            cost += 588 * delta
            for weight, tilt in ((68, 40), (83, 70), (125, 150), (136, 400)):
                cost += weight * max(delta - 2 * tilt * ah * shift // (1000 * S), 0)
        costs.append((best, tip, cost))
        credit -= aw * cost
    return (credit + T * price * plus) // (1000 * S), plus, costs


# ------------------------------------------------------------ truth
def Dsave(z, x, t):
    """Exact left-tail saving per unit coefficient of one row (z,x) against the root."""
    N = x - t * (1 - z)
    if x <= 0 or N <= 0:
        return F(0)
    return N**4 / (3 * t * (x + t * z) * x**3)


def norm_exact(row):
    n2 = norm2(row)
    rn, rd = isqrt(n2.numerator), isqrt(n2.denominator)
    assert rn * rn == n2.numerator and rd * rd == n2.denominator
    return F(rn, rd)


def short_chain(R):
    """e -> A -> B -> C on the short side (second coordinate = towards the short side)."""
    e = (F(1), F(0), F(0))
    top = R.choice([1.9, 2.4, 2.8, 3.1])
    a1, a2, a3 = sorted(R.uniform(0.05, top) for _ in range(3))
    rows = [e]
    prev = e
    for th in (a1, a2, a3):
        d = unit_near((cos(th), sin(th), R.uniform(-0.3, 0.3)), R)
        nxt = child(prev, d, random_factor(R))
        if nxt is None:
            return None
        rows.append(nxt)
        prev = nxt
    return rows


def fan(R, tau):
    """Knots on the short half exactly as the readers build them, with random floors."""
    rays, other = [], []
    lowfloor = R.random() < 0.5
    for idx in range(-100, 0):
        x = idx * T // 100
        z = abs(x) - T - tau * x // T
        r = isqrt(z * z + x * x) + 1
        f = R.randint(0, r)
        o = R.randint(0, r)
        if lowfloor:
            f, o = r, R.randint(0, r // 50)
        w = R.randint(0, 10**13)
        rays.append((z, x, f, w))
        other.append((o, r))
    return rays, other


def blended(J, V, h, b):
    """.588 max(J,V) + sum_w w*max(J, V-2a h b) over the SHARE tilts."""
    out = F(588, 1000) * max(J, V)
    for w, a in ((68, 40), (83, 70), (125, 150), (136, 400)):
        out += F(w, 1000) * max(J, V - 2 * F(a, 1000) * h * b)
    return out


def truth(rows, rays, other, tau, K, p):
    """True credit: sum_k w_k (F_k - blended_k) + p*max(D(A),D(B))*T  (exact)."""
    e, A, B, C = rows
    t = F(tau, T)
    r = norm_exact(B)
    YB = B[1] + t * B[0]
    YC = C[1] + t * C[0]
    Ystar = max(t, YB)
    b = K * max(F(0), 1 - YC / Ystar) if YC >= 0 else None
    assert C[0] >= F(-1, 4), 'depth-three axial bound C_z >= -1/4 violated'
    total = F(0)
    per = []
    for (z, x, f, w), (o, rr) in zip(rays, other):
        if x >= 0:
            continue
        W = (F(z, T), F(-x, T), F(0))
        h = 1 - F(-x, T)
        BW, CW = dot(B, W), dot(C, W)
        J = max(F(min(f, o), T), BW, h / 4)
        if b is None:
            assert CW <= h / 4
            bl = J
        else:
            bl = blended(J, CW, h, b)
        per.append((J, CW, bl))
        total += w * (F(f, T) - bl)
    sav = p * max(Dsave(A[0], A[1], t), Dsave(B[0], B[1], t))
    return total + sav * T, sav, per


def params(rows):
    e, A, B, C = rows
    r = norm_exact(B)
    c, d = B[0] / r, B[1] / r
    eta = 2 * r - c
    up_ = scale(1 / r, sub(scale(2, C), B))
    assert norm2(up_) <= 1
    return c, d, eta, up_[0]


def cell_around(R, vals, unit):
    out = []
    for v in vals:
        vT = v * unit
        wdt = R.choice([0, 1, 100, 10**4, unit // 50, unit // 4, 2 * unit])
        a = max(-unit, floor(vT) - R.randint(0, wdt))
        b = min(unit, ceil(vT) + R.randint(0, wdt))
        assert a <= vT <= b
        out.append((a, b))
    return out


# ------------------------------------------------------------ S6 algebra
def check_algebra(R, count):
    for _ in range(count):
        t = F(R.randint(50, 900), 1000)
        V0 = 1 + F(R.randint(1, 3333), 10**4)
        lam = F(R.randint(1, 30), 10)
        q = 1 - t * lam
        if q <= 0:
            continue
        a, b = t * (V0 - 1), t * V0
        ystar = 3 * a * b / (b - 4 * a)
        val = (ystar + a) ** 4 / ((ystar + b) * ystar**3)
        assert val == F(256) * (V0 - 1) / (27 * V0**4)
        for _ in range(5):
            y = F(R.randint(1, 10**5), 10**4)
            assert (y + a) ** 4 / ((y + b) * y**3) >= val
    return True


def run(seed, count):
    R = mkrng(seed)
    print('S6 algebra (D(A) minimiser) exact', check_algebra(R, count))
    stats = dict(short3=0, short3_phys=0, leaf=0, rough=0, yneg=0, dA=0)
    tries = 0
    while stats['short3'] < count:
        tries += 1
        rows = short_chain(R)
        if rows is None:
            continue
        e, A, B, C = rows
        tau = R.randint(100, 700) * T // 1000
        rays, other = fan(R, tau)
        t = tau // UNIT
        refine = R.random() < 0.5
        for gm in (0, R.randint(300, 800)):
            K = F(gm, 1000)
            for price in (6800, 8000):
                p = F(price, 1000)
                tv, sav, per = truth(rows, rays, other, tau, K, p)
                c, d, eta, u = params(rows)
                # short3
                box = cell_around(R, (c, d, eta, u), M)
                res = short3_box(short3_rows(rays, other, tau), (tuple(x for x, _ in box), tuple(y for _, y in box)),
                                 t, gm * 1000, price, refine)
                assert res is not None, 'true cell trimmed'
                val, credit, bills = res
                assert credit <= sav * M, ('positive saving', credit, float(sav))
                if credit > 0:
                    stats['dA'] += 1  # cells with a positive saving credit
                for bill, (J, CW, bl) in zip(bills, per):
                    assert bill >= 1000 * bl * M, ('bill', bill, float(bl))
                assert val <= tv, ('short3 cell', val, float(tv))
                # leaf
                tl, base, probes = leaf_probes(rays, other, tau)
                cellL = cell_around(R, (c, d, eta, u), S)
                resL = leaf_cell(tl, gm * S // 1000, price, base, probes, cellL)
                assert resL is not None, 'true leaf cell trimmed'
                chargeL, plusL, costs = resL
                assert plusL * price <= sav * S * 1000, ('leaf saving', plusL, float(sav))
                assert chargeL <= tv, ('leaf cell', chargeL, float(tv))
                stats['leaf'] += 1
                if gm:
                    stats['short3_phys'] += 1
        if C[1] + F(tau, T) * C[0] < 0:
            stats['yneg'] += 1
        stats['short3'] += 1
        # rough (ordinary mode, full floors): need F >= T|W| at every short knot
        raysF = [(z, x, max(f, isqrt(z * z + x * x) + 1), w) for (z, x, f, w) in rays]
        tv, sav, per = truth(rows, raysF, other, tau, F(0), F(8))
        # rough credits only knots with f>o and only D(B): recompute its target exactly
        tB = F(tau, T)
        tgt = F(0)
        for (z, x, f, w), (o, rr) in zip(raysF, other):
            if x < 0 and f > o:
                W = (F(z, T), F(-x, T), F(0))
                tgt += w * (F(f, T) - max(F(o, T), dot(B, W), dot(C, W)))
        tgt += 8 * Dsave(B[0], B[1], tB) * T
        Bz, Bx = B[0], max(F(0), B[1])
        hit = 0
        for (pp, qq, xlo, xhi, Rb, lower) in rough_boxes(raysF, other, tau, 8000):
            if pp <= Bz * T <= qq and xlo <= Bx * T <= xhi:
                assert norm_exact(B) * T <= Rb
                assert lower <= tgt, ('rough cell', lower, float(tgt))
                hit += 1
        assert hit >= 1, 'rough: no cell contains B'
        stats['rough'] += 1
    stats['tries'] = tries
    return stats


def controls(seed, count):
    """Negative controls: code perturbations that over-credit; the checks must catch them."""
    global charge
    out = {}
    orig = charge

    def bad_charge(price, t, z, x):
        return orig(price, t, z + M // 20, x + M // 20)
    def attempt(name):
        for k in range(1, 7):
            try:
                run(seed + k, count)
            except AssertionError:
                out[name] = 'detected (seed offset %d)' % k
                return
        out[name] = 'NOT DETECTED'
    charge = bad_charge
    attempt('D(B) at shifted coordinates')
    charge = orig
    MUT.add('fee')
    attempt('physical fee tripled')
    MUT.clear()
    return out


if __name__ == '__main__':
    seed = int(sys.argv[1]) if len(sys.argv) > 1 else 2026
    count = int(sys.argv[2]) if len(sys.argv) > 2 else 60
    print('stats', run(seed, count))
    print('negative controls (each must be detected):', controls(seed, max(10, count // 2)))
    print('PASS')
