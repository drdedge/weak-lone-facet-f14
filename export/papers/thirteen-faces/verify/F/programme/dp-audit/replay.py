"""Second integer reader for the 5+6 and 4+7 central angular walks."""
import os
import sys
from fractions import Fraction as F
from functools import cache
from math import isqrt

S = 10**12
N = 80
FIVE = ((350, 112, 32, 9), (440, 160, 56, 33))
FOUR = ((350, 96, 32, 12), (485, 160, 56, 27))
SEVEN = ((250, 120, 44, 5), (290, 132, 48, 10), (370, 180, 64, 33))


def need(ok, *msg):
    if not ok:
        raise ArithmeticError(msg)


def upper(n, d):
    return -(-n//d)


def root(x):
    return 1+isqrt(x)


def unit(i, j):
    """Homogeneous cosine/sine at twice arctan(i/j)."""
    return j*j-i*i, 2*i*j, j*j+i*i


def rotate(U, V):
    a, b, c = U
    p, q, r = V
    return a*p-b*q, a*q+b*p, c*r


@cache
def directions(m):
    angles = [unit(i, m) for i in range(m+1)]
    angles += [(-a, b, c) for a, b, c in reversed(angles[:-1])]
    for (a, b, c), (x, y, z) in zip(angles, angles[1:]):
        need(a*y > b*x and a*a+b*b == c*c and x*x+y*y == z*z, "angular mesh")
    return angles


def trial(short):
    turns = ((-250,)*5, (220,)*6) if short == 5 else (
        (-225, -330, -249, -252), (212, 250, 190, 190, 190, 195, 210))
    for seq in turns:
        z, x, d = 1, 0, 1
        for t in seq:
            a, b, c = unit(t, 1000)
            z, x, d = (z*a-x*b)*a, (x*a+z*b)*a, d*c*c
            yield z, x, d


def fan(short):
    """Section tangent intercepts, support weights and free two-step floors."""
    refs = list(trial(short))
    tilt, ratio, floor0, slope, limit = ((15, 825, 435, 0, 250) if short == 5
                                        else (115, 790, 430, -40, 175))
    def value(z, x):
        return max((a*z+b*x)//d for a, b, d in refs)

    pts = []
    weights = [0]*(2*N+1)
    constant = 0
    for i in range(-N, N+1):
        x = i*S//N
        h = S-abs(x)
        z = -h-tilt*x//1000
        need(z*1000 == -h*1000-tilt*x and x*N == i*S and z%1000 == 0, "fan")
        # Global ceiling on the shear is 1/4. The depth-two pole bound
        # equals (3*r*c + z)/4, c the upper triple-angle root.
        norm = root(z*z+x*x+(z*limit//1000)**2)
        lo, hi = S//2, S
        while hi-lo > 1:
            h0 = (lo+hi)//2
            if (4*h0*h0-3*S*S)*h0*norm < z*S**3:
                lo = h0
            else:
                hi = h0
        floor = max(upper(3*norm*hi+z*S, 4*S), ratio*value(z, x)//1000,
                    (floor0*h+slope*x)//1000)
        need(floor > 0, "floor")
        if pts:
            a, b, e, _, _ = pts[-1]
            C = value(z+a, x+b)//2
            need(C > 0, "midpoint")
            h2 = e*e+e*h+h*h
            constant += (5*h2*S**3)//(3*N*C**4)
            for j, v in [(i+N-1, e), (i+N, h)]:
                weights[j] += upper((h2+v*(e+h+v))*S**4, 3*N*C**5)
        pts.append((z, x, h, floor, root(z*z+x*x+(z//4)**2)))
    base = constant-sum(upper(w*pt[3], S) for w, pt in zip(weights, pts))
    return base, [(*pt, w) for pt, w in zip(pts, weights)]


@cache
def moves(m, a, j):
    # Enumerate exactly acute destination nodes. Child index v/d is fractional.
    x, y, z = directions(m)[a]
    data = []
    for b in range(a+1, 2*m+1):
        c, s, r = directions(m)[b]
        v = j*(x*c+y*s)
        if v <= 0:
            break
        d = z*r
        q, f = divmod(v, d)
        data.append((b, q, f, d))
    return data


def walk(probes, m, K, R, H, end):
    # Scale H equal radius intervals to radius R. R is rational R[0]/R[1].
    grid = directions(m)
    p, q = R
    start = min(b*H*q//(p*root(x*x+y*y)) for x, y, b, w in probes)
    costs = [[] for _ in grid]
    for x, y, b, w in probes:
        need(y > 0 and w > 0, "probe sign")
        # A probe at angle gamma is charged at a iff a <= gamma < next.
        last = max(j for j, (u, v, d) in enumerate(grid) if u*y >= v*x)
        need(last >= end, "probe before last start")
        for a in range(last+1):
            c, s, d = grid[a]
            num = p*(c*x+s*y)
            den = d*H*q
            if num*H > b*den:
                costs[a].append((last, num*w, b*den*w, den*S))
    for events in costs:
        events.sort(reverse=True)

    @cache
    def losses(a, i):
        # For each next step accumulate the lost portion of the stop value.
        return [(j, upper(i*t-f, d)) for j, t, f, d in costs[a] if i*t > f]

    @cache
    def value(a, i, k):
        if i <= start:
            return 0
        pieces = losses(a, i)
        total = sum(t for _, t in pieces)
        if k == 0:
            return total
        best = lost = t = 0
        for b, j, f, den in reversed(moves(m, a, i)):
            if j < start or (j == start and f == 0):
                continue
            while t < len(pieces) and pieces[t][0] >= b:
                lost += pieces[t][1]
                t += 1
            low = value(b, j, k-1)
            if f:
                high = value(b, j+1, k-1)
                low = upper(low*(den-f)+high*f, den)
            if low-lost > best:
                best = low-lost
        return total+best

    results = [[value(a, i, K) for i in range(H+1)] for a in range(end+1)]
    value.cache_clear()
    losses.cache_clear()
    return results


def projected(z, x, d, angle, q):
    c, s, r = angle
    a, b, h = q
    return z*c*h+s*(a*x+b*(z*d//1000)), r*h


def endpoint(data, sign, band, j, short, nd):
    """Build the negative table and all three positive witnesses at a q endpoint."""
    A, m, H, end = band
    W = unit(A, 1000)
    R = (W[0]+W[2], 2*W[2])
    k = short-2 if sign < 0 else 9-short
    q = unit(j, 100)
    d = 12*j
    probes = []
    err = 0
    for z, x, h, floor, top, weight in data:
        aa, bb = projected(z, x*sign, d, W, q)
        r2 = z*z+x*x+(z*d//1000)**2
        rad = r2*bb*bb-aa*aa
        need(rad > 0, "zero angle")
        # Increase the axial projection by three units and compute the
        # second coordinate at a slightly enlarged norm.
        a = upper(aa, bb)+3
        r = root(r2)
        need(abs(a) < r, "axis")
        b = root(r*r-a*a)
        need(a*bb-aa >= 3*bb and r2 <= a*a+b*b <= (r+1)**2, "probe enlargement")
        probes.append((a, b, floor, weight))
        # h_theta <= 2/m, h_delta and h_q <= 1/50.
        err += upper(weight*((r+1)*((4*k+5)*10000+m*m)
                            + (top+2*abs(z))*2*m*m), 40000*m*m*S)
    table = walk(probes, m, k, R, H, end)
    angles = [rotate(W, a) for a in directions(m)[:end+1]]
    out = []
    for idx, direction in enumerate(angles):
        c, s, r = direction
        need(0 < c < r and 0 < s < r, "inclination quadrant")
        pts = []
        for l in range(N+1):
            z, x, _, _, top, _ = data[N-sign*l]
            aa, bb = projected(-z, -x*sign, d, direction, q)
            need(aa > 0, "positive projection")
            r2 = z*z+x*x+(z*d//1000)**2
            v = root(r2*bb*bb-aa*aa)
            w = root(r2)
            shear = upper(top+2*abs(z), 20000)
            anch = shear+upper(w*(50000+m*m), 40000*m*m)
            par = upper(shear, 2)+upper(w*(10000+m*m), 40000*m*m)
            pts.append((-z, aa, bb, v, anch, par))
        samples = []
        for delta in range(nd+1):
            u, v, g = unit(delta, 100)
            n, h = c*g+r*u, 2*g*r
            j0, frac = divmod(n*H*R[1], h*R[0])
            den = h*R[0]
            row = table[idx]
            need(j0 < H or (j0 == H and frac == 0), "radius")
            cost = row[j0] if not frac else upper((den-frac)*row[j0]+frac*row[j0+1], den)
            forms = []
            for l, (z, a, b, y, anch, par) in enumerate(pts):
                witnesses = (z, n*a//(h*b)-anch, (z*g*b+a*u-y*v)//(2*g*b)-par)
                if l:
                    p0, p1 = N+1-l, N-l
                    bounds = []
                    for x1, x2 in zip(prev, witnesses):
                        if x1 > 0 and x2 > 0:
                            a1, a2 = p0*x2, p1*x1
                            bounds.append(upper(8*S**5*(a1*a1+a1*a2+a2*a2), 3*(N*x1*x2)**3))
                        else:
                            bounds.append(None)
                    forms.append(bounds)
                prev = witnesses
            samples.append((cost+err, forms))
        out.append(samples)
    return out


def joined(first, second):
    """Minimize the common witness choice interval by interval, then check all corners."""
    worst = 0
    need(len(first) == len(second), "inclination rows")
    for i in range(len(first)-1):
        for j in range(len(first[i])-1):
            cells = [tab[a][b] for tab in (first, second) for a in (i, i+1) for b in (j, j+1)]
            vals = [v for v, _ in cells]
            for rows in zip(*(t for _, t in cells), strict=True):
                options = [c for c in zip(*rows, strict=True) if None not in c]
                need(options, "no positive witness")
                picked = min(options, key=sum)
                for t in range(8):
                    vals[t] += picked[t]
            worst = max(worst, max(vals))
    return worst


def replay(short):
    need(sys.version_info[:2] == (3, 12), "Python 3.12")
    need(all(os.getenv(k+"_NUM_THREADS") == "1" for k in ("OPENBLAS", "OMP", "MKL")),
         "thread settings")
    # Check all endpoints in the original half-angle chart as exact fractions.
    left, right = (FIVE, FIVE) if short == 5 else (FOUR, SEVEN)
    nd, nq, limit, delta, azimuth = ((19, 10, 250, 3100, 1600) if short == 5
                                      else (18, 13, 175, 2900, 2100))
    for bands, lo, hi in [(left, 5750, 11500), (right, 5750, 11500) if short == 5
                           else (right, 4096, 9600)]:
        prior = F(lo, 16384)
        for A, m, H, end in bands:
            a = F(A, 1000)
            b = (a+F(end, m))/(1-a*F(end, m))
            need(0 < a <= prior <= b < 1, "angle gap")
            prior = b
            print("inclination", a, b)
        need(prior >= F(hi, 16384), "inclination endpoint")
    need(F(nd, 100) >= F(delta, 16384) and F(nq, 100) >= F(azimuth, 16384), "chart")
    need(12*nq <= limit and F(12, 1000) < F(2, 100)/(1+F(nq, 100)**2), "shear")
    budget, data = fan(short)
    print("arms", short, 11-short, "scale", S, "balance", budget, flush=True)
    margins = []
    for j in range(nq+1):
        tabs = [endpoint(data, sign, band, j, short, nd)
                for sign, bands in [(-1, left), (1, right)] for band in bands]
        if j:
            costs = [joined(a, b) for a, b in zip(prev, tabs, strict=True)]
            margin = budget-max(costs[:len(left)])-max(costs[len(left):])
            need(margin > 0, "slice", j, margin)
            print("q", j-1, j, "costs", *costs, "surplus", margin, flush=True)
            margins.append(margin)
        prev = tabs
    need(len(margins) == nq, "coverage")
    print("PASS slices", nq, "minimum", min(margins))


if __name__ == "__main__":
    need(sys.argv[1:] in (["5"], ["4"]), "pass short arm length 5 or 4")
    replay(int(sys.argv[1]))
