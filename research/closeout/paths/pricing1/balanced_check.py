"""Independent exact check of the BALANCED tilt coefficients at R >= 6.80.

Written from the proofs in README.md section 3, without importing or copying
the pinned readers (turns/balance.py, turns/blend.py, lifting/balance.py).

Part A (BALANCE constants, exact Fractions).
  For R >= 6.80 let B >= R^(-1/3).  With E = (4B^2+4B-3)/3, S = (2B-1)(1+B)^2,
  T = (1+B)^3/(3B), J = S/(3B^2(1-E^2)) check
    A := 2.53 >= 4B + 18 B^3 J,  A <= 3+2B (so A <= N),
    E <= .076,  (2B-1)A/(4B(1+B)) <= .044,
    (1-E^2)^2/(4T) (A/(3(1+E)) + 7/(6(1+E)^2)) >= .19,
  which give e <= .076 - .032 r - .19 d (README 3.4).

Part B (simplex prices).  For each sign sigma and every admissible
(b, d, q, e) check
    sum_i lam_i q_i F(b, q_i d) <= C(b) P_sigma(q)
or that the cell is infeasible (d P_sigma > S(b)).  Here
    F(b,s) = ((b-s)^-3 - b^-3)/s,  C(b) = (8 - b^-3)/S(b),
    P_sigma = p_sigma sum_i (q_i - q_{i-1}) K(D_{i-1}, D_i),
    K(y,z) = b^2 (2 + (y+z)/(y^2 z^2)),  D_i <= b + k_sigma t_i - q_i d,
q ranges over the convex hull of v^(j)_i = min(1, t_i/t_j).
Plus sign: p = (1-e)/2, k = 1+e, e <= E(b) and e <= .076-.032 r0-.19 d0.
Minus sign: p >= 1/2 and k t_i <= t_i.

All arithmetic is integer fixed point with explicit outward rounding
(scale 2^64), except the simplex coordinates, which are exact integers at
scale lcm(t)*2^56.  Run: python3 -IBS balanced_check.py
"""
from fractions import Fraction as Fr
import sys, time

# ---------------- Part A ----------------
def part_a():
    B = Fr(52784, 100000)
    assert Fr(68, 10) * B**3 >= 1          # B >= 6.8^(-1/3)
    E = (4*B*B + 4*B - 3) / 3
    S = (2*B - 1) * (1 + B)**2
    T = (1 + B)**3 / (3*B)
    J = S / (3*B*B*(1 - E*E))
    A = Fr(253, 100)
    lhsA = 4*B + 18*B**3*J
    assert lhsA <= A <= 3 + 2*B
    assert E <= Fr(76, 1000)
    V = (2*B - 1)*A/(4*B*(1 + B))
    assert V <= Fr(44, 1000)
    Dc = (1 - E*E)**2/(4*T)*(A/(3*(1 + E)) + Fr(7, 6)/(1 + E)**2)
    assert Dc >= Fr(19, 100)
    # fixed point of the imbalance bound: (1+E) 3E/(4B(1+B)) == E identically
    b = Fr(52784, 100000)
    Eb = (4*b*b + 4*b - 3)/3
    assert (1 + Eb)*3*Eb/(4*b*(1 + b)) == Eb
    print('PartA B=.52784 E=%.6f 4B+18B^3J=%.6f V=%.6f dcoef=%.6f  OK'
          % (float(E), float(lhsA), float(V), float(Dc)))

# ---------------- fixed point helpers ----------------
SC = 1 << 64
def fdn(a, b): return a // b            # floor(a/b), b>0
def fup(a, b): return -((-a) // b)
def mdn(a, b): return (a*b) // SC        # product of two scaled numbers, rounded down
def mup(a, b): return -((-(a*b)) // SC)
def ddn(a, b): return (a*SC) // b        # quotient of two scaled numbers
def dup(a, b): return -((-(a*SC)) // b)

TS = [40, 70, 150, 400]
LAM = [67, 81, 122, 134]
n = 4
QS = 1
for t in TS:
    from math import gcd
    QS = QS*t//gcd(QS, t)
QS <<= 56                                  # q scale; q_i = Q / QS

def tq(i):  # t_i in SC scale, upper and lower
    return fup(TS[i]*SC, 1000), fdn(TS[i]*SC, 1000)

def S_up(b):  # (2b-1)(1+b)^2 upward, b>=1/2
    x = 2*b - SC
    y = SC + b
    return mup(mup(x, y), y)

def C_dn(b):  # (4b^2+2b+1)/(b^3 (1+b)^2) downward
    num = mdn(4*b, b) + 2*b + SC
    den = mup(mup(mup(b, b), b), mup(SC + b, SC + b))
    return ddn(num, den)

def E_up(b):
    return fup(4*mup(b, b) + 4*b - 3*SC, 3)

def F_up(b, s):  # (3b^2-3bs+s^2)/(b^3 (b-s)^3), b lower, s upper, 0<=s<b
    assert 0 <= s < b
    num = 3*mup(b, b) - 3*mdn(b, s) + mup(s, s)
    w = b - s
    den = mdn(mdn(mdn(b, b), b), mdn(mdn(w, w), w))
    assert den > 0
    return dup(num, den)

def K_dn(b0, y, z):  # b0^2 (2 + (y+z)/(y^2 z^2)), y,z upper bounds
    yz2 = mup(mup(y, y), mup(z, z))
    frac = ddn(y + z, yz2)
    return mdn(mdn(b0, b0), 2*SC + frac)

def cube_root_inv_up(num, den):
    # smallest B (scale SC) with B^3 * num/den >= 1, i.e. an upper bound on (den/num)^(1/3)
    lo, hi = SC//2, SC
    while hi - lo > 1:
        mid = (lo + hi)//2
        if mid**3 * num >= den * SC**3: hi = mid
        else: lo = mid
    return hi

def run(sign, Bup, dmax, verbose=True, limit=10**7):
    t_up = [tq(i)[0] for i in range(n)]
    lam = LAM
    verts0 = tuple(tuple(min(QS, QS*TS[i]//TS[j]) for i in range(n)) for j in range(n))
    for v in verts0: assert v[-1] == QS
    stack = [(SC//2, Bup, 0, dmax, verts0, 0)]
    nodes = cut = done = 0
    maxdepth = 0
    while stack:
        b0, b1, d0, d1, V, depth = stack.pop()
        nodes += 1
        assert nodes <= limit, 'node limit'
        maxdepth = max(maxdepth, depth)
        assert depth < 400
        qmin = [min(v[i] for v in V) for i in range(n)]
        e = E_up(b1) if sign > 0 else 0
        assert e < SC
        Sb = S_up(b1)
        reps = 4 if sign > 0 else 1
        for rep in range(reps):
            p = fdn(SC - e, 2) if sign > 0 else SC//2
            Ds = [b1]
            for i in range(n):
                kt = mup(SC + e, t_up[i]) if sign > 0 else t_up[i]
                Di = b1 + kt - fdn(qmin[i]*d0, QS)
                assert Di > 0
                Ds.append(Di)
            Ks = [K_dn(b0, Ds[i], Ds[i+1]) for i in range(n)]
            def Plo(v):
                tot = 0
                prev = 0
                for i in range(n):
                    inc = v[i] - prev
                    assert inc >= 0
                    tot += inc*Ks[i]
                    prev = v[i]
                return mdn(p, fdn(tot, QS))
            Ps = [Plo(v) for v in V]
            Pmin = min(Ps)
            if sign > 0:
                r0 = ddn(mdn(d0, Pmin), Sb) if Sb > 0 else 0
                bound = fup(76*SC - 32*r0 - 190*d0, 1000)
                e = max(0, min(e, bound))
        if mdn(d0, Pmin) > Sb:
            cut += 1
            continue
        Cb = C_dn(b1)
        ok = True
        for v, Pv in zip(V, Ps):
            lhs = 0
            for i in range(n):
                s = fup(v[i]*d1, QS)
                lhs += lam[i]*mup(fup(v[i]*SC, QS), F_up(b0, s))
            # lhs/1000 <= C * P
            if lhs > 1000*mdn(Cb, Pv):
                ok = False
                break
        if ok:
            done += 1
            continue
        # split
        edge = max((max(abs(x - y) for x, y in zip(V[a], V[c])), a, c)
                   for a in range(n) for c in range(a))
        wq = edge[0]*d1//QS
        cand = [(10*(b1 - b0), 0), (d1 - d0, 1), (wq, 2)]
        w, kind = max(cand)
        assert w > 16, ('stuck', sign, b0, b1, d0, d1, V)
        if kind == 0:
            m = (b0 + b1)//2
            stack += [(b0, m, d0, d1, V, depth+1), (m, b1, d0, d1, V, depth+1)]
        elif kind == 1:
            m = (d0 + d1)//2
            stack += [(b0, b1, d0, m, V, depth+1), (b0, b1, m, d1, V, depth+1)]
        else:
            _, a, c = edge
            assert all((x + y) % 2 == 0 for x, y in zip(V[a], V[c]))
            mid = tuple((x + y)//2 for x, y in zip(V[a], V[c]))
            stack.append((b0, b1, d0, d1, V[:a] + (mid,) + V[a+1:], depth+1))
            stack.append((b0, b1, d0, d1, V[:c] + (mid,) + V[c+1:], depth+1))
    if verbose:
        print('PartB sign %+d nodes %d infeasible %d priced %d maxdepth %d PASS'
              % (sign, nodes, cut, done, maxdepth), flush=True)
    return nodes

def setup():
    Bup = cube_root_inv_up(68, 10)       # B^3 * 6.8 >= 1
    assert Bup < SC*53//100
    E = E_up(Bup)
    A = Bup + mup(SC + E, tq(3)[0])      # A >= max D_i
    A3 = mup(mup(A, A), A)
    # d <= S(B) / ((1-E) B^2 (1 + A^-3)) ; B^2 lower bound uses b>=1/2 monotonicity of S/b^2
    num = S_up(Bup)
    den = mdn(mdn(SC - E, mdn(Bup, Bup)), SC + ddn(SC, A3))
    dmax = dup(num, den)
    assert dmax < SC//2
    return Bup, dmax

def part_b():
    Bup, dmax = setup()
    print('PartB Bup=%.9f dmax=%.6f' % (Bup/SC, dmax/SC), flush=True)
    t0 = time.time()
    run(-1, Bup, dmax)
    run(+1, Bup, dmax)
    print('PartB time %.0f s' % (time.time() - t0))

def negative_control():
    # raising the last coefficient far above the table must fail (the checker is not vacuous)
    global LAM
    old = LAM
    LAM = [67, 81, 122, 200]
    Bup, dmax = setup()
    try:
        run(-1, Bup, dmax, verbose=False, limit=20000)
    except AssertionError as ex:
        print('negative control (last coefficient .200) fails as required:', str(ex)[:40])
    else:
        raise SystemExit('negative control unexpectedly passed')
    finally:
        LAM = old

if __name__ == '__main__':
    part_a()
    part_b()
    negative_control()
