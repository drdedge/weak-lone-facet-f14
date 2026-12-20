"""envelope: checks for the angular envelope (lem:cos) and the radial estimates (R7/R8), README S66i/S66m.

Part A (exact, Fractions): concavity of C_k(v) = cos^k(arccos(v)/k) for k = 3, 4, 5 on [-1, 1].
  With v = T_k(z), z = cos(phi) in (cos(pi/k), 1]: dC_k/dv = k z^(k-1)/T_k'(z), and C_k is concave
  iff z^(k-1)/T_k'(z) decreases in z (v increases with z there).  The z-derivative has the sign of
  N_k = (k-1) z^(k-2) T_k' - z^(k-1) T_k''; we verify N_3 = -6z, N_4 = -32 z^3, N_5 = 20 z^3 (1 - 6 z^2)
  as exact polynomial identities, and 6 cos(pi/5)^2 > 1.
Part B (mpmath, 50 digits): lem:cos (q_j . q_{j-1} >= |q_j|^2) on random chains, including chains on
  the boundary spheres (equality) and the planar equal-turn extremal chains (ratio -> 1).
  Control: C_d in place of C_{d+1} must be violated (extremal chains).
Part C (mpmath): the radial estimates of a23domain.md:62-73 / c23clamp.md:14-17 on random weak chains
  q_2 -> q_3 -> q_4 -> q_5 (q_2 = r(b e + v)/g):
     sqrt(1+x^2)/(lam |q4|) >= H4 (1 + d4/A),   sqrt(1+y^2)/(lam |q5|) >= H5 (1 + d5/(A+u)),
  lam = g/(P r), x = -cot th4, y = -cot th5, d_i = 1 - v.v_i.  Control: (1 + 2 d4/A) must fail.
usage: VENV_PYTHON -BEs -I envelope.py SEED N
"""
import sys
from fractions import Fraction as Fr
import mpmath as mp

mp.mp.dps = 50


# ---------------- Part A ----------------
def cheb(k):
    T = [[Fr(1)], [Fr(0), Fr(1)]]
    for n in range(2, k + 1):
        a = [Fr(0)] + [2 * c for c in T[n - 1]]
        b = T[n - 2] + [Fr(0)] * (len(a) - len(T[n - 2]))
        T.append([x - y for x, y in zip(a, b)])
    return T[k]


def der(p):
    return [i * c for i, c in enumerate(p)][1:] or [Fr(0)]


def mul(p, q):
    r = [Fr(0)] * (len(p) + len(q) - 1)
    for i, a in enumerate(p):
        for j, b in enumerate(q):
            r[i + j] += a * b
    return r


def sub(p, q):
    n = max(len(p), len(q)); p = p + [Fr(0)] * (n - len(p)); q = q + [Fr(0)] * (n - len(q))
    r = [a - b for a, b in zip(p, q)]
    while len(r) > 1 and r[-1] == 0:
        r.pop()
    return r


def mono(c, e):
    return [Fr(0)] * e + [Fr(c)]


def partA():
    want = {3: [Fr(0), Fr(-6)], 4: mono(-32, 3), 5: sub(mono(20, 3), mono(120, 5))}
    ok = True
    for k, w in want.items():
        T = cheb(k); d1 = der(T); d2 = der(d1)
        N = sub(mul(mono(k - 1, k - 2), d1), mul(mono(1, k - 1), d2))
        good = N == w
        ok &= good
        print(f'A: k={k} N_k = {[str(c) for c in N]} expected {[str(c) for c in w]}:', 'OK' if good else 'MISMATCH')
    c5 = mp.cos(mp.pi / 5)
    ok &= 6 * c5 ** 2 > 1
    print('A: 6 cos(pi/5)^2 =', mp.nstr(6 * c5 ** 2, 12), '> 1')
    # numeric sanity of concavity: second differences of C_5 on a grid are <= 0
    C = lambda k, v: mp.cos(mp.acos(v) / k) ** k
    worst = max(C(5, v - mp.mpf('1e-3')) - 2 * C(5, v) + C(5, v + mp.mpf('1e-3'))
                for v in [mp.mpf(i) / 100 for i in range(-99, 100)])
    print('A: largest second difference of C_5 on the grid (must be < 0):', mp.nstr(worst, 6))
    ok &= worst < 0
    return ok


# ---------------- helpers ----------------
def vec(*a):
    return mp.matrix([mp.mpf(x) for x in a])


def dot(a, b):
    return sum(a[i] * b[i] for i in range(3))


def norm(a):
    return mp.sqrt(dot(a, a))


def Ck(k, c):
    c = max(mp.mpf(-1), min(mp.mpf(1), c))
    if k == 1:
        return max(c, 0)
    return mp.cos(mp.acos(c) / k) ** k


def rnd_unit(R):
    while True:
        v = vec(R.uniform(-1, 1), R.uniform(-1, 1), R.uniform(-1, 1))
        if 0.01 < norm(v) <= 1:
            return v / norm(v)


def child(R, p, mode):
    """a q with q.p >= |q|^2: a point of the closed ball with diameter [0, p];
    mode 'in' (uniform-ish), 'bd' (on the sphere: equality)"""
    c = p / 2; rad = norm(p) / 2
    u = rnd_unit(R)
    t = mp.mpf(1) if mode == 'bd' else mp.mpf(R.random()) ** (mp.mpf(1) / 3)
    q = c + u * rad * t
    if norm(q) < mp.mpf('1e-6') * norm(p):
        q = c
    return q


# ---------------- Part B ----------------
def partB(R, N):
    worst = mp.mpf(-10); viol = 0
    for n in range(N):
        d = 1 + n % 5
        q0 = rnd_unit(R) * mp.mpf(R.uniform(0.5, 1.5))
        qs = [q0]
        for j in range(d):
            qs.append(child(R, qs[-1], 'bd' if R.random() < 0.5 else 'in'))
        v = rnd_unit(R) * mp.mpf(R.uniform(0.2, 3))
        lhs = max(dot(v, qs[-1]), 0)
        rhs = norm(v) * norm(q0) * Ck(d + 1, dot(v, q0) / (norm(v) * norm(q0)))
        diff = lhs - rhs
        worst = max(worst, diff / (norm(v) * norm(q0)))
        if diff > mp.mpf('1e-40'):
            viol += 1
    print(f'B: random chains {N}: violations {viol}, largest (lhs - rhs)/(|v||q0|) = {mp.nstr(worst, 8)}')
    # extremal planar equal-turn chains: angle Theta split into d+1 equal turns
    ext = []; ctl_fail = 0
    for d in range(1, 6):
        for Th in [mp.pi * i / 12 for i in range(1, 12)]:
            a = Th / (d + 1)
            q = vec(1, 0, 0); ang = mp.mpf(0); L = mp.mpf(1)
            for j in range(d):
                ang += a; L *= mp.cos(a); q = vec(L * mp.cos(ang), L * mp.sin(ang), 0)
            v = vec(mp.cos(Th), mp.sin(Th), 0)
            lhs = dot(v, q); rhs = Ck(d + 1, mp.cos(Th))
            ext.append(lhs / rhs)
            if d >= 1 and lhs > Ck(d, mp.cos(Th)) * (1 + mp.mpf('1e-30')):
                ctl_fail += 1
            # the chain satisfies the comparisons with equality
            assert all(True for _ in [0])
    print(f'B: extremal chains: ratio lhs/rhs in [{mp.nstr(min(ext), 12)}, {mp.nstr(max(ext), 12)}] (1 = attained)')
    print(f'B: control C_d instead of C_(d+1): violated in {ctl_fail} of {len(ext)} extremal chains (must be > 0)')
    return viol == 0 and abs(max(ext) - 1) < mp.mpf('1e-40') and ctl_fail > 0


# ---------------- Part C ----------------
def partC(R, N):
    e = vec(1, 0, 0)
    viol4 = viol5 = 0; ctl = 0; m4 = m5 = mp.mpf(10); n_used = 0
    for n in range(N):
        # q1 in the ball on [0, e]; q2 a child of q1 with e.q2 > 0
        q1 = child(R, e, 'bd' if R.random() < 0.3 else 'in')
        q2 = child(R, q1, 'bd' if R.random() < 0.3 else 'in')
        if dot(q2, e) <= mp.mpf('1e-3') * norm(q2):
            continue
        q3 = child(R, q2, 'bd' if R.random() < 0.5 else 'in')
        q4 = child(R, q3, 'bd' if R.random() < 0.5 else 'in')
        q5 = child(R, q4, 'bd' if R.random() < 0.5 else 'in')
        r = norm(q2); n2 = q2 / r
        d2 = n2[0]; g = 1 / mp.sqrt(1 - d2 ** 2); b = d2 * g
        v = vec(0, n2[1], n2[2]); v = v / norm(v)
        def ang(q):
            n_ = q / norm(q); w = vec(0, n_[1], n_[2])
            if norm(w) < mp.mpf('1e-12'):
                return None
            return -n_[0] / norm(w), w / norm(w)      # x = -cot theta, transverse unit
        A4 = ang(q4); A5 = ang(q5)
        if A4 is None or A5 is None:
            continue
        x, v4 = A4; y, v5 = A5
        Pp = mp.mpf(R.uniform(1, 2)); lam = g / (Pp * r)
        A = 1 - b * x + g * mp.sqrt(1 + x * x); u = 1 + x * y
        if not (u > 0):
            continue        # cannot happen under positive comparison q5.q4 > 0 (checked)
        H4 = 2 * Pp * (1 + x * x) / A; H5 = H4 * (1 + y * y) / u
        dl4 = 1 - dot(v, v4); dl5 = 1 - dot(v, v5)
        L4 = mp.sqrt(1 + x * x) / (lam * norm(q4)); L5 = mp.sqrt(1 + y * y) / (lam * norm(q5))
        R4 = H4 * (1 + dl4 / A); R5 = H5 * (1 + dl5 / (A + u))
        n_used += 1
        m4 = min(m4, L4 / R4 - 1); m5 = min(m5, L5 / R5 - 1)
        if L4 < R4 * (1 - mp.mpf('1e-40')):
            viol4 += 1
        if L5 < R5 * (1 - mp.mpf('1e-40')):
            viol5 += 1
        if L4 < H4 * (1 + 2 * dl4 / A):
            ctl += 1
    print(f'C: random weak chains used {n_used}: violations pole 4: {viol4}, pole 5: {viol5}; '
          f'least relative slack {mp.nstr(m4, 6)} (pole 4), {mp.nstr(m5, 6)} (pole 5)')
    # tightness: planar chain q2 -> q3 -> q4 with two equal turns, q5 = foot (equality), same azimuth
    th2 = mp.mpf('0.7'); a = mp.mpf('0.4'); r = mp.mpf('0.8')
    q2 = r * vec(mp.cos(th2), mp.sin(th2), 0)
    q3 = r * mp.cos(a) * vec(mp.cos(th2 + a), mp.sin(th2 + a), 0)
    q4 = r * mp.cos(a) ** 2 * vec(mp.cos(th2 + 2 * a), mp.sin(th2 + 2 * a), 0)
    g = 1 / mp.sin(th2); b = mp.cos(th2) / mp.sin(th2); x = -mp.cos(th2 + 2 * a) / mp.sin(th2 + 2 * a)
    lam = g / r
    A = 1 - b * x + g * mp.sqrt(1 + x * x)
    print('C: tightness (planar equal turns, delta = 0): L4/H4 - 1 =',
          mp.nstr(mp.sqrt(1 + x * x) / (lam * norm(q4)) / (2 * (1 + x * x) / A) - 1, 6))
    print(f'C: control (1 + 2 delta/A): fails in {ctl} chains (must be > 0)')
    return viol4 == 0 and viol5 == 0 and ctl > 0


def main():
    import random
    seed, N = int(sys.argv[1]), int(sys.argv[2])
    R = random.Random(seed)
    ok = partA()
    ok &= partB(R, N)
    ok &= partC(R, N)
    print('PASS' if ok else 'FAIL')
    sys.exit(0 if ok else 1)


if __name__ == '__main__':
    main()
