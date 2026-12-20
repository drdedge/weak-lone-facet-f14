"""lf66d float sampler for the fifth-direction support bound (tpk5, README C6).
Random chains q_j, ..., q_6 with q_{i+1}.q_i >= |q_{i+1}|^2 (q_{i+1} in the ball of diameter
[0, q_i], biased to its surface); pivot q_j = r n_j.  Random rays P with |P| <= E_up (E_up >= |P|)
and n_j.P <= x_up.  Checks  max_i q_i.P <= tpk5.ref_sup(...)  for every a-interval containing
a = cos(delta_5/k).  usage: python3 -IB fifthcheck.py N SEED [--k K] [--m M] [--bad a0|noG]"""
import sys, math, random
from fractions import Fraction as F
sys.path.insert(0, __file__.rsplit('/', 1)[0])
import tpk, tpk5
S = tpk.S
a = sys.argv[1:]
N, seed = int(a[0]), int(a[1])
k = int(a[a.index('--k') + 1]) if '--k' in a else 1
m = int(a[a.index('--m') + 1]) if '--m' in a else 12
bad = a[a.index('--bad') + 1] if '--bad' in a else None
fif = tpk5.Fifth(k, m, bad)
rnd = random.Random(seed)


def rdir():
    while True:
        v = [rnd.gauss(0, 1) for _ in range(3)]
        n = math.sqrt(sum(x * x for x in v))
        if n > 1e-9:
            return [x / n for x in v]


def dot(u, v):
    return sum(x * y for x, y in zip(u, v))


class P:
    pass


viol = 0; worst = -1e9; tested = 0
for t in range(N):
    r = rnd.uniform(0.05, 1)
    nj = rdir()
    q = [[r * x for x in nj]]
    for i in range(k + 1):                       # q_{j+1} .. q_6  (k + 1 further poles)
        c = q[-1]; R = math.sqrt(dot(c, c)) / 2
        u = rdir(); rad = R * rnd.random() ** 0.15
        q.append([c[l] / 2 + rad * u[l] for l in range(3)])
    q5 = q[k]
    n5 = math.sqrt(dot(q5, q5))
    if n5 < 1e-12:
        continue
    d5 = math.acos(max(-1, min(1, dot(nj, q5) / n5)))
    av = math.cos(d5 / k)
    lo_, hi_ = tpk5.A_RANGE[k]
    piv = P(); piv.rlo = piv.rhi = int(r * S) + 1
    for _ in range(4):
        V = rdir()
        if rnd.random() < 0.5:                    # concentrate near n_j and near n5
            base = nj if rnd.random() < 0.5 else [x / n5 for x in q5]
            V = [base[l] + rnd.uniform(0, 0.7) * V[l] for l in range(3)]
        L = math.sqrt(dot(V, V)) * rnd.uniform(0.3, 2)
        V = [x / math.sqrt(dot(V, V)) * L for x in V]
        act = max(dot(qq, V) for qq in q)
        Eup = int(L * rnd.uniform(1, 1.3) * S) + 2
        xup = int(dot(nj, V) * S) + 2
        for I in range(m):
            a0 = float(lo_ + (hi_ - lo_) * F(I, m)); a1 = float(lo_ + (hi_ - lo_) * F(I + 1, m))
            if a0 - 1e-12 <= av <= a1 + 1e-12:
                b = tpk5.ref_sup(piv, fif, xup, Eup, I) / S
                tested += 1
                worst = max(worst, act - b)
                if act > b + 1e-9:
                    viol += 1
print('fifthcheck k', k, 'm', m, 'bad', bad, 'N', N, 'seed', seed, 'tests', tested,
      'violations', viol, 'max(actual - bound)', worst)
