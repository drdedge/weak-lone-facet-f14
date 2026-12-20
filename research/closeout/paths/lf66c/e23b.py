"""R10 (e23bound.md): independent re-run (or sample) of the four-fifths radius theorem's covers
with our own kernel (tpk.py), WITHOUT the first-pole correction of c22low.md.
Theorem: on both arms 2r/(1+u) > 4/5, r = |q_2|, u = e.q_2/r.
Contrary hypothesis on a marked arm: rho = 2r/(1+u) in [.701754, .80] (prefix bound e17prefix),
u in [.10, .999] (c22low, c17high).  Other arm (c17baseline: normalised radius > 5/6):
  mode 2: second pivot, cosine v in [.10, .93], rho in [.833333, 1], gamma in [-1, 0] (l22right);
  mode 5: v_2 >= .93, third pivot, cosine v in [-1, 1], actual radius p in [0, 1], gamma in [-1,1],
          57 p >= 20(1+v), p <= .93 v + .3676 sqrt(1-v^2) for v < .93, early ball [0, (193/186) e].
Exclusions: axial (some pivot has 3 r G_{7-j}(-u) >= 1), mode-5 radius rules, meridian tests
in either pivot plane with the opposite cut.
usage: python3 -IB e23b.py MODE [--max NODES] [--sample K SEED --depth D] [--rho-hi X]
  --sample: instead of the full cover, draw K random sub-boxes (each side 2^-D of the range,
            uniformly placed) and run the cover on each; reports how many close.
  --only I: with --sample, draw the same K sub-boxes but run only sub-box I (re-runs with a larger budget).
  --rho-hi 0.84: negative control (marked radius range extended above 4/5): the cover must fail.
"""
import sys, time, random
from fractions import Fraction as F
sys.path.insert(0, __file__.rsplit('/', 1)[0])
import tpk

args = sys.argv[1:]
mode = int(args[0])
MAXN = int(args[args.index('--max') + 1]) if '--max' in args else 5000000
RHI = F(args[args.index('--rho-hi') + 1]) if '--rho-hi' in args else F(80, 100)
control = '--rho-hi' in args
S = tpk.S
fan = tpk.Fan(24, 40)
TILTS = [(18, 100), (24, 100), (12, 100), (32, 100), (7, 100), (42, 100), (55, 100)]
stats = {'gap': None}
if mode == 2:
    KAP = S
    box = [(F(10, 100), F(999, 1000)), (F(701754, 10 ** 6), RHI), (F(10, 100), F(93, 100)),
           (F(833333, 10 ** 6), F(1)), (F(-1), F(0))]
elif mode == 5:
    KAP = tpk.hi(F(193, 186))
    box = [(F(10, 100), F(999, 1000)), (F(701754, 10 ** 6), RHI), (F(-1), F(1)),
           (F(0), F(1)), (F(-1), F(1))]
else:
    raise SystemExit('mode 2 or 5')
C93, S93 = F(93, 100), F(3676, 10000)
assert S93 ** 2 > 1 - C93 ** 2


def test(b):
    (u0, u1), (p0, p1), (v0, v1), (q0, q1), (g0, g1) = b
    A = tpk.make_pivot(tpk.lo(u0), tpk.hi(u1), tpk.lo(p0), tpk.hi(p1), 2)
    if mode == 2:
        B = tpk.make_pivot(tpk.lo(v0), tpk.hi(v1), tpk.lo(q0), tpk.hi(q1), 2)
    else:
        if 57 * q1 < 20 * (1 + v0):
            return 'prefix'
        B = tpk.make_pivot_actual(tpk.lo(v0), tpk.hi(v1), tpk.lo(q0), tpk.hi(q1), 3)
        if v1 < C93 and q0 > C93 * v1 + S93 * F(B.arc.shi, S):
            return 'turn'
    if 3 * A.sup(A.arc.up(-S, 0), S) < S and 3 * B.sup(B.arc.up(-S, 0), S) < S:
        return 'axial'
    G0, G1 = max(tpk.lo(g0), -S), min(tpk.hi(g1), S)
    for own, oth, lab in ((A, B, 'plane_marked'), (B, A, 'plane_other')):
        gap = tpk.plane_test(own, oth, G0, G1, KAP, fan, TILTS, cut=True)
        if gap is not None:
            if stats['gap'] is None or gap < stats['gap']:
                stats['gap'] = gap
            return lab
    return None


t0 = time.time()
if '--sample' in args:
    k = args.index('--sample'); K = int(args[k + 1]); seed = int(args[k + 2])
    depth = int(args[args.index('--depth') + 1])
    ONLY = int(args[args.index('--only') + 1]) if '--only' in args else None
    rnd = random.Random(seed)
    closed = 0; tot_nodes = 0; fails = []
    for i in range(K):
        sub = []
        for (l, h) in box:
            w = (h - l) / 2 ** depth
            j = rnd.randrange(2 ** depth)
            sub.append((l + j * w, l + (j + 1) * w))
        if ONLY is not None and i != ONLY:
            continue
        ok, nodes, leaves, bad = tpk.cover(sub, test, [3, 4, 3, 4, 1], MAXN, F(1, 10 ** 7))
        tot_nodes += nodes
        closed += ok
        if not ok:
            fails.append([(float(l), float(h)) for l, h in sub])
        print(' sample', i, 'closed' if ok else 'OPEN', 'nodes', nodes, flush=True)
    print('e23b mode', mode, 'sample', K, 'seed', seed, 'depth', depth, 'closed', closed, 'of', K,
          'nodes', tot_nodes, 'time', round(time.time() - t0, 1))
    for f in fails[:10]:
        print(' open sub-box', f)
    sys.exit(0)
ok, nodes, leaves, bad = tpk.cover(box, test, [3, 4, 3, 4, 1], MAXN, F(1, 10 ** 7),
                                   log=lambda n, s: print('  progress', n, s, round(time.time() - t0), 's', flush=True) if n % 50000 == 0 else None)
print('e23b mode', mode, 'rho_hi', RHI, 'control' if control else 'main', 'PASS' if ok else 'FAIL',
      'nodes', nodes, 'leaves', leaves, 'sum', sum(leaves.values()),
      'min gap', None if stats['gap'] is None else float(F(stats['gap'], S)), 'time', round(time.time() - t0, 1))
if ok:
    assert nodes + 1 == 2 * sum(leaves.values())
else:
    print('unresolved box', [(float(l), float(h)) for l, h in bad])
sys.exit(0 if ok != control else 1)
