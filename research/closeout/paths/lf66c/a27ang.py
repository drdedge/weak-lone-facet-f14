"""Item 3: independent check of a27angle.md (the s >= .50 part after re-pivoting).

Lemma (a27angle.md:5-18): if at least one arm takes its third pole as pivot, the two pivots'
transverse unit directions satisfy gamma = a.b < -1/2.  To exclude: -1/2 <= gamma <= 1 on the box
   arm A (depth 3): cos d in [-.021, .80],  r/G_3(d) in [.8, 1];
   arm B, depth 2 (case 32): cos in [.09, .82], r/G_2 in [.8, 1];  depth 3 (case 33) as arm A.
Inputs taken as proved elsewhere: r/G_2 > .8 (e23bound), r/G_3 > .8 (e25third), the cosine ranges
from the case tree, early poles in the ball of diameter [0, 1.12 e] (README derivation).
Our tests: the volume test and the two meridian tests (README 'Kernel'), with our own fan
(N = 30), cube (Z = 3 or 4), tilts, rounding and bisection.  No archive code is used.
usage: python3 -IB a27ang.py CASE(32|33) [--Z 3] [--N 30] [--perturb] [--glo G] [--max NODES]
  --perturb : robustness run, radius ranges widened down to r/G >= .70 (outside the hypotheses);
              reported, not a pass/fail control (it still closes).
  --glo G   : negative control, start the gamma range at G (e.g. -1: antipodal transverse
              directions, where centred bodies exist); the cover must then fail.
"""
import sys, time
from fractions import Fraction as F
sys.path.insert(0, __file__.rsplit('/', 1)[0])
import tpk

args = sys.argv[1:]
case = int(args[0])
Z = int(args[args.index('--Z') + 1]) if '--Z' in args else 3
NF = int(args[args.index('--N') + 1]) if '--N' in args else 30
MAXN = int(args[args.index('--max') + 1]) if '--max' in args else 400000
perturb = '--perturb' in args
GLO = F(args[args.index('--glo') + 1]) if '--glo' in args else F(-1, 2)
control = '--glo' in args
lowr = F(70, 100) if perturb else F(80, 100)

S = tpk.S
KAP = tpk.hi(F(112, 100))
TILTS = [(17, 100), (23, 100), (11, 100), (30, 100), (6, 100), (40, 100), (53, 100), (14, 100), (35, 100)]
fan = tpk.Fan(NF)
cube = tpk.cube_points(Z)

if case == 32:
    box = [(F(-21, 1000), F(80, 100)), (lowr, F(1)), (F(9, 100), F(82, 100)), (lowr, F(1)), (GLO, F(1))]
    depthB = 2
elif case == 33:
    box = [(F(-21, 1000), F(80, 100)), (lowr, F(1)), (F(-21, 1000), F(80, 100)), (lowr, F(1)), (GLO, F(1))]
    depthB = 3
else:
    raise SystemExit('case 32 or 33')

stats = {'gap_min': None}


def test(b):
    (a0, a1), (p0, p1), (c0, c1), (q0, q1), (g0, g1) = b
    A = tpk.make_pivot(tpk.lo(a0), tpk.hi(a1), tpk.lo(p0), tpk.hi(p1), 3)
    B = tpk.make_pivot(tpk.lo(c0), tpk.hi(c1), tpk.lo(q0), tpk.hi(q1), depthB)
    G0, G1 = tpk.lo(g0), tpk.hi(g1)
    G0 = max(G0, -S); G1 = min(G1, S)
    if tpk.volume_test(A, B, G0, G1, KAP, cube):
        return 'volume'
    for own, oth, lab in ((A, B, 'plane_A'), (B, A, 'plane_B')):
        gap = tpk.plane_test(own, oth, G0, G1, KAP, fan, TILTS)
        if gap is not None:
            if stats['gap_min'] is None or gap < stats['gap_min']:
                stats['gap_min'] = gap
            return lab
    return None


t0 = time.time()
ok, nodes, leaves, bad = tpk.cover(box, test, [4, 3, 4, 3, 2], MAXN, F(1, 10 ** 7),
                                   log=lambda n, s: print('  progress nodes', n, 'stack', s, round(time.time() - t0), 's', flush=True))
print('case', case, 'Z', Z, 'N', NF, 'gamma_lo', GLO, 'perturb' if perturb else ('control' if control else 'main'), 'PASS' if ok else 'FAIL',
      'nodes', nodes, 'leaves', leaves, 'sum', sum(leaves.values()),
      'min plane gap', None if stats['gap_min'] is None else stats['gap_min'] / S,
      'time', round(time.time() - t0, 1))
if ok:
    assert nodes + 1 == 2 * sum(leaves.values())
else:
    print('unresolved box', [(float(l), float(h)) for l, h in bad])
sys.exit(0 if ok != control else 1)
