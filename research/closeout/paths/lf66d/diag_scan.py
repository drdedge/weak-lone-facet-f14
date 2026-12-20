"""lf66d diagnostic [--cov cov4b.py]: for each gamma, run cov4.test (exact) on tiny boxes (side 2e-9) around random
points of the other four coordinates; print the number of points NO test excludes, and the worst ones.
usage: python3 -IB diag_scan.py KIND N SEED g1,g2,...   [--near uA,rA,uB,rB,rad]  (sample a cube)"""
import sys, random
from fractions import Fraction as F
HERE = __file__.rsplit('/', 1)[0]
a = sys.argv[1:]
COV = 'cov4.py'; EXTRA = []
if '--extra' in a:                    # --extra 'opts': passed to the driver
    _i = a.index('--extra'); EXTRA = a[_i + 1].split(); del a[_i:_i + 2]
if '--cov' in a:                      # --cov cov4b.py: use that driver's test
    _i = a.index('--cov'); COV = a[_i + 1]; del a[_i:_i + 2]
kind, N, seed, gams = a[0], int(a[1]), int(a[2]), [F(x) for x in a[3].split(',')]
near = [F(x) for x in a[a.index('--near') + 1].split(',')] if '--near' in a else None
ns = {'__file__': HERE + '/' + COV, '__name__': 'cov4diag'}
sys.argv = [COV, kind, '--sample', '0', '0', '--depth', '1'] + EXTRA
try:
    exec(compile(open(HERE + '/' + COV).read(), HERE + '/' + COV, 'exec'), ns)
except SystemExit:
    pass
test, BOX = ns['test'], ns['box']
eps = F(1, 10 ** 9)
rnd = random.Random(seed)
for g in gams:
    open_pts = []; labs = {}
    for _ in range(N):
        if near:
            pt = [min(h, max(l, c + near[4] * F(rnd.randrange(-10 ** 6, 10 ** 6 + 1), 10 ** 6)))
                  for (l, h), c in zip(BOX[:4], near[:4])]
        else:
            pt = [l + (h - l) * F(rnd.randrange(10 ** 6 + 1), 10 ** 6) for l, h in BOX[:4]]
        box = [(max(l, x - eps), min(h, x + eps)) for (l, h), x in zip(BOX[:4], pt)]
        box.append((max(F(-1), g - eps), min(F(1), g + eps)))
        r = test(box)
        labs[r] = labs.get(r, 0) + 1
        if r is None:
            open_pts.append([round(float(x), 4) for x in pt])
    print('gamma %.4f  open %d of %d  labels %s' % (float(g), len(open_pts), N,
          {str(k): v for k, v in sorted(labs.items(), key=lambda t: -t[1])}), flush=True)
    for p in open_pts[:4]:
        print('    open point uA rA uB rB =', p)
