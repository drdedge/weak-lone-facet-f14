"""lf66d diagnostic [--cov cov4b.py]: run cov4.test (the exact exclusion test of the cover) on a tiny closed box
around a point.  usage: python3 -IB diag_point.py KIND uA rA uB rB gamma [EPS]"""
import sys
from fractions import Fraction as F
HERE = __file__.rsplit('/', 1)[0]
a = sys.argv[1:]
COV = 'cov4.py'; EXTRA = []
if '--extra' in a:                    # --extra 'opts': passed to the driver
    _i = a.index('--extra'); EXTRA = a[_i + 1].split(); del a[_i:_i + 2]
if '--cov' in a:                      # --cov cov4b.py: use that driver's test
    _i = a.index('--cov'); COV = a[_i + 1]; del a[_i:_i + 2]
kind = a[0]; pt = [F(x) for x in a[1:6]]; eps = F(a[6]) if len(a) > 6 else F(1, 10 ** 9)
ns = {'__file__': HERE + '/' + COV, '__name__': 'cov4diag'}
sys.argv = [COV, kind, '--sample', '0', '0', '--depth', '1'] + EXTRA
try:
    exec(compile(open(HERE + '/' + COV).read(), HERE + '/' + COV, 'exec'), ns)
except SystemExit:
    pass
box = [(max(l, x - eps), min(h, x + eps)) for (l, h), x in zip(ns['box'], pt)]
print('point', [float(x) for x in pt], 'eps', float(eps), 'test ->', ns['test'](box))
