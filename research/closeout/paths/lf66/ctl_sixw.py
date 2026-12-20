"""ctl_sixw: negative controls for sixw.py.
  (a) cells ordered by DECREASING b must give a nonpositive jump (assertion);
  (b) a node set built with one plane perturbed must differ from the true node count/weights;
  (c) dropping one jump edge breaks the exact f = l identity.
usage: python3 -IB ctl_sixw.py LF66_DIR"""
import sys
sys.path.insert(0, sys.argv[1])
import sixw
from fractions import Fraction as F

orig_cells = sixw.cells.__wrapped__
res = []
# (a)
def rev(m):
    use, P, bd, R, end = orig_cells(m)
    return use[::-1], P, bd, R, end
sixw.cells = rev; sixw.weights.cache_clear()
for m in range(3):
    try:
        sixw.weights(m); res.append(('a', m, 'NOT CAUGHT'))
    except AssertionError as e:
        res.append(('a', m, 'caught', str(e)[:40]))
sixw.cells = sixw.lru_cache(None)(orig_cells); sixw.weights.cache_clear()
# (b)
P0 = list(sixw.PAIRS)
sixw.PAIRS[1] = (P0[1][0] + 20000, P0[1][1])
sixw.cells.cache_clear(); sixw.weights.cache_clear()
pert = sixw.pack_mixed(sixw.weights(1)[0])
sixw.PAIRS[:] = P0; sixw.cells.cache_clear(); sixw.weights.cache_clear()
true = sixw.pack_mixed(sixw.weights(1)[0])
res.append(('b', 'plan 1 with pair 2 h + .02: packed rows differ', pert != true,
            'caught' if pert != true else 'NOT CAUGHT', '(record-level effect: rec66 --perturb-plan)'))
# (c) the exact f = l total 2 R^{3/2} fails if the roof jumps are omitted
use, P, bd, R, end = sixw.cells(0)
z, info = sixw.weights(0)
out, _ = sixw.selfcheck(0)
res.append(('c0', 'f=l identity true weights', out['f=l'][0]))
sixw.cells = lambda m, _o=orig_cells: (lambda u: (u[0], u[1], [], u[3], u[4]))(_o(m))
sixw.weights.cache_clear()
try:
    out, _ = sixw.selfcheck(0)
    res.append(('c', 'f=l identity without roof jumps', out['f=l'][0], 'caught' if not out['f=l'][0] else 'NOT CAUGHT'))
except AssertionError as e:
    res.append(('c', 'caught by edge assertion', str(e)[:40]))
for r in res:
    print(*r)
ok = all('NOT CAUGHT' not in r for r in res)
print('CONTROLS', 'ALL CAUGHT' if ok else 'SOME NOT CAUGHT')
sys.exit(0 if ok else 1)
