"""rv_sharp.py -- referee's probe of the sharpness of Theorem 6.1.

The adversarial search (rv_search.py phi) drifts to tetrahedra with A -> 2.  This script evaluates
the explicit family  apex (-3,0,0), base triangle in the plane x = 1 with centroid (1,0,0)  (exactly
centred), in frames J = (1,0,0), K = (eps, 1, k3), E = (e1, e2, 1) with eps -> 0: the base facet
tends to a zero row with u = 1 > 0 (a wall at x = 1, the configuration of the 6+6 root row).
All margins must stay >= 0; the question is whether Phi (true M, N, N_sigma, best trial found)
tends to 0, i.e. whether Theorem 6.1 has any slack near this configuration.

Run:  <venv-python> -IB rv_sharp.py SEED
"""
import os
import sys
from fractions import Fraction as F

import mpmath as mp

sys.dont_write_bytecode = True
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import rv_geom as g  # noqa: E402
import rv_search as rsr  # noqa: E402

mp.mp.dps = 50


def main():
    seed = int(sys.argv[1])
    print('cmd:', ' '.join(sys.argv))
    rs = g.rng(seed)
    worst = None
    bases = [[(1, 2, 1), (1, -1, 3), (1, -1, -4)], [(1, 5, 0), (1, -2, 3), (1, -3, -3)],
             [(1, 1, 7), (1, 2, -5), (1, -3, -2)]]
    for ib, base in enumerate(bases):
        pts = [(-3, 0, 0)] + base
        for (k3, e1, e2) in ((F(1, 3), F(0), F(1, 5)), (F(-2, 5), F(1, 7), F(-1, 3))):
            for eps in (F(1, 2), F(1, 10), F(1, 100), F(1, 1000), F(1, 10 ** 5), F(-1, 100), F(-1, 10 ** 4)):
                frame = ((F(1), F(0), F(0)), (eps, F(1), k3), (e1, e2, F(1)))
                best = None
                for rep in range(3):
                    o = rsr.evaluate(pts, frame, rs, 150, True)
                    if o is None:
                        continue
                    if best is None or o['phi'] < best['phi']:
                        best = o
                if best is None:
                    print('base %d eps=%s: tie, skipped' % (ib, eps)); continue
                print('base %d k3=%s eps=%-9s A=%s  pos=%s  l62=%s  l63=%s  phi=%s'
                      % (ib, k3, eps, mp.nstr(best['A'], 10), mp.nstr(best['pos'], 6), mp.nstr(best['l62'], 6),
                         mp.nstr(best['l63'], 6), mp.nstr(best['phi'], 8)))
                sys.stdout.flush()
                m = min(best['pos'], best['l62'], best['l63'], best['phi'])
                worst = m if worst is None else min(worst, m)
    print('smallest margin: %s' % mp.nstr(worst, 10))
    print('rc=%d' % (1 if worst < 0 else 0))


if __name__ == '__main__':
    main()
