"""rv_refine.py -- continue the adversarial Phi-search from the best tetrahedron found by
rv_search.py (phi, seed 43), on a 16-times finer integer lattice for vertices and frame.
A negative Phi (true M, N, N_sigma, exact re-evaluated trial) would be a counterexample to
Theorem 6.1.

Run:  <venv-python> -IB rv_refine.py SEED NSTEPS
"""
import os
import sys

import mpmath as mp

sys.dont_write_bytecode = True
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import rv_geom as g  # noqa: E402
import rv_search as rsr  # noqa: E402

mp.mp.dps = 50
START = ([(-3, -18, 12), (9, -9, 1), (34, 0, 23), (-18, 7, 5)], ((1, 4, 2), (2, -2, -5), (-3, -3, 3)))


def main():
    seed, nsteps = int(sys.argv[1]), int(sys.argv[2])
    print('cmd:', ' '.join(sys.argv))
    rs = g.rng(seed)
    sc = 16
    pts = [tuple(sc * c for c in p) for p in START[0]]
    fr = tuple(tuple(sc * c for c in v) for v in START[1])
    cur = None
    while cur is None:
        cur = rsr.evaluate(pts, fr, rs, 150, True)
    print('start: phi=%s A=%s' % (mp.nstr(cur['phi'], 8), mp.nstr(cur['A'], 8)))
    neg = 0
    for it in range(nsteps):
        amp = rs.choice([1, 2, 5, 12])
        p2 = [tuple(c + (rs.randint(-amp, amp) if rs.random() < .4 else 0) for c in p) for p in pts]
        f2 = tuple(tuple(c + (rs.randint(-amp, amp) if rs.random() < .25 else 0) for c in v) for v in fr)
        new = rsr.evaluate(p2, f2, rs, 60, True)
        if new is None:
            continue
        if new['phi'] < cur['phi']:
            # confirm with a stronger trial search before accepting (a better trial lowers phi further)
            for _ in range(2):
                again = rsr.evaluate(p2, f2, rs, 200, True)
                if again is not None and again['phi'] < new['phi']:
                    new = again
            if min(new['phi'], new['pos'], new['l62'], new['l63']) < 0:
                neg += 1
                print('NEGATIVE MARGIN', {k: mp.nstr(v, 12) for k, v in new.items()}, p2, f2)
            pts, fr, cur = p2, f2, new
            print('it %4d  phi=%s  A=%s  pos=%s  l62=%s  l63=%s' % (it, mp.nstr(cur['phi'], 8), mp.nstr(cur['A'], 9),
                  mp.nstr(cur['pos'], 5), mp.nstr(cur['l62'], 5), mp.nstr(cur['l63'], 5)))
            sys.stdout.flush()
    print('final pts=%s frame=%s (lattice scale 1/%d)' % (pts, fr, sc))
    print('smallest phi: %s ; negative margins: %d' % (mp.nstr(cur['phi'], 10), neg))
    print('rc=%d' % (1 if neg else 0))


if __name__ == '__main__':
    main()
