"""rv_search.py -- referee's adversarial search over exactly centred bodies.

(1+1)-ES on the integer vertices of a small simplicial polytope (re-centred exactly at every step)
and on the integer frame, minimising one margin of Theorem 6.1:
  pos   min_sigma 3 + 2 (M/N_sigma)^(1/3) - p_sigma      (Lemma 2.2)
  l62   min_sigma q_sigma - ((L1+L2)_+/M)^(2/3)          (Lemma 6.2, optimised trial, exact re-evaluation)
  l63   S_+ + S_- + G(A)                                 (Lemma 6.3)
  phi   Phi with the true M, N, N_sigma and the best trial found   (Theorem 6.1)
A negative value would be a counterexample.  Uses rv_geom / rv_bodies only.

Run:  <venv-python> -IB rv_search.py TARGET SEED NSTEPS
"""
import os
import sys
from fractions import Fraction as F

import mpmath as mp

sys.dont_write_bytecode = True
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import rv_geom as g  # noqa: E402
import rv_bodies as rb  # noqa: E402

mp.mp.dps = 50
mpf = rb.mpf


def evaluate(pts, frame, rs, iters, need_trial):
    r = g.centred_poles(pts)
    if r is None:
        return None
    poles, V = r
    if any(g.dot(q, frame[1]) == 0 for q in poles) or g.dot(frame[0], g.cross(frame[1], frame[2])) == 0:
        return None
    S = g.Section(poles, frame)
    assert S.cx == 0 and S.cz == 0
    if not S.unique:
        return None
    M, N = mpf(S.M), mpf(S.N)
    A = mp.cbrt(N / M)
    out = {'A': A}
    Ssum = mp.mpf(0)
    phi = rb.G(A)
    pos = None; l62 = None
    for sg in (1, -1):
        sd = S.side[sg]
        Z = mp.cbrt(mpf(sd['JV']) / M)
        p = 24 * mpf(sd['IR']) / (M * Z); q = 24 * mpf(sd['IL']) / (M * Z)
        Ssum += p - q
        Ns = S.Nsig(sg)
        k = mp.cbrt(M / mpf(Ns)) if Ns is not None else mp.mpf(0)
        m = 3 + 2 * k - p
        pos = m if pos is None else min(pos, m)
        X = mp.mpf(0)
        if need_trial:
            rows = rb.fl_rows(S.trial_rows(sg, 'mixed'))
            val, par = rb.search(rows, float(sd['tmax']), rs, iters)
            X, R, parts = rb.exact_trial(S, sg, par, 'mixed')
            X = max(X, 0)
        m = q - (X / M) ** (mp.mpf(2) / 3)
        l62 = m if l62 is None else min(l62, m)
        phi += 3 + 2 * k - (X / M) ** (mp.mpf(2) / 3)
    out.update(pos=pos, l62=l62, l63=Ssum + rb.G(A), phi=phi)
    return out


def main():
    target, seed, nsteps = sys.argv[1], int(sys.argv[2]), int(sys.argv[3])
    print('cmd:', ' '.join(sys.argv))
    rs = g.rng(seed)
    need = target in ('l62', 'phi')
    best_all = None
    for start in range(4):
        nv = rs.randint(4, 6)
        while True:
            pts = [tuple(rs.randint(-20, 20) for _ in range(3)) for _ in range(nv)]
            fr = tuple(tuple(rs.randint(-4, 4) for _ in range(3)) for _ in range(3))
            cur = evaluate(pts, fr, rs, 40, need)
            if cur is not None:
                break
        for it in range(nsteps):
            p2 = [tuple(c + (rs.randint(-3, 3) if rs.random() < .4 else 0) for c in p) for p in pts]
            f2 = fr
            if rs.random() < .3:
                f2 = tuple(tuple(c + (rs.randint(-1, 1) if rs.random() < .3 else 0) for c in v) for v in fr)
            try:
                new = evaluate(p2, f2, rs, 40, need)
            except AssertionError as e:
                print('assertion', e); continue
            if new is None:
                continue
            if new[target] < 0:
                print('NEGATIVE MARGIN', target, mp.nstr(new[target], 12), p2, f2)
            if new[target] < cur[target]:
                pts, fr, cur = p2, f2, new
        print('start %d: nv=%d  %s = %s   (A=%s pos=%s l62=%s l63=%s phi=%s)  pts=%s frame=%s'
              % (start, nv, target, mp.nstr(cur[target], 8), mp.nstr(cur['A'], 6), mp.nstr(cur['pos'], 5),
                 mp.nstr(cur['l62'], 5), mp.nstr(cur['l63'], 5), mp.nstr(cur['phi'], 5), pts, fr))
        sys.stdout.flush()
        if best_all is None or cur[target] < best_all:
            best_all = cur[target]
    print('smallest %s found: %s' % (target, mp.nstr(best_all, 10)))
    print('rc=%d' % (1 if best_all < 0 else 0))


if __name__ == '__main__':
    main()
