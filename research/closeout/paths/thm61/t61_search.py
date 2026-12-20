"""Adversarial search for violations of Theorem 6.1, the positive bound and Lemma 6.2 over
polytopes (floats), followed by an exact re-check: the best body is rounded to rationals,
centred exactly (Fractions) and re-evaluated in mp precision with every admissible choice and a
re-optimised trial (t61eval.evaluate).

Targets (the margin minimised):
  pos   3 + 2 (M/N_sig)^{1/3} - p_sig                       positive bound
  pre   (I/B - 2(L1+L2)/(3 sqrt R) - R(C1+C2)/3) / (I/B)       Lemma 6.2 before AM-GM (trial inequality)
  l62   q_sig - ((L1+L2)_+/M)^{2/3}                           Lemma 6.2
  phi   the score (6.7) with the true M, N, N_sig and the best trial found
The frame is the identity (any frame is a linear image of a body, and bodies range over all
polytopes).  Body parameters: the poles.  Method: (1+1)-ES with step adaptation and restarts;
the trial (Omega) is re-optimised by Nelder-Mead with warm starts.
usage: python -IB t61_search.py TARGET SEED NSTART NSTEP
"""
import math
import os
import random
import sys
from fractions import Fraction as Fr

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import t61lib as T  # noqa: E402
import t61eval as EV  # noqa: E402

F = T.Ctx('float')


def centre_float(Q):
    planes = [(q, 1.0) for q in Q]
    V = T.vertices(planes, F)
    if len(V) < 4 or max(max(abs(x) for x in v) for v in V) > 1e3:
        return None
    vol, mom, _ = T.moments(planes, F, V)
    if vol <= 1e-9:
        return None
    c = [m / vol for m in mom]
    out = []
    for q in Q:
        s = 1 - T.dot(q, c)
        if s <= 1e-9:
            return None
        out.append(tuple(x / s for x in q))
    keep = [q for q in out if sum(1 for v in V if abs(T.dot(q, [v[i] - c[i] for i in range(3)]) - 1) < 1e-7) >= 3]
    return keep if len(keep) >= 4 else None


def quick(Q, target, state):
    """float margin for one body (frame = identity, physical assignment, first reference)."""
    Qc = centre_float(Q)
    if Qc is None or not T.bounded(Qc):
        return None
    if any(abs(q[1]) < 1e-6 for q in Qc):
        return None
    try:
        S = T.Section(Qc, F).basics()
        Qs = S.sheared(S.lam_lo)
        Aa = S.assignments(Qs)[0]
        scale = S.ray(-1, 0)[1]
        best = None
        phi = T.Gfun(F, S.A)
        for sg in (1, -1):
            D = Qs[sg]
            Ns = S.N_sigma(Aa[sg]['I'])
            if target == 'pos':
                v = 3 + (2 * (S.M / Ns) ** (1 / 3) if Ns != math.inf else 0) - D['p']
            else:
                rows = S.trial_rows(Qs, Aa, sg)
                x, L = EV.best_levels(S, rows, scale, iters=50, x0=state.get(sg))
                state[sg] = x
                tr = T.Trial(F, EV.omega_from(x, F, scale))
                C = D['C'][0] + D['C'][1]
                lhs = D['I'] / D['B']
                if target == 'pre':
                    v = (lhs - 2 * L / (3 * math.sqrt(tr.R)) - tr.R * C / 3) / lhs
                elif target == 'l62':
                    v = D['q'] - (max(L, 0) / S.M) ** (2 / 3)
                else:
                    phi += T.Ffun(F, Ns / S.M if Ns != math.inf else math.inf, max(L, 0) / S.M)
                    continue
            best = v if best is None or v < best else best
        return phi if target == 'phi' else best
    except (ZeroDivisionError, ValueError, OverflowError, AssertionError, IndexError):
        return None


def rand_poles(rng, n):
    while True:
        Q = []
        for _ in range(n):
            v = [rng.gauss(0, 1) for _ in range(3)]
            r = math.sqrt(sum(x * x for x in v))
            rad = rng.uniform(0.6, 1.6)
            Q.append(tuple(x / r * rad for x in v))
        if T.bounded(Q):
            return Q


def main():
    target = sys.argv[1]
    seed = int(sys.argv[2]); nstart = int(sys.argv[3]); nstep = int(sys.argv[4])
    rng = random.Random(seed)
    overall = None
    for st in range(nstart):
        n = rng.choice([4, 4, 5, 6, 7, 9])
        Q = rand_poles(rng, n)
        state = {}
        cur = quick(Q, target, state)
        tries = 0
        while cur is None and tries < 20:
            Q = rand_poles(rng, n); cur = quick(Q, target, state); tries += 1
        if cur is None:
            continue
        step = 0.2
        for it in range(nstep):
            Q2 = [tuple(x + rng.gauss(0, step) for x in q) for q in Q]
            st2 = dict(state)
            v = quick(Q2, target, st2)
            if v is not None and v <= cur:
                Q, cur, state = Q2, v, st2
                step = min(step * 1.6, 0.5)
            else:
                step = max(step * 0.85, 1e-5)
        print('start %d (n=%d): min %s margin (float) %.6e' % (st, n, target, cur), flush=True)
        if overall is None or cur < overall[0]:
            overall = (cur, Q)
    print('best float margin %.6e; exact re-check of that body:' % overall[0], flush=True)
    # exact re-check
    Qr = [tuple(Fr(x).limit_denominator(10 ** 8) for x in q) for q in overall[1]]
    Qc, keep = T.centre_exact(Qr)
    ctx = T.Ctx('mp', 50)
    rows = [tuple(ctx.cv(x) for x in q) for q in Qc]
    if any(q[1] == 0 for q in Qc):
        print('zero row after rounding; skipped'); return 0
    res = EV.evaluate(rows, ctx, rng, trial_iters=250, bands=3)
    s = EV.summarise(res)
    print('  %d facets, %d admissible choices' % (len(Qc), len(res)))
    viol = 0
    for k in sorted(s):
        tag = ''
        if not k.startswith('ctl') and s[k] < -ctx.tol * 1e6:
            tag = '  <-- VIOLATION'; viol += 1
        print('  %-8s %+.10e%s' % (k, float(s[k]), tag))
    print('  poles (exactly centred, as floats):', [[round(float(x), 6) for x in q] for q in Qc])
    print('violations:', viol)
    return 1 if viol else 0


if __name__ == '__main__':
    sys.exit(main())
