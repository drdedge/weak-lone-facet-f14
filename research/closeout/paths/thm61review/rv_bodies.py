"""rv_bodies.py -- referee's end-to-end test of Theorem 6.1 on exactly centred polytopes.

Independent of ../thm61 (own geometry in rv_geom.py).  Bodies: random simplicial polytopes with
integer vertices, centred exactly (assert: first moment == 0 in Fractions); frames: random integer
frames with all b_j != 0.  Everything rational is exact; cube and square roots at 50 digits (mpmath).

Margins (each must be >= 0 if the corresponding statement of PROOF.md is true):
  supp   M - J(1, m) for several slopes m           (x <= 1 supports L at (1,0) after the shear)
  pos    3 + 2 (M/N_sigma)^(1/3) - p_sigma           (Lemma 2.2), N_sigma with reference + assigned rows
  vcL    V - S^2 - C0 - 2 A^2 S   (if S >= 0)        (6.12)
  vcU    B0 + (-S)_+^2 - V                           (6.12)
  l63    S_+ + S_- + G(A)                            (Lemma 6.3)
  star   I/B - 2(L1+L2)/(3 sqrt R) - R (C1+C2)/3     (PROOF (*)), relative to I/B
  l62    q_sigma - ((L1+L2)_+/M)^(2/3)               (Lemma 6.2)
  ord    L(sorted level cells) - Lambda(permuted)    (Prop. 5.2)
  phi    sum F(N_sigma/M, (L1+L2)_+/M) + G(A)        (Theorem 6.1 with true values)
Trials: f_i = min over ALL rows, basic form for the reference and rows assigned to sigma,
unassigned form H_j + d_j t - l H_i^* for rows assigned to -sigma; Omega = {t <= T0,
l <= min(r0, r1(1 - t/T1))}; cells = level cells of each end's own f (sorted by -df/dl), or bands.
Omega is optimised (float hill-climb on L1+L2) and the optimum is re-evaluated exactly.
Negative controls (invalid inputs, must be able to go negative):
  ctl_all   unassigned form for every non-reference row
  ctl_swap  unassigned form on the wrong side
  ctl_ref   N_sigma from the references only

Run:  <venv-python> -IB rv_bodies.py SEED NBODIES [NVMIN NVMAX]
"""
import math
import os
import sys
import time
from fractions import Fraction as F

import mpmath as mp

sys.dont_write_bytecode = True
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import rv_geom as g  # noqa: E402

mp.mp.dps = 50


def mpf(x):
    return mp.mpf(x.numerator) / x.denominator if isinstance(x, F) else mp.mpf(x)


def G(a):
    return mp.mpf(3) / 16 * max(2 - a, 0) ** 2 * (1 + 3 / a ** 2 + 2 / a ** 3) ** 2


def Ff(u, v):
    return 3 + 2 * u ** (-mp.mpf(1) / 3) - v ** (mp.mpf(2) / 3)


def fl_rows(rows):
    return {i: [tuple(float(x) for x in r) for r in rows[i]] for i in rows}


def X_float(par, rows):
    T0, r0, r1, T1 = par
    if not (T0 > 1e-6 and 1e-6 < r0 <= 1 and r1 > 1e-6 and T1 > 1e-6):
        return -1e300, 0
    P = g.omega_poly(T0, r0, r1, T1, 1.0)
    if len(P) < 3 or g.mass(P) <= 1e-14:
        return -1e300, 0
    tot = 0
    for i in (1, 2):
        cells = g.level_cells(P, rows[i])
        L, R, chk = g.trial_L(P, rows[i], cells, float, math.sqrt)
        tot += L
    return tot, R


def search(rows, tmax, rs, iters):
    """maximise the scale-free quantity X^2/R ... no: maximise X = L1+L2 (the bound is monotone in X)."""
    best = None
    for st in range(3):
        par = [tmax * rs.uniform(.5, 1.1), rs.uniform(.6, 1), rs.uniform(.8, 1.6), tmax * rs.uniform(.7, 1.6)]
        val = X_float(par, rows)[0]
        step = .25
        for it in range(iters):
            new = [p * math.exp(step * rs.gauss(0, 1)) for p in par]
            new[1] = min(new[1], 1.0)
            v = X_float(new, rows)[0]
            if v > val:
                par, val = new, v
            else:
                step = max(step * .97, .01)
        if best is None or val > best[0]:
            best = (val, par)
    return best


def exact_trial(S, sg, par, mode, cellmode='level', fracs=None, perm=None):
    T0, r0, r1, T1 = [F(p).limit_denominator(500) for p in par]
    r0 = min(r0, F(1))
    P = g.omega_poly(T0, r0, r1, T1, F(1))
    rows = S.trial_rows(sg, mode)
    X = mp.mpf(0); Rr = None
    parts = []
    for i in (1, 2):
        if cellmode == 'level':
            cells = g.level_cells(P, rows[i])
        else:
            cells = g.band_cells(P, fracs, T1, max(r1, r0 * 2), F(1))
        order = None
        if perm is not None:
            order = list(range(len(cells)))
            perm.shuffle(order)
        L, R, chk = g.trial_L(P, rows[i], cells, mpf, mp.sqrt, order)
        assert chk == R == g.mass(P), 'cells/pieces do not tile Omega'
        X += L; Rr = R
        parts.append(L)
    return X, Rr, parts


def run(seed, nb, nvmin, nvmax, iters):
    rs = g.rng(seed)
    worst = {}

    def rec(key, val, tag):
        if key not in worst or val < worst[key][0]:
            worst[key] = (val, tag)
    viol = 0
    for ib in range(nb):
        t0 = time.time()
        nv = rs.randint(nvmin, nvmax)
        poles, V = g.random_body(rs, nv)
        frame = g.random_frame(rs, poles)
        S = g.Section(poles, frame)
        tag = 'seed%d/body%d(nv=%d,F=%d)' % (seed, ib, nv, len(poles))
        assert S.cx == 0 and S.cz == 0, 'section centroid not exactly zero'
        if not S.unique:
            print(tag, 'tie in H or s: skipped'); continue
        M, N = mpf(S.M), mpf(S.N)
        A = mp.cbrt(N / M)
        # support line x <= 1 of L at (1, 0): J(1, m) <= M
        for m in (F(1, 1000), F(-1, 1000), F(1, 20), F(-1, 20), F(1, 2), F(-1, 2), F(3), F(-3)):
            Jm = g.Jray([(H, -d - s * m) for H, d, s in S.I[1]], [(H, -d - s * m) for H, d, s in S.I[2]])[0]
            rec('supp', mpf(S.M - Jm) / M, tag)
        q = {}; p = {}; Sx = {}; Vv = {}; Z = {}
        for sg in (1, -1):
            sd = S.side[sg]
            Z[sg] = mp.cbrt(mpf(sd['JV']) / M)
            p[sg] = 24 * mpf(sd['IR']) / (M * Z[sg])
            q[sg] = 24 * mpf(sd['IL']) / (M * Z[sg])
            Vv[sg] = 96 * mpf(sd['Vz']) / (M * Z[sg] ** 2)
            Sx[sg] = p[sg] - q[sg]
        Ps = 3 + 2 / A; B0 = Ps ** 2 + 3 + 4 * A; C0 = A ** 4 + 3 + 4 * A
        for sg in (1, -1):
            if Sx[sg] >= 0:
                rec('vcL', Vv[sg] - Sx[sg] ** 2 - C0 - 2 * A * A * Sx[sg], tag)
            rec('vcU', B0 + max(-Sx[sg], 0) ** 2 - Vv[sg], tag)
        rec('l63', Sx[1] + Sx[-1] + G(A), tag)
        rec('eq65a', -abs(Z[1] * Sx[1] + Z[-1] * Sx[-1]), tag)       # |residual| of (6.5), informative
        rec('eq65b', -abs(Z[1] ** 2 * Vv[1] - Z[-1] ** 2 * Vv[-1]), tag)
        phi = G(A)
        out = []
        for sg in (1, -1):
            sd = S.side[sg]
            Ns = S.Nsig(sg)
            k = mp.cbrt(M / mpf(Ns)) if Ns is not None else mp.mpf(0)
            rec('pos', 3 + 2 * k - p[sg], tag)
            Nr = S.Nsig(sg, 'refonly')
            kr = mp.cbrt(M / mpf(Nr)) if Nr is not None else mp.mpf(0)
            rec('ctl_ref', 3 + 2 * kr - p[sg], tag)
            I_B = 24 * mpf(sd['IL']) / mpf(sd['B'])
            Y = mpf(sd['JV']) / mpf(sd['B']) ** 3

            def margins(X, R):
                star = (I_B - 2 * X / (3 * mp.sqrt(mpf(R))) - mpf(R) * Y / 3) / I_B
                l62 = q[sg] - (max(X, 0) / M) ** (mp.mpf(2) / 3)
                return star, l62
            lbest = mp.mpf(0)
            for mode in ('mixed', 'basic', 'ctl_all', 'ctl_swap'):
                rows = fl_rows(S.trial_rows(sg, mode))
                val, par = search(rows, float(sd['tmax']), rs, iters)
                X, R, parts = exact_trial(S, sg, par, mode)
                star, l62 = margins(X, R)
                if mode in ('mixed', 'basic'):
                    rec('star', star, tag + '/sg%+d/%s' % (sg, mode))
                    rec('l62', l62, tag + '/sg%+d/%s' % (sg, mode))
                    if star < 0 or l62 < 0:
                        viol += 1
                    lbest = max(lbest, X)
                    # ordering lemma: a random permutation of the level cells
                    Xp, Rp, _ = exact_trial(S, sg, par, mode, perm=rs)
                    rec('ord', X - Xp, tag)
                    # band cells (a different fibre-monotone partition, same Omega)
                    fr = sorted({F(rs.randint(1, 19), 20) for _ in range(rs.randint(1, 4))})
                    Xb, Rb, _ = exact_trial(S, sg, par, mode, 'band', fr)
                    sb, lb = margins(Xb, Rb)
                    rec('band_star', sb, tag); rec('band_l62', lb, tag)
                    if sb < 0 or lb < 0:
                        viol += 1
                else:
                    rec(mode + '_l62', l62, tag + '/sg%+d' % sg)
                out.append('%s%+d X=%s' % (mode[:5], sg, mp.nstr(X, 8)))
            phi += Ff(mpf(Ns) / M if Ns is not None else mp.inf, lbest / M) if Ns is not None else \
                3 - (lbest / M) ** (mp.mpf(2) / 3)
        rec('phi', phi, tag)
        for key in ('supp', 'pos', 'vcL', 'vcU', 'l63', 'phi'):
            if key in worst and worst[key][1] == tag and worst[key][0] < 0:
                viol += 1
        print('%s A=%s lam=%s l63=%s phi=%s  %.1fs' % (tag, mp.nstr(A, 8), mp.nstr(mpf(S.lam), 6),
                                                    mp.nstr(Sx[1] + Sx[-1] + G(A), 6), mp.nstr(phi, 6),
                                                    time.time() - t0))
        sys.stdout.flush()
    print('--- smallest margins')
    for key in sorted(worst):
        print('%-10s %s   at %s' % (key, mp.nstr(worst[key][0], 10), worst[key][1]))
    print('violations of statements under test (controls excluded): %d' % viol)
    return viol


if __name__ == '__main__':
    a = sys.argv[1:]
    seed, nb = int(a[0]), int(a[1])
    nvmin = int(a[2]) if len(a) > 2 else 4
    nvmax = int(a[3]) if len(a) > 3 else 7
    iters = int(a[4]) if len(a) > 4 else 120
    print('cmd:', ' '.join(sys.argv))
    v = run(seed, nb, nvmin, nvmax, iters)
    print('rc=%d' % (1 if v else 0))
