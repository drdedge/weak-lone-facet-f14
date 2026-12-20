"""t61eval: evaluate every inequality of Theorem 6.1 / Lemmas 6.2-6.3 on one centred body in one
frame, for every admissible choice (support slope endpoints, references, tie assignments), with
trials chosen adversarially (largest L).  Returns the margins (>= 0 is what the theorem says).

Margins (all must be >= 0):
  pos    3 + 2 (M/N_sig)^{1/3} - p_sig                      (positive bound, volume.tex:92-101)
  pre    I/B - [2 (L1+L2)/(3 sqrt R) + R (C1+C2)/3]          (Lemma 6.2 before AM-GM), divided by I/B
  l62    q_sig - ((L1+L2)_+/M)^{2/3}                          (Lemma 6.2)
  vc     V - S^2 - C0 - 2A^2 S  (S >= 0)  or  B0 - V + S^2 (S <= 0)   ((6.12))
  l63    S_+ + S_- + G(A)                                     (Lemma 6.3)
  phi    sum_sig F(N_sig/M, (L_sig)_+/M) + G(A)               (Theorem 6.1 with the true M, N, N_sig)
"""
import math
import random

import t61lib as T


def nm(f, x0, step=0.3, iters=200, rng=None):
    """minimise f by Nelder-Mead (floats)."""
    n = len(x0)
    pts = [list(x0)]
    for i in range(n):
        y = list(x0)
        y[i] += step
        pts.append(y)
    vals = [f(p) for p in pts]
    for _ in range(iters):
        order = sorted(range(n + 1), key=lambda k: vals[k])
        pts = [pts[k] for k in order]
        vals = [vals[k] for k in order]
        c = [sum(p[i] for p in pts[:-1]) / n for i in range(n)]
        xr = [c[i] + (c[i] - pts[-1][i]) for i in range(n)]
        fr = f(xr)
        if fr < vals[0]:
            xe = [c[i] + 2 * (c[i] - pts[-1][i]) for i in range(n)]
            fe = f(xe)
            if fe < fr:
                pts[-1], vals[-1] = xe, fe
            else:
                pts[-1], vals[-1] = xr, fr
        elif fr < vals[-2]:
            pts[-1], vals[-1] = xr, fr
        else:
            xc = [c[i] + 0.5 * (pts[-1][i] - c[i]) for i in range(n)]
            fc = f(xc)
            if fc < vals[-1]:
                pts[-1], vals[-1] = xc, fc
            else:
                for k in range(1, n + 1):
                    pts[k] = [pts[0][i] + 0.5 * (pts[k][i] - pts[0][i]) for i in range(n)]
                    vals[k] = f(pts[k])
    k = min(range(n + 1), key=lambda k: vals[k])
    return pts[k], vals[k]


def sig(x):
    return 1 / (1 + math.exp(-max(-40.0, min(40.0, x))))


def omega_from(params, ctx, scale):
    """params -> knots of r(t): T0 = scale * exp(p0), r_k = sigmoid(p_k) at t = T0 k/K."""
    K = len(params) - 1
    T0 = scale * math.exp(max(-5.0, min(3.0, params[0])))
    knots = []
    for k in range(K):
        knots.append((ctx.cv(T0 * k / (K - 1)), ctx.cv(sig(params[k + 1]))))
    return knots


def best_levels(sec_f, rows_f, scale, K=6, iters=150, x0=None):
    """maximise L1 + L2 over Omega (level-set cells, Lemma ordering) in floats."""
    ctx = sec_f.ctx
    def f(p):
        try:
            tr = T.Trial(ctx, omega_from(p, ctx, scale))
            if tr.R <= 0:
                return 1e9
            return -(tr.L_levels(rows_f[0]) + tr.L_levels(rows_f[1]))
        except (ZeroDivisionError, ValueError, OverflowError):
            return 1e9
    if x0 is None:
        best = None
        for p0 in ([0.0] + [2.0, 1.0, 0.0, -1.0, -3.0][:K], [-0.3] + [3.0] * (K - 1) + [-2.0],
                   [0.3] + [1.0] * K):
            p0 = (p0 + [0.0] * K)[:K + 1]
            v = f(p0)
            if best is None or v < best[1]:
                best = (p0, v)
        x0 = best[0]
    x, v = nm(f, x0, 0.5, iters)
    return x, -v


def tofloat_rows(rows):
    return [tuple(float(x) for x in r) for r in rows]


def evaluate(rows, ctx, rng, trial_iters=150, kappa=False, bands=0, verbose=False, controls=False):
    """rows: coordinate rows (u, b, c) in ctx numbers of an exactly centred polytope, no b = 0.
    Returns a list of result dicts, one per admissible choice and side."""
    S = T.Section(rows, ctx).basics()
    fctx = T.Ctx('float')
    Sf = T.Section(tofloat_rows(rows), fctx).basics() if ctx.kind != 'float' else S
    out = []
    lams = [S.lam_lo] if S.lam_hi - S.lam_lo <= ctx.tol * (1 + abs(S.lam_lo)) else [S.lam_lo, S.lam_hi, (S.lam_lo + S.lam_hi) / 2]
    A = S.A
    Ps = 3 + 2 / A
    B0 = Ps ** 2 + 3 + 4 * A
    C0 = A ** 4 + 3 + 4 * A
    G = T.Gfun(ctx, A)
    scale = float(S.ray(-1, 0)[1])
    for lam in lams:
        Q = S.sheared(lam)
        Qf = Sf.sheared(float(lam)) if Sf is not S else Q
        res = {'lam': lam, 'A': A, 'M': S.M, 'N': S.N}
        res['l63'] = Q[1]['S'] + Q[-1]['S'] + G
        for sg in (1, -1):
            D = Q[sg]
            Sv, V = D['S'], D['V']
            res['vc%+d' % sg] = (V - Sv * Sv - C0 - 2 * A * A * Sv) if Sv >= 0 else (B0 - V + Sv * Sv)
            res['vcU%+d' % sg] = B0 + max(-Sv, 0) ** 2 - V          # the upper bound for every S
        for Aa in S.assignments(Q):
            r = dict(res)
            r['ref'] = Aa['ref']; r['tied'] = Aa['tied']
            phi = G
            for sg in (1, -1):
                D = Q[sg]
                Ns = S.N_sigma(Aa[sg]['I'])
                pos = 3 + (2 * ctx.cbrt(S.M / Ns) if Ns != ctx.inf else 0) - D['p']
                rows_s = S.trial_rows(Q, Aa, sg)
                rows_sf = Sf.trial_rows(Qf, _map_assign(Aa, Sf), sg) if Sf is not S else rows_s
                x, Lf = best_levels(Sf, rows_sf, scale, iters=trial_iters)
                tr = T.Trial(ctx, omega_from(x, ctx, scale))
                L = tr.L_levels(rows_s[0]) + tr.L_levels(rows_s[1])
                Lp = L if L > 0 else ctx.c(0)
                C = D['C'][0] + D['C'][1]
                lhs = D['I'] / D['B']
                rhs = 2 * L / (3 * ctx.sqrt(tr.R)) + tr.R * C / 3
                pre = (lhs - rhs) / lhs
                l62 = D['q'] - ctx.cbrt((Lp / S.M) ** 2)
                Fv = T.Ffun(ctx, Ns / S.M if Ns != ctx.inf else ctx.inf, Lp / S.M)
                phi += Fv
                r['pos%+d' % sg] = pos
                r['pre%+d' % sg] = pre
                r['l62%+d' % sg] = l62
                r['L%+d' % sg] = L
                r['R%+d' % sg] = tr.R
                r['omega%+d' % sg] = x
                if bands:
                    # band cells in random fibre-monotone partitions on the same Omega; also random
                    # (non-monotone) orders of the level sets: Lemma ordering says <= sorted value.
                    worst_b = None
                    for _ in range(bands):
                        c = ctx.cv(rng.uniform(0, 3))
                        gmax = max(l + c * t for t, l in tr.knots) * ctx.cv(1.0001)
                        k = rng.randint(2, 9)
                        cuts = sorted(rng.uniform(0, 1) for _ in range(k - 1))
                        gs = [ctx.c(0)] + [gmax * ctx.cv(u) for u in cuts] + [gmax]
                        Lb = tr.L_bands(rows_s[0], c, gs) + tr.L_bands(rows_s[1], c, gs)
                        rhsb = 2 * Lb / (3 * ctx.sqrt(tr.R)) + tr.R * C / 3
                        mb = (lhs - rhsb) / lhs
                        worst_b = mb if worst_b is None or mb < worst_b else worst_b
                        # ordering lemma: permuted level order never beats the sorted one
                        for i in (0, 1):
                            nv = len(set(-g for _, _, g, _ in T.dedup(rows_s[i])))
                            perm = list(range(nv)); rng.shuffle(perm)
                            d = tr.L_levels(rows_s[i]) - tr.L_levels(rows_s[i], order=perm)
                            key = 'ord%+d' % sg
                            r[key] = d if key not in r or d < r[key] else r[key]
                    r['band%+d' % sg] = worst_b
                if kappa:
                    rk = S.trial_rows(Q, Aa, sg, kappa=True)
                    c = ctx.cv(rng.uniform(0, 2))
                    gmax = max(l + c * t for t, l in tr.knots) * ctx.cv(1.0001)
                    gs = [gmax * k / 6 for k in range(7)]
                    Lk = T.L_direct(tr, rk[0], c, gs, nsub=60, order=8) + T.L_direct(tr, rk[1], c, gs, nsub=60, order=8)
                    L0 = tr.L_bands(rows_s[0], c, gs) + tr.L_bands(rows_s[1], c, gs)
                    rhsk = 2 * Lk / (3 * ctx.sqrt(tr.R)) + tr.R * C / 3
                    r['kap%+d' % sg] = (lhs - rhsk) / lhs
                    r['kapgain%+d' % sg] = Lk - L0
                if controls:
                    # negative controls (invalid bounds): unassigned form for every row on this side
                    bad = ([], [])
                    for i in (0, 1):
                        hs = S.H[Aa['ref'][i]]
                        for j in S.ends[i]:
                            bad[i].append((S.H[j], S.d[j], -hs, ctx.c(0)))
                    Lbad = tr.L_levels(bad[0]) + tr.L_levels(bad[1])
                    rhs_bad = 2 * Lbad / (3 * ctx.sqrt(tr.R)) + tr.R * C / 3
                    r['ctl_unassigned_all%+d' % sg] = (lhs - rhs_bad) / lhs
                    # all rows of both sides in N_sigma dropped except the references (invalid)
                    Ibad = ([Aa['ref'][0]], [Aa['ref'][1]])
                    Nb = S.N_sigma(Ibad)
                    r['ctl_refonly_pos%+d' % sg] = 3 + (2 * ctx.cbrt(S.M / Nb) if Nb != ctx.inf else 0) - D['p']
            r['phi'] = phi
            out.append(r)
            if verbose:
                print({k: (float(v) if not isinstance(v, (tuple, dict, list)) else v) for k, v in r.items()
                       if k.startswith(('pos', 'pre', 'l6', 'vc', 'phi', 'band', 'kap', 'ord', 'ctl'))})
    return out


def _map_assign(Aa, Sf):
    return Aa


KEYS = ['pos', 'pre', 'l62', 'vc', 'vcU', 'l63', 'phi', 'band', 'ord', 'kap', 'ctl_unassigned_all', 'ctl_refonly_pos']


def summarise(results):
    """min of each margin family over a list of result dicts."""
    best = {}
    for r in results:
        for k, v in r.items():
            if isinstance(v, (tuple, dict, list)):
                continue
            fam = k.rstrip('+-0123456789') if k not in ('l62+1', 'l62-1', 'l63') else k[:3]
            if fam in ('L', 'R', 'lam', 'A', 'M', 'N', 'kapgain'):
                continue
            if fam not in best or v < best[fam]:
                best[fam] = v
    return best
