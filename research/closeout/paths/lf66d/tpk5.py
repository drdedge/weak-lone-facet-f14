"""tpk5: the c27four fifth-direction support bound (tmp/c27four.md:105-178), written from the text
only, as an ADD-ON to tpk.py (tpk.py itself is unchanged; every earlier run keeps its kernel).

Suffix support of a pivot of index j (k = 5 - j steps to the fifth pole), unit ray V, z = n_j.V:
    max_{i >= j} q_i.V  <=  r_j * max( G_k(z),  a^k (1 + cos(theta - delta_5)_dist)/2 ),
delta_5 = angle(n_j, n_5), a = cos(delta_5/k), theta = arccos z  (proof: README C6).
The unknown a of each arm is split into closed intervals; gains on the fan rays of the inclined
section are added per ray owner (the arm with the larger basic bound), linearised from below.
"""
from fractions import Fraction as F
from math import isqrt
import tpk
from tpk import S, S2, mulu, muld, divu, divd, sqd, Gup, early_up, _sc, _line1_lo, incl_gain

DEBUG = []          # diagnostics only: (alpha, N, 8M, gainA, gainB) appended when non-empty list given
SKIP_FRAC = 16      # attempt the gains only if 8M - N < N/16 (0: always); any skip is sound
CHECK = None        # fifthgain.py sets a list: (N, gains, min over interval pairs of direct N)
A_RANGE = {1: (F(0), F(1)), 2: (F(0), F(1)), 3: (F(1, 2), F(1))}


def cheb(k, a):
    if k == 1:
        return a
    if k == 2:
        return 2 * a * a - 1
    if k == 3:
        return 4 * a ** 3 - 3 * a
    raise ValueError(k)


def ceilS(x):
    return -((-x.numerator * S) // x.denominator)


def floorS(x):
    return (x.numerator * S) // x.denominator


def sqrt_up(x):            # x scaled in [0, S]; upper bound of S sqrt(x/S)
    if x <= 0:
        return 0
    v = x * S
    r = isqrt(v)
    return r if r * r == v else r + 1


class Fifth:
    """a-interval data for one arm: k, list of (C0_lo, sqrt(1-C0_lo^2)_up, C1_hi, a1^k_up)."""
    def __init__(self, k, m, bad=None):
        self.k = k
        a_lo, a_hi = A_RANGE[k]
        self.iv = []
        for i in range(m):
            a0 = a_lo + (a_hi - a_lo) * F(i, m)
            a1 = a_lo + (a_hi - a_lo) * F(i + 1, m)
            C0, C1 = cheb(k, a0), cheb(k, a1)
            c0lo = max(floorS(C0), -S)
            s0up = sqrt_up(S - (c0lo * c0lo) // S + 1) if abs(c0lo) < S else 0
            if abs(c0lo) == S:
                s0up = 0
            amul = ceilS((a0 if bad == 'a0' else a1) ** k)
            c1hi = min(ceilS(C1), S)
            self.iv.append((c0lo, min(s0up, S), c1hi, amul))
        self.bad = bad

    def gk_up(self, z):
        """upper bound of G_k(z') for z' <= z/S (scaled)."""
        if self.k == 1:
            return z
        if self.k == 2:
            return -((-(S + z)) // 2)
        return Gup(3, z)

    def unit_bound(self, z, I):
        """upper bound (scaled) of max(G_k(z'), a^k (1 + m)/2) for z' <= z/S and a in interval I."""
        c0lo, s0up, c1hi, amul = self.iv[I]
        t1 = self.gk_up(z)
        if self.bad == 'noG':
            t1 = -S
        if z > c1hi and self.bad != 'noG':
            return t1                                   # second term <= a1^k <= G_k(z)
        if z < c0lo:
            # cos(theta - delta_hi) <= C0 z + sqrt(1-C0^2) sqrt(1-z^2), decreasing in C >= z
            sz = sqrt_up(S - (z * z) // S + 1)
            mm = -((-c0lo * z) // S) + mulu(s0up, min(sz, S))
            mm = min(mm, S)
        else:
            mm = S
        t2 = -((-amul * (S + mm)) // (2 * S))
        return max(t1, t2)


def ref_sup(p, fifth, x_up, E_up, I):
    """refined suffix support of pivot p on a ray with n.P <= x_up, |P| <= E_up (scaled)."""
    if x_up > E_up:
        x_up = E_up
    if x_up < -E_up:
        x_up = -E_up
    z = divu(x_up, E_up)
    z = min(max(z, -S), S)
    g = fifth.unit_bound(z, I)
    if g <= 0:
        return 0                                    # the support is <= 0: 0 is an upper bound
    return mulu(mulu(p.rhi, E_up), g)


def incl_test5(A, B, g0, g1, kap, alphas, fan, fA, fB, lam_cap=8, cA=None, cB=None, stat=None,
               rhoB=None):
    """tpk.incl_test with the fifth-direction gains added to N (fA, fB: Fifth objects or None).
    Base N and M are computed exactly as in tpk.incl_test."""
    if A.arc.slo <= 0 or B.arc.slo <= 0 or A.rlo <= 0 or B.rlo <= 0:
        return None
    slo, shi, clo, chi = _sc(g0, g1)
    if clo <= 0:
        return None

    def kterm(p):
        num = divu(S, p.rlo) - p.arc.c0
        return divu(num, p.arc.slo) if num >= 0 else -((-num * S) // p.arc.shi)
    J = divu(S, muld(A.rlo, A.arc.slo)) + divu(S, muld(B.rlo, B.arc.slo))
    KA, KB = kterm(A), kterm(B)
    for (an, ad) in alphas:
        K = KA + KB - (2 * an * slo) // ad
        M = divu(J + 3 * max(K, 0), clo)
        HA = _line1_lo(A, clo, chi, shi, an, ad); HB = _line1_lo(B, clo, chi, shi, an, ad)
        if cA is not None:
            M -= incl_gain(A, *cA, slo, shi, clo, chi, an, ad, HB)
        gB = incl_gain(B, *cB, slo, shi, clo, chi, an, ad, HA) if cB is not None else 0
        if rhoB is not None:                      # c27four.md:61-103: larger of the two savings
            g2 = incl_gain2(B, rhoB, slo, shi, clo, chi, an, ad, HA)
            if g2 > gB:
                gB = g2
                if stat is not None:
                    stat['tri2'] = stat.get('tri2', 0) + 1
        M -= gB
        qa = A.arc.c0 + (an * muld(A.arc.slo, slo)) // ad
        qb = B.arc.c0 + (an * muld(B.arc.slo, slo)) // ad
        wcA_hi, wcA_lo = mulu(A.arc.shi, chi), muld(A.arc.slo, clo)
        zcB_hi, zcB_lo = mulu(B.arc.shi, chi), muld(B.arc.slo, clo)
        rays = []
        a2 = an * an; d2 = ad * ad
        for i, (px, py, E, X, Yr) in enumerate(fan.rays):
            n2 = ((d2 + a2) * X * X + d2 * Yr * Yr) * S2
            e = isqrt(n2)
            e = e if e * e == n2 else e + 1
            Eu = -((-e) // ad)
            xa = -X * qa + (Yr * wcA_hi if Yr >= 0 else Yr * wcA_lo)
            xb = -X * qb + (-Yr * zcB_lo if Yr >= 0 else -Yr * zcB_hi)
            ea = early_up(kap, -X * S, Eu)
            sa, sb = A.sup(xa, Eu), B.sup(xb, Eu)
            H = max(ea, sa, sb, 1)
            lam = min(S2 // H, lam_cap * S)
            rays.append((lam, lam * X, ea, sa, sb, xa, xb, Eu))
        N = 0
        for i in range(1, len(rays)):
            lp, mp = rays[i - 1][0], rays[i - 1][1]
            lam, m = rays[i][0], rays[i][1]
            N += (fan.dets[i - 1] * lp * lam // S) * (mp * mp + mp * m + m * m) // S2
        if N > 8 * M:
            return N - 8 * M
        if fA is None and fB is None:
            continue
        # linear coefficients (all >= 0, rounded down):
        # gain_i = d (lam'_i - lam_i) lam_o (3 m_i^2 + 2 m_i m_o + m_o^2) / S^3
        deficit = 8 * M - N + 1                      # need gains >= deficit for N5 > 8M
        if SKIP_FRAC and deficit * SKIP_FRAC > N:    # skipping an attempt is always sound
            continue
        best = {'A': 0, 'B': 0}
        failed = False
        for arm, fif in (('A', fA), ('B', fB)):     # A has the few intervals: its min first
            if fif is None:
                continue
            piv = A if arm == 'A' else B
            other_min = best['A'] if arm == 'B' else None
            mins = None
            for I in range(len(fif.iv)):
                tot = 0
                for i, (lam, m, ea, sa, sb, xa, xb, Eu) in enumerate(rays):
                    own = 'A' if sa >= sb else 'B'
                    if own != arm:
                        continue
                    if arm == 'A':
                        s_new = min(sa, ref_sup(piv, fif, xa, Eu, I)); Hn = max(ea, s_new, sb, 1)
                    else:
                        s_new = min(sb, ref_sup(piv, fif, xb, Eu, I)); Hn = max(ea, sa, s_new, 1)
                    lam_n = min(S2 // Hn, lam_cap * S)
                    dl = lam_n - lam
                    if dl <= 0:
                        continue
                    for o in (i - 1, i + 1):
                        if 0 <= o < len(rays):
                            d = fan.dets[min(i, o)]
                            lo_, mo = rays[o][0], rays[o][1]
                            tot += (d * dl * lo_ // S) * (3 * m * m + 2 * m * mo + mo * mo) // S2
                mins = tot if mins is None else min(mins, tot)
                # exact early exit: the minimum can only decrease; once A's min plus this arm's
                # current min is below the deficit the attempt fails (unless CHECK wants all)
                if CHECK is None and other_min is not None and other_min + mins < deficit:
                    failed = True
                    break
            best[arm] = mins or 0
            if failed:
                break
        if failed:
            continue
        N5 = N + best['A'] + best['B']
        if CHECK is not None:                    # diagnostics: direct recomputation over all pairs
            CHECK.append((N, best['A'] + best['B'], _direct_min(A, B, fA, fB, rays, fan, lam_cap)))
        if DEBUG:
            DEBUG.append((an, ad, N / S, 8 * M / S, best['A'] / S, best['B'] / S))
        if stat is not None and best['A'] + best['B'] > 0:
            stat['fifth'] = stat.get('fifth', 0) + 1
        if N5 > 8 * M:
            return N5 - 8 * M
    return None


# ---------------------------------------------------------------- c27four.md:61-103 (README C7)
def incl_prep2(p, rho0, slo, shi, clo, chi, an, ad, other1_lo, bad=None):
    """Stronger inclined-section triangle for a SECOND pivot p = r n, n = u e + w(cD + sE), whose
    predecessor q1 lies in the ball of diameter [0, e]; z = 2r - u = rho - u(1 - rho) (rho = 2r/(1+u)
    >= rho0), delta = sqrt(1 - z^2).  Hypotheses: u >= 0, r > u, z > 0, w c > delta.
    Crossing: |D0 - E0 Delta| <= F Delta, F = c sqrt(w^2 - delta^2)/(w delta);
    ordinate: Y with w c Y - delta sqrt(Y^2 + alpha^2) >= (2(r - u) - w s alpha)_+.
    Returns None or (x0, Y, H1_lo), as tpk.incl_prep."""
    c0, c1 = p.arc.c0, p.arc.c1
    wlo, whi = p.arc.slo, p.arc.shi
    rlo, rhi = p.rlo, p.rhi
    if c0 < 0 or wlo <= 0 or clo <= 0 or rlo <= c1 or other1_lo < 0:
        return None
    zlo = rho0 - mulu(c1, S - rho0)
    if zlo <= 0:
        return None
    zlo = min(zlo, S)
    dup = sqrt_up(S - muld(zlo, zlo))                      # delta (upper)
    if bad == 'delta0':
        dup = 0
    wc = muld(wlo, clo)                                     # w c (lower)
    if wc <= dup:
        return None
    al_lo = an * S // ad
    al_hi = -((-an * S) // ad)
    # ordinate
    d = 2 * (rhi - c0) - muld(muld(wlo, slo), al_lo)
    d = max(d, 0)
    den = muld(wc, wc) - mulu(dup, dup)
    if den <= 0:
        return None
    num = mulu(wc, d) + mulu(dup, sqrt_up(mulu(d, d) + mulu(mulu(al_hi, al_hi), den)))
    Y = divu(num, den)
    for _ in range(8):                                      # exact check of the defining inequality
        if muld(wc, Y) - mulu(dup, sqrt_up(mulu(Y, Y) + mulu(al_hi, al_hi))) >= d:
            break
        Y += Y // 10 ** 9 + 2
    else:
        return None
    if bad == 'ynum':
        Y = Y * 9 // 10
    # crossing with F = c sqrt(w^2 - delta^2)/(w delta)
    if dup == 0:
        return None
    q = muld(wlo, wlo) - mulu(dup, dup)
    if q <= 0:
        return None
    Flo = divd(muld(clo, sqd(q)), mulu(whi, dup))
    uw = divu(c1, wlo)
    E0lo = al_lo + muld(slo, divd(c0, whi)); E0hi = al_hi + mulu(shi, uw)
    D0lo = muld(slo, wlo) - mulu(al_hi, c1); D0hi = mulu(shi, whi) - muld(al_lo, c0)
    if Flo <= E0hi:
        return None
    dl = 0
    if D0hi > 0:
        dl = max(dl, divu(D0hi, Flo + E0lo))
    if D0lo < 0:
        dl = max(dl, divu(-D0lo, Flo - E0hi))
    if bad == 'x0':
        dl = 0
    x0 = divu(c1 + dl, rlo)
    if x0 >= S:
        return None
    H1 = _line1_lo(p, clo, chi, shi, an, ad)
    if H1 <= Y:
        return None
    return (x0, Y, H1)


def incl_gain2(p, rho0, slo, shi, clo, chi, an, ad, other1_lo):
    pr = incl_prep2(p, rho0, slo, shi, clo, chi, an, ad, other1_lo)
    if pr is None:
        return 0
    x0, Y, H1 = pr
    return ((S - x0) * (H1 - Y) * (x0 * x0 + 2 * x0 * S + 3 * S2)) // (S2 * S)


def _direct_min(A, B, fA, fB, rays, fan, lam_cap):
    """min over all (I_A, I_B) of the fan sum recomputed exactly with the refined support of each
    ray's owner (no linearisation); used only by the fifthgain.py check (must be >= N + gains)."""
    best = None
    IA = range(len(fA.iv)) if fA else [None]
    IB = range(len(fB.iv)) if fB else [None]
    for ia in IA:
        for ib in IB:
            lams = []
            for (lam, m, ea, sa, sb, xa, xb, Eu) in rays:
                if sa >= sb and ia is not None:
                    sa = min(sa, ref_sup(A, fA, xa, Eu, ia))
                elif sa < sb and ib is not None:
                    sb = min(sb, ref_sup(B, fB, xb, Eu, ib))
                lams.append(min(S2 // max(ea, sa, sb, 1), lam_cap * S))
            N = 0
            for i in range(1, len(rays)):
                Xp = rays[i - 1][1] // rays[i - 1][0]; Xq = rays[i][1] // rays[i][0]
                lp, lq = lams[i - 1], lams[i]
                mp, mq = lp * Xp, lq * Xq
                N += (fan.dets[i - 1] * lp * lq // S) * (mp * mp + mp * mq + mq * mq) // S2
            best = N if best is None else min(best, N)
    return best
