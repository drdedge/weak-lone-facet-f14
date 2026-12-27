"""Independent exact replay of the Lemma W wall times of nonstrict13 (audit; stdlib only).

Lemma W: a pole q lying m - 1 >= 1 weak steps after a pivot q0 = r0 n0, with q.K = 0, has
    -q.J <= r0 |X_h| C_m(n0 . X_h / |X_h|)   for every real h,  X_h = -J + h K,
so its wall time t_q = -1/(q.J) is at least 1 / min_h F(h).

Frame (as in nonstrict13 FIX_zero_rows.md 3.3, re-derived here): e = (1,0,0), D = (0,1,0),
w = (0,0,1); s = sqrt z, c = sqrt(1 - z); pivot direction n = (b, side*c, s)/g with g = sqrt(1+b^2)
(so n.e = b/g); J = e + beta s w, K = D - tau J.  Then X_h = -a J + h D with a = 1 + h tau,
|X_h|^2 = a^2 (1 + beta^2 z) + h^2 (J is orthogonal to D), n.X_h = (-a (b + beta z) + side h c)/g.
The pivot at chain position i has |q0| <= C_i(n.e) (the envelope from the root e, |e| = 1), and
lengths are in units of the pivot length factor k >= 1, so r0 <= C_i(b/g) is used at k = 1.

Arithmetic: lflib (this repo, lonefacet_reproof): fixed-point intervals rounded outward and the
exact integer Chebyshev upper bound of C_k.  Nothing from nonstrict13's code is used: our own box
split (adaptive bisection), our own choice of h (float golden section, then rounded to 1/4096;
any h is valid), our own C_k.

usage: python3 -IBS walltime_lflib.py [workers] [grid]
  default: adaptive split, stops refining a box once it clears its cutoff (a certificate);
  grid:    boxes of width .0025 in b and zmax/20 in z, each refined (up to 3 halvings) until its exact
           bound is within 5e-4 of the least float value at its centre and corners: values comparable
           with nonstrict13's.
Writes walltime_lflib.log (or walltime_lflib_grid.log) next to this file.
"""
import math, os, sys
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(os.path.dirname(HERE), 'lonefacet_reproof'))
from fractions import Fraction as Fr
import lflib as L

# name, beta, tau, pivot position i, b range, z max, envelope order m, side, [(b_lo, b_hi, cutoff)]
# Domains and cutoffs are those of nonstrict13 (taken from the preprint's text: A for this audit).
CASES = [
    ('6+6 pole 6 from pivot 2 (order 5), L', '.36', '0', 2, ('.10', '1.4'), '.0576', 5, +1, [('.10', '1.4', '2.32')]),
    ('6+6 pole 6 from pivot 2 (order 5), S', '.36', '0', 2, ('.10', '1.4'), '.0576', 5, -1, [('.10', '1.4', '2.32')]),
    ('6+6 pole 6 from pivot 3 (order 4), L', '.36', '0', 3, ('-.02', '1.3'), '.0576', 4, +1, [('-.02', '1.3', '2.32')]),
    ('6+6 pole 6 from pivot 3 (order 4), S', '.36', '0', 3, ('-.02', '1.3'), '.0576', 4, -1, [('-.02', '1.3', '2.32')]),
    ('5+7 L7 from L2 (order 6)', '.6', '.07', 2, ('.10', '.80'), '.08', 6, +1, [('.10', '.80', '2.14')]),
    ('5+7 L7 from L3 (order 5)', '.6', '.07', 3, ('-.14', '1.70'), '.08', 5, +1,
     [('-.14', '.80', '2.14'), ('.80', '1.70', '2.32')]),
    ('5+7 L6 from L2 (order 5)', '.6', '.07', 2, ('.10', '.80'), '.08', 5, +1, [('.10', '.80', '2.32')]),
    ('5+7 L6 from L3 (order 4)', '.6', '.07', 3, ('-.14', '1.70'), '.08', 4, +1, [('-.14', '1.70', '2.32')]),
    ('5+7 S5 from S2 (order 4)', '.6', '.07', 2, ('.08', '1.334'), '.08', 4, -1, [('.08', '1.334', '2.32')]),
    ('5+7 S5 from S3 (order 3)', '.6', '.07', 3, ('-.09', '1.62'), '.08', 3, -1, [('-.09', '1.62', '2.32')]),
    ('4+8 L8 from L2 (order 7)', '.6', '.16', 2, ('.10', '.895'), '.10', 7, +1,
     [('.10', '.20', '2.25'), ('.20', '.30', '2.19'), ('.30', '.40', '2.145'), ('.40', '.50', '2.09'),
      ('.50', '.60', '2.06'), ('.60', '.70', '2.04'), ('.70', '.895', '2.03')]),
    ('4+8 L8 from L3 (order 6)', '.6', '.16', 3, ('-.051', '1.101'), '.10', 6, +1, [('-.051', '1.101', '2.026')]),
    ('4+8 L7 from L2 (order 6)', '.6', '.16', 2, ('.10', '.895'), '.10', 6, +1, [('.10', '.895', '2.25')]),
    ('4+8 L7 from L3 (order 5)', '.6', '.16', 3, ('-.051', '1.101'), '.10', 5, +1, [('-.051', '1.101', '2.25')]),
    ('4+8 L6 from L2 (order 5)', '.6', '.16', 2, ('.10', '.895'), '.10', 5, +1, [('.10', '.895', '2.32')]),
    ('4+8 L6 from L3 (order 4)', '.6', '.16', 3, ('-.051', '1.101'), '.10', 4, +1, [('-.051', '1.101', '2.32')]),
    ('4+8 S4 from S2 (order 3)', '.6', '.16', 2, ('0', '1.334'), '.10', 3, -1, [('0', '1.334', '2.32')]),
    ('4+8 S4 from S3 (order 2)', '.6', '.16', 3, ('-.076', '1.334'), '.10', 2, -1, [('-.076', '1.334', '2.32')]),
]


def C_float(m, c):
    c = max(-1.0, min(1.0, c))
    return max(c, 0.0) if m == 1 else math.cos(math.acos(c) / m) ** m


def F_float(b, z, beta, tau, i, m, side, h):
    g = math.hypot(1, b)
    r = C_float(i, b / g)
    a = 1 + h * tau
    nx = math.sqrt(a * a * (1 + beta * beta * z) + h * h)
    return r * nx * C_float(m, (-a * (b + beta * z) + side * h * math.sqrt(1 - z)) / (g * nx))


def best_h(b, z, beta, tau, i, m, side):
    """float: an h near the minimiser of F at one point (coarse scan, then golden section)."""
    hs = [k / 20 for k in range(-80, 81)]
    h0 = min(hs, key=lambda h: F_float(b, z, beta, tau, i, m, side, h))
    lo, hi = h0 - 0.05, h0 + 0.05
    gr = (math.sqrt(5) - 1) / 2
    for _ in range(60):
        x1, x2 = hi - gr * (hi - lo), lo + gr * (hi - lo)
        if F_float(b, z, beta, tau, i, m, side, x1) < F_float(b, z, beta, tau, i, m, side, x2):
            hi = x2
        else:
            lo = x1
    return Fr(round((lo + hi) / 2 * 4096), 4096)


def F_hi(b0, b1, z0, z1, beta, tau, i, m, side, h):
    """exact upper bound of F(h) = C_i(b/g) |X_h| C_m(n.X_h/|X_h|) over the box (fixed h)."""
    B, Z = L.I(b0, b1), L.I(z0, z1)
    g = L.isqrt_iv(1 + B * B)
    Bh = L.I(b1)
    d_hi = (Bh / L.isqrt_iv(1 + Bh * Bh)).hi              # b/g is increasing in b
    r_hi = L.C_hi(i, d_hi)                               # C_i nondecreasing
    a = 1 + h * tau
    c = L.isqrt_iv(1 - Z)
    nx = L.isqrt_iv(a * a * (1 + beta * beta * Z) + h * h)
    num = -(a * (B + beta * Z)) + (side * h) * c
    cos_hi = (num / (g * nx)).hi
    return r_hi * nx.hi * L.C_hi(m, cos_hi)


def wall_box(args):
    """lower bound of the wall time on a box, refining (both axes) until it clears the cutoff or the
    depth limit; returns the least certified value over the refined pieces."""
    b0, b1, z0, z1, beta, tau, i, m, side, T, depth, tight = args
    bc, zc = float(b0 + b1) / 2, float(z0 + z1) / 2
    h = best_h(bc, zc, float(beta), float(tau), i, m, side)
    w = 1 / F_hi(b0, b1, z0, z1, beta, tau, i, m, side, h)
    if tight:      # refine until the exact bound is within 5e-4 of the least float value at the
        # centre and corners of the box (same h): the box bound is then nearly tight
        pts = [(bc, zc)] + [(float(x), float(y)) for x in (b0, b1) for y in (z0, z1)]
        wf = min(1 / F_float(x, y, float(beta), float(tau), i, m, side, float(h)) for x, y in pts)
        done = w > wf - 5e-4
    else:          # certificate: refine only until the box clears its cutoff
        done = w > T
    if done or depth == 0:
        return w, (b0, b1, z0, z1, h)
    bm, zm = (b0 + b1) / 2, (z0 + z1) / 2
    best = None
    for bb in ((b0, bm), (bm, b1)):
        for zz in ((z0, zm), (zm, z1)):
            r = wall_box((bb[0], bb[1], zz[0], zz[1], beta, tau, i, m, side, T, depth - 1, tight))
            if best is None or r[0] < best[0]:
                best = r
    return best


PIVOT_RANGES = {   # tree: (beta, tau, zmax, long-arm b ranges, short-arm b ranges), pivots at 2 and 3
    '6+6': ('.36', '0', '.0576', [('.10', '1.4'), ('-.02', '1.3')], [('.10', '1.4'), ('-.02', '1.3')]),
    '5+7': ('.6', '.07', '.08', [('.10', '.80'), ('-.14', '1.70')], [('.08', '1.334'), ('-.09', '1.62')]),
    '4+8': ('.6', '.16', '.10', [('.10', '.895'), ('-.051', '1.101')], [('0', '1.334'), ('-.076', '1.334')]),
}


def extras():
    """exact checks of the two hand arguments that go with Lemma W (P, verified here in rationals):
    (1) prefix poles.  A child q of e lies in the ball of diameter [0, e]: -q.J <= (|J| - 1)/2.  A
        grandchild q of p (p a child of e): -q.J <= (-p.J + |p||J|)/2 <= (|J|^2/4 + beta sqrt z /2)/2,
        because, with phi the angle of p from e and delta the angle of J from e (tan delta =
        beta sqrt z), |p| <= cos phi and -p.J + |p||J| <= |J| cos phi (1 - cos(phi + delta))
        <= |J| (1/(4 cos delta) + sin(delta)/2) = |J|^2/4 + beta sqrt z/2.
    (2) pivots are never zero rows: g n.K = side c - tau (b + beta z) is > 0 on the long arm and
        < 0 on the short arm over the whole pivot domain (c = sqrt(1 - z) >= sqrt(1 - zmax))."""
    lines, ok = [], True
    for tree, (beta, tau, zmax, longr, shortr) in PIVOT_RANGES.items():
        beta, tau, zmax = Fr(beta), Fr(tau), Fr(zmax)
        J2 = 1 + beta * beta * zmax                     # |J|^2 at its largest
        Jhi = L.sqrt_hi(J2)
        child = 2 / (Jhi - 1) if Jhi > 1 else None
        grand = 2 / (J2 / 4 + beta * L.sqrt_hi(zmax) / 2)
        c_lo = L.sqrt_lo(1 - zmax)
        long_min = min(c_lo - tau * (Fr(hi) + beta * zmax) for lo, hi in longr)
        short_max = max(-c_lo - tau * Fr(lo) for lo, hi in shortr)   # -c - tau(b + beta z) <= this
        good = grand > Fr('2.32') and (child is None or child > Fr('2.32')) and long_min > 0 and short_max < 0
        ok &= good
        lines.append(f'{tree}: prefix walls: child >= {float(child) if child else float("inf"):.2f}, '
                     f'grandchild >= {float(grand):.4f} (largest cutoff 2.32); pivot g n.K >= {float(long_min):.4f} '
                     f'(long), <= {float(short_max):.4f} (short)  {"ok" if good else "FAIL"}')
    return lines, ok


def main():
    if len(sys.argv) > 1 and sys.argv[1] == 'extras':
        lines, ok = extras()
        print('\n'.join(lines + [f'extras all ok: {ok}']))
        with open(os.path.join(HERE, 'walltime_extras.log'), 'w', encoding='utf-8') as f:
            f.write('\n'.join(lines + [f'extras all ok: {ok}']) + '\n')
        return 0 if ok else 1
    workers = int(sys.argv[1]) if len(sys.argv) > 1 else 1
    grid = len(sys.argv) > 2 and sys.argv[2] == 'grid'
    jobs, meta = [], []
    NB, NZ, DEPTH = 160, 8, 4
    for name, beta, tau, i, br, zmax, m, side, cuts in CASES:
        beta, tau, zmax = Fr(beta), Fr(tau), Fr(zmax)
        for lo, hi, T in cuts:
            lo, hi, T = Fr(lo), Fr(hi), Fr(T)
            if grid:
                NB, NZ, DEPTH = max(1, round((hi - lo) / Fr(1, 400))), 20, 3
            for a in range(NB):
                for q in range(NZ):
                    jobs.append((lo + (hi - lo) * Fr(a, NB), lo + (hi - lo) * Fr(a + 1, NB),
                                 zmax * Fr(q, NZ), zmax * Fr(q + 1, NZ), beta, tau, i, m, side, T, DEPTH, grid))
                    meta.append((name, lo, hi, T))
    if workers > 1:
        from multiprocessing import Pool
        with Pool(workers) as p:
            res = p.map(wall_box, jobs, chunksize=16)
    else:
        res = [wall_box(j) for j in jobs]
    out, allok = {}, True
    for (name, lo, hi, T), (w, where) in zip(meta, res):
        key = (name, lo, hi, T)
        if key not in out or w < out[key][0]:
            out[key] = (w, where)
    lines = [f'# Lemma W wall times, exact (lflib), boxes .0025 x zmax/20 refined (up to 3 halvings) to within 5e-4 of the float value' if grid else
             f'# Lemma W wall times, exact (lflib), grid {NB} x {NZ} per cutoff interval, '
             f'refined up to {DEPTH} halvings where a box does not clear its cutoff']
    for (name, lo, hi, T), (w, where) in out.items():
        ok = w > T
        allok &= ok
        lines.append(f'{name}: b in [{float(lo):.3f}, {float(hi):.3f}]  wall >= {float(w):.5f}  cutoff {float(T)}  '
                     f'margin {float(w - T):+.5f}  {"ok" if ok else "FAIL"}  (least at b [{float(where[0]):.4f},'
                     f'{float(where[1]):.4f}], z [{float(where[2]):.4f},{float(where[3]):.4f}], h {float(where[4]):.4f})')
    lines.append(f'all strictly above their cutoffs: {allok}')
    text = '\n'.join(lines)
    print(text)
    with open(os.path.join(HERE, 'walltime_lflib_grid.log' if grid else 'walltime_lflib.log'), 'w', encoding='utf-8') as f:
        f.write(text + '\n')
    return 0 if allok else 1


if __name__ == '__main__':
    sys.exit(main())
