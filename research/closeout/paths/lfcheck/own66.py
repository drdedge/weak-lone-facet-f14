"""own66: the decisive form of the 6+6 sandwich test (MAPPING66.md, section "Decisive test").

map66.py let every grid entry compete and capped l by Lemma 6.2.  Here each arm's OWN entry is
located from the body's geometry, as the archive's text prescribes ([M6]-[M8] in MAPPING66.md):
  [M6] grid point: x4 = -cot(theta_4), y = -cot(theta_5) of the arm's poles 4 and 5, multilinear
       weights on the (X, Y) node grid (x clamped to [-.45, 1.55]; y outside [0, 1.2] uses the
       front / rear tail rows), together with the (b, kappa) corner weights;
  [M7] pole-6 row: the chord(s) the archive sanctions for the pole's actual slope (first chord
       if slope >= its slope, last chord if slope <= its slope, else every bracketing adjacent pair
       mixed to that slope; all 17 chords if pole 6 is not on this end);
  [M8] pole-5 bit from the physical assignment (only matters at y-nodes above .52); tip side and
       j from the tips, as in map66.
The body's record is the sum of the two arms' interpolated entries, and it is compared with the
body's EXACT quantities: M, N, N_sigma (twosided_eval, Fractions) and the exact trial functional
L_sigma of the archive's own plan on that sign (cells of ../lf66/sixw.py, rank weights enclosed
at 2^-100, twosided_eval.int_t_min / edge_integral).  Only the shear lambda and with it the
physical assignment come from floats.

Our code only; the archive is data.  usage (numpy needed, from a temporary directory):
  python -IB -u own66.py ZIP PATHS [--scale-m X] [--scale-n X] [--scale-l X] [--out FILE]
"""
import sys, json, time
from fractions import Fraction as Fr
from collections import defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(sys.argv[2]) / 'lfcheck'))
import map66 as M                     # noqa: E402  (parses ZIP, PATHS and the --scale-* options)
S, P, te, sixw, np, V = M.S, M.P, M.te, M.sixw, M.np, M.V
OUT = sys.argv[sys.argv.index('--out') + 1] if '--out' in sys.argv else 'own66.json'
NX, NY = len(P.X), len(P.Y)
SM, SN, SL = Fr(M.SCALE_M), Fr(M.SCALE_N), Fr(M.SCALE_L)


# ------------------------------------------------------------------ exact trial functional

_PLAN = {}


def plan_geom(i):
    """cells with enclosed rank weights, and every edge with its enclosed jump (sixw.weights)."""
    if i in _PLAN:
        return _PLAN[i]
    use, poly, bd, R, end = sixw.cells(i)
    cells, edges, old = [], defaultdict(lambda: [Fr(0), Fr(0)]), Fr(0)
    for plane, pts, mm in use:
        a, b = sixw.enclose_sqrt(old ** 3)
        old += mm
        c, d = sixw.enclose_sqrt(old ** 3)
        Lw, Hw = (c - b) / mm, (d - a) / mm
        cells.append((pts, Lw, Hw))
        for u, v in zip(pts, pts[1:] + pts[:1]):
            x, y = u; t, e = v
            if x == t or y == e == 0:
                continue
            if x < t:
                ed = edges[x, y, t, e]; ed[0] += Lw; ed[1] += Hw
            else:
                ed = edges[t, e, x, y]; ed[0] -= Hw; ed[1] -= Lw
    a, b = sixw.enclose_sqrt(R)
    for u in bd:
        ed = edges[u]; ed[0] += 3 * a / 2; ed[1] += 3 * b / 2
    assert all(lo > 0 for lo, hi in edges.values()), 'nonpositive jump'
    _PLAN[i] = (cells, dict(edges))
    return _PLAN[i]


def L_exact(Rx, assign, i):
    """[lo, hi] enclosure of the trial functional L_sigma = L_1 + L_2 of plan i (both ends)."""
    cells, edges = plan_geom(i)
    lo = hi = Fr(0)
    for end in (1, 2):
        aff = te.end_affines(Rx, end, assign)
        for pts, Lw, Hw in cells:
            I = te.int_t_min(pts, aff)
            lo += min(Lw * I, Hw * I); hi += max(Lw * I, Hw * I)
        for (x, y, t, e), (wl, wh) in edges.items():
            J = te.edge_integral((x, y), (t, e), aff)
            lo += min(wl * J, wh * J); hi += max(wl * J, wh * J)
    return lo, hi


def L_archive_quad(Rx, assign, i):
    """cross-check: the archive's own node quadrature of plan i (rec66.Quad on sixw.packed, the
    rule its records use) applied to the body's true rows, rounded to lower-bound integers (1e-6).
    It must come out a little BELOW L_exact (the rule is a lower bound for a concave f).
    Rows with H >= 49 (nearly parallel to the chord) are left out; reported."""
    from math import floor as fl, ceil as ce
    quad = M.plans()[i][0]
    tot, dropped = 0, 0
    for end in (1, 2):
        rows = []
        for al, be, ga in te.end_affines(Rx, end, assign):
            if al >= 49:
                dropped += 1
                continue
            rows.append((fl(al * 10 ** 6), fl(be * 10 ** 6), ce(-ga * 10 ** 6)))
        ent = np.array([[rows[0]] * 3], dtype=np.int64)
        tot += M.R66.Quad.to_units(quad.integrate(rows, ent))[0]
    return Fr(tot, V), dropped


# ------------------------------------------------------------------ the arm's own entry

def node_weights(grid, v):
    if v <= grid[0]:
        return [(0, Fr(1))]
    if v >= grid[-1]:
        return [(len(grid) - 1, Fr(1))]
    for i in range(len(grid) - 1):
        if grid[i] <= v <= grid[i + 1]:
            w = (v - grid[i]) / (grid[i + 1] - grid[i])
            return [(i, 1 - w), (i + 1, w)] if 0 < w < 1 else [(i if w == 0 else i + 1, Fr(1))]


def mcot(Qx, e, j):
    """-cot of the polar angle of pole j from e (exact for the float-rounded body)."""
    q = Qx[j]
    d = sum(a * b for a, b in zip(q, e))
    r2 = sum(a * a for a in q)
    return -d / Fr(_sqrt(r2 - d * d))


def _sqrt(x):
    return Fr(float(x) ** 0.5)  # only feeds grid weights (the archive's grid is fine-grained)


def own_entries(B, nm, Rx, Qx, ex, Jx, Kx, cl, band, sd):
    """the sanctioned own entries of arm nm: list of (label, orientation, vector in body order)."""
    a = B['arms'][nm]
    path = B['fr']['Lpath'] if nm == 'L' else B['fr']['Spath']
    p4, p5, p6 = path[3], path[4], path[5]
    endi = a['end']
    x4 = 1000 * mcot(Qx, ex, p4); y5 = 1000 * mcot(Qx, ex, p5)
    xw = node_weights(P.X, x4)
    if y5 < 0:
        gw = [(NX * NY + xi, w) for xi, w in xw]; ytag = 'front tail'
    elif y5 > 1200:
        gw = [(NX * NY + NX + xi, w) for xi, w in xw]; ytag = 'rear tail'
    else:
        gw = [(xi * NY + yi, wx * wy) for xi, wx in xw for yi, wy in node_weights(P.Y, y5)]
        ytag = 'grid'
    ynodes_hi = ytag == 'grid' and any(P.Y[g % NY] > 520 for g, _ in gw)
    corners = [(M.corner(band, b, k), w) for (b, k), w in cl['weights'].items() if w]
    # pole 6 line in this arm's frame: ordinate (1 + t q.J)/|q.K| at x = -t, slope d_6 (units 1e-6)
    on_end = Rx.end[p6] == endi
    slope6 = 10 ** 6 * Rx.d[p6] if on_end else None
    s = [sum(w * wg * int(c['row6'][g * 19 + j, 1]) for c, w in corners for g, wg in gw) for j in range(19)]
    if not on_end:
        combos = [({j: Fr(1)}, 'virtual chord %d' % j) for j in range(17)]
    elif te.reference(Rx, endi) == p6:
        raise SystemExit('pole 6 is the reference row of its end: the atom rule [M7] is not implemented')
    else:
        combos = []
        if slope6 >= s[0]:
            combos.append(({0: Fr(1)}, 'first chord'))
        if slope6 <= s[16]:
            combos.append(({16: Fr(1)}, 'last chord'))
        for j in range(16):
            if s[j] != s[j + 1] and (s[j] - slope6) * (s[j + 1] - slope6) <= 0:
                w = (slope6 - s[j + 1]) / (s[j] - s[j + 1])
                combos.append(({j: w, j + 1: 1 - w}, 'chords %d,%d' % (j, j + 1)))
    # orientation, j, pole-5 bit
    out = []
    tips = {k: B['arms'][k]['tip'] for k in ('L', 'S')}
    other = 'S' if nm == 'L' else 'L'

    def on(sg, j):
        return bool(sd[sg]['assign'].get(j, False))
    tp, tm = on(1, tips[nm]), on(-1, tips[nm])
    orients = ['id', 'swap'] if (tp and tm) else (['swap'] if tp else ['id'])
    for o in orients:
        sp = 1 if o == 'id' else -1
        js = ([1] if on(sp, tips[other]) else []) + ([0] if on(-sp, tips[other]) else [])
        if Rx.end[p5] != endi or not ynodes_hi:
            masks = [0, 1] if ynodes_hi else [0]
        else:
            masks = ([1] if on(sp, p5) else []) + ([0] if on(-sp, p5) else [])
        for j in js:
            for mask in masks:
                blk = M.BLOCKS.index((mask, j))
                for cw, lab in combos:
                    v = [Fr(0)] * 4
                    for c, w in corners:
                        Z = c['Z']; base = blk * c['nid']
                        for g, wg in gw:
                            for jr, wj in cw.items():
                                row = Z[base + g * 19 + jr]
                                for col in range(4):
                                    v[col] += w * wg * wj * int(row[col])
                    v = [x / V * (SN if col % 2 == 0 else SL) for col, x in enumerate(v)]
                    if o == 'swap':
                        v = [v[2], v[3], v[0], v[1]]
                    out.append(dict(label='%s, j=%d, pole-5 bit %d, %s' % (o, j, mask, lab), o=o, j=j,
                                    mask=mask, vec=v))
    geo = dict(x4=float(x4) / 1000, y5=float(y5) / 1000, ytag=ytag, pole6_on_end=on_end,
               slope6=None if slope6 is None else float(slope6) / 10 ** 6,
               chord_slopes=[float(x) / 10 ** 6 for x in s[:17]], combos=[lab for _, lab in combos])
    return out, geo


# ------------------------------------------------------------------ driver

def main():
    t0 = time.time()
    bodies = [b for b in S.kkt_thin() + S.kkt_thin(repair=True) if '6+6' in b['name']]
    res = []
    for body in bodies:
        tb = time.time()
        B = M.body_side(body)
        fr = B['fr']
        Qx = [[Fr(x) for x in q] for q in S.normalised(body)['Q']]
        ex = [Fr(x) for x in fr['e']]; Jx = [Fr(x) for x in fr['J']]; Kx = [Fr(x) for x in fr['K']]
        Rx = te.Rows(Qx, Jx, Kx, te.cross(Jx, Kx), eps=Fr(M.EPS))
        Mt, Nt = B['M'], B['N']
        print('=' * 100)
        print('%s   M = %.7f  N = %.7f' % (B['name'], float(Mt), float(Nt)), flush=True)
        cells = {}
        for nm in ('L', 'S'):
            a = B['arms'][nm]
            cl = M.cell_of(B['s'], a['b'], a['k'])
            assert cl is not None
            band = cl['bands'][0]
            mm = sum(w * M.corner(band, b, k)['m'] for (b, k), w in cl['weights'].items()) / V * SM
            nb = sum(w * M.corner(band, b, k)['n'] for (b, k), w in cl['weights'].items()) / V * SN
            cells[nm] = (cl, band, mm, nb)
            print('  arm %s: m %.7f >= M_arm %.7f %s;  b-bound %.7f <= N_arm %.7f %s'
                  % (nm, float(mm), float(a['M']), mm >= a['M'], float(nb), float(a['N213']), nb <= a['N213']))
        msum = cells['L'][2] + cells['S'][2]; nsum = cells['L'][3] + cells['S'][3]
        print('  sums: m %.7f >= M %s;  b %.7f <= N %s' % (float(msum), msum >= Mt, float(nsum), nsum <= Nt))
        out = dict(name=B['name'], M=float(Mt), N=float(Nt), m_sum=float(msum), b_sum=float(nsum),
                   m_ok=bool(msum >= Mt), b_ok=bool(nsum <= Nt),
                   arm_ok={nm: [bool(cells[nm][2] >= B['arms'][nm]['M']), bool(cells[nm][3] <= B['arms'][nm]['N213'])]
                           for nm in cells}, lams=[])
        for L in B['lams']:
            sd = L['sides']
            ent, geo = {}, {}
            for nm in ('L', 'S'):
                cl, band, _, _ = cells[nm]
                ent[nm], geo[nm] = own_entries(B, nm, Rx, Qx, ex, Jx, Kx, cl, band, sd)
                g = geo[nm]
                print('  lambda %+.6f arm %s: x4 = %.5f, y5 = %.5f (%s); pole 6 %s, slope %s; pole-6 rows: %s'
                      % (L['lam'], nm, g['x4'], g['y5'], g['ytag'], 'on this end' if g['pole6_on_end'] else 'NOT on this end',
                         'n/a' if g['slope6'] is None else '%.6f' % g['slope6'], '; '.join(g['combos'])))
            tips = [B['arms'][nm]['tip'] for nm in ('L', 'S')]
            plan = {sg: sum(1 for tp in tips if sd[sg]['assign'].get(tp, False)) for sg in (1, -1)}
            assert plan[1] + plan[-1] == 2, ('a tip on both signs or on neither', plan)
            assert all(sd[sg]['N'] is not None for sg in (1, -1)), 'N_sigma infinite'
            Lx = {sg: L_exact(Rx, sd[sg]['assign'], plan[sg]) for sg in (1, -1)}
            Ns = {sg: sd[sg]['N'] for sg in (1, -1)}
            phi_true = S.score(float(Mt), float(Nt), (float(Ns[1]), float(Ns[-1])),
                               (float(Lx[1][0]), float(Lx[-1][0])))
            print('    targets: N+ %.7f  L+(plan %d) in [%.9f, %.9f]   N- %.7f  L-(plan %d) in [%.9f, %.9f]'
                  % (float(Ns[1]), plan[1], float(Lx[1][0]), float(Lx[1][1]),
                     float(Ns[-1]), plan[-1], float(Lx[-1][0]), float(Lx[-1][1])))
            print('    score with the body\'s exact values and the archive\'s trials: %+.6f' % phi_true, flush=True)
            xq = {}
            for sg in (1, -1):
                qv, dr = L_archive_quad(Rx, sd[sg]['assign'], plan[sg])
                xq[sg] = float(qv)
                print('    cross-check sign %+d: archive quadrature of plan %d on the true rows %.9f <= L_exact %.9f %s'
                      ' (gap %.3e; %d near-parallel rows left out)'
                      % (sg, plan[sg], float(qv), float(Lx[sg][0]), qv <= Lx[sg][1], float(Lx[sg][0] - qv), dr))
            n_ok = n_bad = 0
            worst = None
            for eL in ent['L']:
                for eS in ent['S']:
                    v = [x + y for x, y in zip(eL['vec'], eS['vec'])]
                    chk = {'n+ <= N+': v[0] <= Ns[1], 'l+ <= L+': v[1] <= Lx[1][0],
                           'n- <= N-': v[2] <= Ns[-1], 'l- <= L-': v[3] <= Lx[-1][0]}
                    inv = v[1] > Lx[1][1] or v[3] > Lx[-1][1] or v[0] > Ns[1] or v[2] > Ns[-1]
                    sl = [float(Ns[1] - v[0]) / float(Ns[1]), float(Lx[1][0] - v[1]) / float(Lx[1][0]),
                          float(Ns[-1] - v[2]) / float(Ns[-1]), float(Lx[-1][0] - v[3]) / float(Lx[-1][0])]
                    sc = S.score(float(msum), float(nsum), (float(v[0]), float(v[2])), (float(v[1]), float(v[3])))
                    ok = all(chk.values())
                    n_ok += ok; n_bad += inv
                    if worst is None or min(sl) < worst[0]:
                        worst = (min(sl), eL['label'], eS['label'], sl, sc)
                    print('    L [%s] + S [%s]: n+ %.6f l+ %.6f n- %.6f l- %.6f | slack %s | %s | record score %+.6f'
                          % (eL['label'], eS['label'], *[float(x) for x in v],
                             ' '.join('%+.3e' % x for x in sl),
                             'PASS' if ok else ('INVALID' if inv else 'UNDECIDED (inside the enclosure)'), sc))
            print('    own-entry pairs: %d PASS, %d INVALID of %d; tightest relative slack %+.4e'
                  % (n_ok, n_bad, len(ent['L']) * len(ent['S']), worst[0]), flush=True)
            out['lams'].append(dict(lam=L['lam'], plan=plan, N=[float(Ns[1]), float(Ns[-1])],
                                    L=[[float(x) for x in Lx[1]], [float(x) for x in Lx[-1]]],
                                    L_archive_quad=[xq[1], xq[-1]], Phi_true=phi_true, geo=geo, pairs=len(ent['L']) * len(ent['S']),
                                    passed=n_ok, invalid=n_bad, worst=worst[:4], worst_score=worst[4]))
        ok = out['m_ok'] and out['b_ok'] and all(x['passed'] for x in out['lams'])
        out['verdict'] = 'record VALID on this body' if ok else 'record INVALID on this body'
        print('  VERDICT %s: m %s, b %s, own entries (n, l) %s' % (
            out['verdict'], 'ok' if out['m_ok'] else 'FAIL', 'ok' if out['b_ok'] else 'FAIL',
            'ok' if all(x['passed'] for x in out['lams']) else 'FAIL'))
        print('  (%.0f s)' % (time.time() - tb), flush=True)
        res.append(out)
    json.dump(res, open(OUT, 'w'), indent=1)
    print('wrote %s; total %.0f s' % (OUT, time.time() - t0))


if __name__ == '__main__':
    main()
