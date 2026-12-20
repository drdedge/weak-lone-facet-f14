"""map66: T3a for the 6+6 arm.  Map the archive's per-arm (s, b, k) records onto the sandwich's
whole bodies, and test the records on them.

Our code only.  The archive is read as DATA (zipfile, json, numpy.load(allow_pickle=False)), never
imported or run.  Reused, unchanged, from our own folders:
  ../lf66/rec66.py   load, ids_for, Quad, pareto, score_int (record rebuild, 741/741 bit for bit)
  ../lf66/sixw.py    the three six_weights trial plans
  ../lfread/proto66.py  common rows, entries, scale P(b), grids
  ../sandwich/sandwich.py (+ ../twosided)  the bodies, the frame, the true quantities
The convention mapping is written out in MAPPING66.md; the numbers in [] below refer to it.

usage (from a temporary directory, with a Python that has numpy):
  python -IB map66.py ZIP PATHS [--scale-m X] [--scale-n X] [--scale-l X] [--out FILE]
    ZIP    the verified proof-data.zip
    PATHS  research/closeout/paths
    --scale-*  negative controls: tamper the archive's records (m, the n columns and the b-bound,
               the l columns) by the factor X before the test
"""
import sys, json, math, time
from fractions import Fraction as Fr
from math import ceil, floor, sqrt
from pathlib import Path

ZIP, PATHS = sys.argv[1], Path(sys.argv[2])


def opt(name, default=1.0):
    return float(sys.argv[sys.argv.index(name) + 1]) if name in sys.argv else default


# controls (tampered archive records): multiply the record's m, its n columns or its l columns
SCALE_M, SCALE_N, SCALE_L = opt('--scale-m'), opt('--scale-n'), opt('--scale-l')
OUT = sys.argv[sys.argv.index('--out') + 1] if '--out' in sys.argv else 'map66.json'
for sub in ('sandwich', 'lf66', 'lfread', 'lonefacet_reproof'):
    sys.path.insert(0, str(PATHS / sub))
import numpy as np                      # noqa: E402
import sandwich as S                    # noqa: E402
import proto66 as P                     # noqa: E402
import sixw                             # noqa: E402
import rec66 as R66                     # noqa: E402
te = S.te
V = 10 ** 7
EPS = 1e-12                             # |q.K| below this counts as a zero row (both row sets)


# ------------------------------------------------------------------ archive side [M3, M4]

PLANS = {}


def plans():
    if not PLANS:
        for i in range(3):
            mixed, ax, info = sixw.packed(i)
            PLANS[i] = (R66.Quad(mixed), R66.Quad(ax), info['end'])
        PLANS['cut'] = R66.Quad(sixw.pack_axial(sixw.axial_weights(Fr('2.13'), 80)))
    return PLANS


_LOAD, _CORNER = {}, {}


def corner(s, b, k):
    """the archive's record at node (s-band, b, k): stored m and n, and every entry
    (mask, j, id) with its four columns (n+, l+, n-, l-) before Pareto reduction
    (rec66.py:184-222, transfer included).  Integrity: n, front count and sc equal the stored ones."""
    key = (s, b, k)
    if key in _CORNER:
        return _CORNER[key]
    if s not in _LOAD:
        _LOAD[s] = R66.load(ZIP, s)
    rec, cert, data = _LOAD[s]
    t = P.S[P.S.index(s) + 1]
    r = [x for x in rec if x[2] == b and x[3] == k]
    assert len(r) == 1, key
    r = r[0]
    m = r[4]
    W = plans()
    tails = {(x[0], x[1], x[2]): (x[3], x[4]) for x in cert[3]}
    common = [(h, d, h) for h, d in P.common_rows(s, t, b, k)]
    ent2 = P.entries(data[P.B.index(b)], t, b, tails[s, t, b], k)
    ids = R66.ids_for(P)
    A = np.empty((len(ent2), 3, 3), dtype=np.int64)
    A[:, :, :2] = ent2
    A[:, :, 2] = ent2[:, :, 0]
    Rr = ceil(Fr(k * P.scale(b), 1000) / P.down(1 - Fr(t, 1000) ** 2))

    def make(mask):
        z = A.copy(); a = A.copy()
        for bit, off in [(1, ids[:, 1] > 520), (2, ids[:, 2] < 17)]:
            if mask & bit:
                continue
            z[off, bit, 2] = Rr
            if bit == 1:
                bd = ids[:, 1] == 520
                z[bd, bit, 2] = np.maximum(Rr, z[bd, bit, 2])
            a[off, bit, 0] = common[0][0]; a[off, bit, 1] = common[0][1]; a[off, bit, 2] = common[0][2]
        return z, a
    nb = min(R66.Quad.to_units(W['cut'].integrate19(common, make(3)[1])))
    vals = {}
    for mask in range(4):
        Zm, A0 = make(mask)
        for j in (0, 1):
            i = j + (mask >> 1)
            vals[mask, j] = (R66.Quad.to_units(W[i][1].integrate19(common, A0)),
                             R66.Quad.to_units(W[i][0].integrate19(common, Zm)))
    blocks, meta, count, sc = [], [], 0, None
    for mask in range(2):
        for j in (0, 1):
            a = vals[mask, j]; c = vals[3 - mask, 1 - j]
            z = np.array([a[0], a[1], c[0], c[1]], dtype=np.int64).T
            z += j * V * np.array([-7, -4, 7, 4], dtype=np.int64)
            fr_ = R66.pareto(z)
            count += len(fr_)
            for f in fr_:
                v = R66.score_int(m, int(z[f, 0]), int(z[f, 1])) + R66.score_int(m, int(z[f, 2]), int(z[f, 3]))
                sc = v if sc is None else max(sc, v)
            blocks.append(z)
            meta.append((mask, j, 'plans +%d -%d' % (j, 2 - j)))
    assert nb == r[5], ('n', key, nb, r[5])
    assert count == r[6], ('count', key, count, r[6])
    assert sc == r[8], ('sc', key, sc, r[8])
    out = dict(m=m, n=nb, g=r[7], sc=r[8], Z=np.concatenate(blocks), meta=meta, nid=len(ids),
               ends={i: W[i][2] for i in range(3)}, row6=ent2[:, 2, :].copy(), t=t)
    _CORNER[key] = out
    return out


def cell_of(s, b, k):
    """[M3] the archive cells containing the arm parameters (s, b, k): s-bands containing s
    (both, on a boundary), the b-interval and k-interval, and the bilinear weights."""
    s3, b3, k3 = 1000 * s, 1000 * b, 1000 * k
    bands = [P.S[i] for i in range(len(P.S) - 1) if P.S[i] <= s3 <= P.S[i + 1]]
    if not (100 <= b3 <= 1000 and 1000 <= k3 <= 1255) or not bands:
        return None
    b0 = min(950, 100 + 50 * int((b3 - 100) // 50)); b1 = b0 + 50
    k0, k1 = (1000, 1018) if k3 <= 1018 else (1018, 1255)
    wb = Fr(b3 - b0) / (b1 - b0); wk = Fr(k3 - k0) / (k1 - k0)
    W = {(b0, k0): (1 - wb) * (1 - wk), (b1, k0): wb * (1 - wk),
         (b0, k1): (1 - wb) * wk, (b1, k1): wb * wk}
    return dict(bands=bands, b=(b0, b1), k=(k0, k1), weights=W)


def scale_at(b):
    """[M2] P(b), affine between the b-nodes (proto66.scale, units 1e-6)."""
    b3 = 1000 * b
    b0 = min(950, 100 + 50 * int((b3 - 100) // 50)); b1 = b0 + 50
    w = (b3 - b0) / 50
    return ((1 - w) * P.scale(b0) + w * P.scale(b1)) / 10 ** 6


# ------------------------------------------------------------------ body side [M1, M5]

def signed_moment(lines, T):
    """12 int_0^T t^2 min_j (a_j + k_j t) dt, signed, exact in the number type."""
    tot = 0
    for t0, t1, a, k in te.min_pieces(lines, 0, T):
        tot += a * (t1 ** 3 - t0 ** 3) / 3 + k * (t1 ** 4 - t0 ** 4) / 4
    return 12 * tot


def body_side(body):
    body = S.normalised(body)
    Q = body['Q']
    fr = S.build_frame(body, '6+6')
    assert fr['pl'] == 2 and fr['ps'] == 2, 'not a pivot-2 body'
    Rf = S.make_rows(Q, fr['J'], fr['K'])
    Qx = [[Fr(x) for x in q] for q in Q]
    Jx = [Fr(x) for x in fr['J']]; Kx = [Fr(x) for x in fr['K']]
    Rx = te.Rows(Qx, Jx, Kx, te.cross(Jx, Kx), eps=Fr(EPS))
    assert Rx.end == Rf.end, 'row ends differ between float and exact rows'
    arms = {}
    for nm, path, piv, pd, endi in (('L', fr['Lpath'], fr['pivL'], fr['L'][1], 1),
                                     ('S', fr['Spath'], fr['pivS'], fr['S'][1], 2)):
        assert Rx.end[piv] == endi, (nm, 'pivot on the wrong end')
        js = Rx.I[endi]
        cutM = min([1 / Rx.u[j] for j in Rx.par if Rx.u[j] > 0])
        Mi = signed_moment([(Rx.H[j], -Rx.d[j]) for j in js], cutM)
        Ni = signed_moment([(Rx.H[j], Rx.d[j]) for j in js], Fr('2.13'))
        b, r = pd['b'], pd['r']
        g = sqrt(1 + b * b)
        k = g / (scale_at(b) * r)
        arms[nm] = dict(end=endi, pivot=piv, tip=path[-1], b=b, r=r, k_sandwich=pd['k'], k=k,
                        M=Mi, N213=Ni)
    s = sqrt(max(fr['z'], 0.0))
    M = te.Jfun(Rx, 1, 0); N = te.Jfun(Rx, -1, 0)
    # true quantities per shear lambda (sandwich.true_quantities, every candidate kept) [M5]
    Mf = te.Jfun_f(Rf, 1.0, 0.0)
    pts = S.ball_body(Rf, Mf, 4000)
    cands, _, _ = S.lambda_range(Rf, Mf, pts)
    lams = []
    for lam in sorted({round(c, 12) + 0.0 for c in cands}):
        sides = {}
        for sg in (1, -1):
            Zs = (te.Jfun_f(Rf, -lam * sg, float(sg)) / Mf) ** (1 / 3)
            sh = [(x + lam * zz, zz) for x, zz in pts]
            neg = S.clip_half(S.clip_half(sh, 0.0, float(sg), 0.0), -1.0, 0.0, 0.0)
            _, Sxn, _ = S.poly_area_moments(neg)
            q = 6 * abs(Sxn) / Zs
            a = te.physical_assignment(Rf, te.sheared(Rf, -lam), sg)
            Ns = te.side_N(Rx, a)
            sides[sg] = dict(q=q, assign=a, N=Ns)
        phi = sum(3 + 2 * (float(M) / float(sides[sg]['N'])) ** (1 / 3) - sides[sg]['q'] for sg in (1, -1)) \
            + S.G((float(N) / float(M)) ** (1 / 3))
        orient = {}
        for nm, a in arms.items():
            tp, tm = sides[1]['assign'][a['tip']], sides[-1]['assign'][a['tip']]
            # [M4] the archive puts the arm's tip (pole 6) on its own '-' side
            orient[nm] = ['id', 'swap'] if (tp and tm) else (['swap'] if tp else ['id'])
        lams.append(dict(lam=lam, sides=sides, Phi_perf=phi, orient=orient))
    return dict(name=body['name'], fr=fr, s=s, z=fr['z'], arms=arms, M=M, N=N, lams=lams)


# ------------------------------------------------------------------ the test

def interp(cellw, s):
    """[M3] the archive's record at the body: bilinear interpolation of the corner records."""
    Z = None; m = Fr(0); n = Fr(0)
    for (b, k), w in cellw.items():
        if w == 0:
            continue
        c = corner(s, b, k)
        Zc = c['Z'].astype(np.float64) * float(w)
        Z = Zc if Z is None else Z + Zc
        m += w * c['m']; n += w * c['n']
    Z = Z * np.array([SCALE_N, SCALE_L, SCALE_N, SCALE_L])
    return m * Fr(SCALE_M) / V, n * Fr(SCALE_N) / V, Z / V


BLOCKS = [(0, 0), (0, 1), (1, 0), (1, 1)]     # (mask, j) order of corner()['Z']


def rows_with(Z, js):
    """the entries whose j (the other arm's tip bit on this arm's '+' sign) is in js."""
    nid = len(Z) // 4
    return np.concatenate([Z[i * nid:(i + 1) * nid] for i, (mask, j) in enumerate(BLOCKS) if j in js])


def front(Z):
    """minimal elements of the rows of Z (floats), via rec66.pareto on a scaled integer copy
    (rounded down: a front element can only gain, so no feasible pair is lost)."""
    Zi = np.floor(Z * 10 ** 9).astype(np.int64)
    f = R66.pareto(Zi)
    return Z[f]


def pair_check(FL, FS, T):
    """is there (a, b) in FL x FS with a + b <= T componentwise?  Also the best relative slack
    max_{a,b} min_c (T_c - a_c - b_c) / T_c."""
    best = -math.inf; feas = 0
    for i0 in range(0, len(FL), 512):
        A = FL[i0:i0 + 512]
        sl = ((T[None, None, :] - A[:, None, :] - FS[None, :, :]) / T[None, None, :]).min(axis=2)
        best = max(best, float(sl.max()))
        feas += int((sl >= 0).sum())
    return feas, best


def score_at(m, b, Z):
    """per-arm Theorem 6.1 bound of the interpolated record (max over entries), floats."""
    vals = [S.Fsc(n1 / m, l1 / m) + S.Fsc(n2 / m, l2 / m) for n1, l1, n2, l2 in Z]
    return max(vals) + S.G((b / m) ** (1 / 3))


def main():
    t0 = time.time()
    bodies = [b for b in S.kkt_thin() + S.kkt_thin(repair=True) if '6+6' in b['name']]
    out = []
    for body in bodies:
        tb = time.time()
        B = body_side(body)
        print('=' * 100)
        print('%s   s = sqrt(z) = %.6e' % (B['name'], B['s']))
        print('  whole body: M = %.6f  N = %.6f' % (float(B['M']), float(B['N'])))
        rec = dict(name=B['name'], s=B['s'], M=float(B['M']), N=float(B['N']), arms={}, lams=[])
        arch = {}
        ok_parts = True
        for nm, a in B['arms'].items():
            cl = cell_of(B['s'], a['b'], a['k'])
            print('  arm %s (end %d, pivot pole %d, tip pole %d): b2 = %.6f  r2 = %.6f  k (sandwich, C2/r) = %.6f'
                  '  k (archive, g/(P r)) = %.6f' % (nm, a['end'], a['pivot'], a['tip'], a['b'], a['r'],
                                                     a['k_sandwich'], a['k']))
            if cl is None:
                print('    OUTSIDE the a24 records (b2 in [.10, 1], k in [1, 1.255], s <= .24)')
                ok_parts = False
                continue
            res = []
            for s in cl['bands']:
                m, n, Z = interp(cl['weights'], s)
                ph = score_at(float(m), float(n), Z)
                okm = m >= a['M']; okn = n <= a['N213']
                print('    cell: s-band [%d, %d], b in [%d, %d], k in [%d, %d]; weights %s'
                      % (s, P.S[P.S.index(s) + 1], *cl['b'], *cl['k'],
                         ', '.join('(%d,%d) %.4f' % (bb, kk, float(w)) for (bb, kk), w in cl['weights'].items())))
                print('    m (record) = %.7f  >=  M_arm = %.7f : %s   (slack %+.3e)'
                      % (float(m), float(a['M']), 'PASS' if okm else 'FAIL', float(m - a['M'])))
                print('    n (record, b-bound) = %.7f  <=  N_arm[0, 2.13] = %.7f : %s   (slack %+.3e)'
                      % (float(n), float(a['N213']), 'PASS' if okn else 'FAIL', float(a['N213'] - n)))
                print('    archive bound at the body (max over %d interpolated entries) = %+.6e' % (len(Z), ph))
                res.append(dict(band=s, m=float(m), n=float(n), m_ok=bool(okm), n_ok=bool(okn), Phi_arm=ph, Z=Z))
            arch[nm] = res
            rec['arms'][nm] = dict(b=a['b'], r=a['r'], k=a['k'], k_sandwich=a['k_sandwich'],
                                   M_arm=float(a['M']), N_arm_213=float(a['N213']),
                                   cells=[{k: v for k, v in x.items() if k != 'Z'} for x in res],
                                   bvals=cl['b'], kvals=cl['k'])
        if not ok_parts or not arch.get('L') or not arch.get('S'):
            out.append(rec)
            continue
        for xl in arch['L']:
            for xs in arch['S']:
                mm = xl['m'] + xs['m']; nn = xl['n'] + xs['n']
                print('  bands L %d / S %d:  m_L + m_S = %.6f >= M %s;  n_L + n_S = %.6f <= N %s'
                      % (xl['band'], xs['band'], mm, 'PASS' if mm >= float(B['M']) else 'FAIL',
                         nn, 'PASS' if nn <= float(B['N']) else 'FAIL'))
                for L in B['lams']:
                    sd = L['sides']
                    T = np.array([float(sd[1]['N']), float(B['M']) * sd[1]['q'] ** 1.5,
                                  float(sd[-1]['N']), float(B['M']) * sd[-1]['q'] ** 1.5])
                    print('   lambda = %+.6f  Phi_perf = %+.4f  targets N+ %.4f  Mq+^1.5 %.4f  N- %.4f  Mq-^1.5 %.4f'
                          '   tips: L %s, S %s' % (L['lam'], L['Phi_perf'], *T,
                                                   '/'.join(L['orient']['L']), '/'.join(L['orient']['S'])))
                    tips = {nm: B['arms'][nm]['tip'] for nm in ('L', 'S')}
                    for oL in ('id', 'swap'):
                        for oS in ('id', 'swap'):
                            phys = oL in L['orient']['L'] and oS in L['orient']['S']
                            # [M4] j = the other arm's tip bit on this arm's archive '+' sign
                            jset = {}
                            for nm, o, other in (('L', oL, 'S'), ('S', oS, 'L')):
                                sp = 1 if o == 'id' else -1
                                jset[nm] = ({1} if sd[sp]['assign'][tips[other]] else set()) | \
                                           ({0} if sd[-sp]['assign'][tips[other]] else set())
                            for mode in ('any j', 'physical j'):
                                if mode == 'physical j' and not phys:
                                    continue
                                js = {'L': {0, 1}, 'S': {0, 1}} if mode == 'any j' else jset
                                ZL = rows_with(xl['Z'], js['L']); ZS = rows_with(xs['Z'], js['S'])
                                if oL == 'swap':
                                    ZL = ZL[:, [2, 3, 0, 1]]
                                if oS == 'swap':
                                    ZS = ZS[:, [2, 3, 0, 1]]
                                FL, FS = front(ZL), front(ZS)
                                feas, best = pair_check(FL, FS, T)
                                print('     orientation L %-4s S %-4s%s %-10s j_L %s j_S %s: fronts %d x %d,'
                                      ' feasible pairs %d, best relative slack %+.4e  -> %s'
                                      % (oL, oS, ' (physical)' if phys else '           ', mode,
                                         sorted(js['L']), sorted(js['S']), len(FL), len(FS), feas, best,
                                         'consistent' if feas else 'INVALID'), flush=True)
                                rec['lams'].append(dict(bands=[xl['band'], xs['band']], lam=L['lam'],
                                                        Phi_perf=L['Phi_perf'], targets=T.tolist(), oL=oL, oS=oS,
                                                        physical=phys, mode=mode, jL=sorted(js['L']),
                                                        jS=sorted(js['S']), fronts=[len(FL), len(FS)],
                                                        feasible_pairs=feas, best_slack=best,
                                                        m_sum_ok=mm >= float(B['M']), n_sum_ok=nn <= float(B['N'])))
        print('  (%.0f s)' % (time.time() - tb))
        out.append(rec)
    json.dump(out, open(OUT, 'w'), indent=1)
    print('wrote %s; total %.0f s' % (OUT, time.time() - t0))


if __name__ == '__main__':
    main()
