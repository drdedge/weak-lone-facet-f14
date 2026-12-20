"""rec26: rebuild every record of a 6+6 pivot-2 range (default a26: tmp/a26neg<s>.json) with our own
code -- b-bound n, n_sigma, l_sigma, Pareto front, sc, g -- and score each record exactly with our
Theorem 6.1 bound (lflib.score_hi pieces F_hi, G_hi, root_lo).

Generalises ../lf66/rec66.py (left unchanged; its Quad, pareto, score_int, ids_for are imported).
The range is chosen by a geometry module: geo26 (a26) or geo24 (a24, regression control).
The archive is read as DATA only (zipfile, json, numpy.load(allow_pickle=False)).

usage: python3 -IB rec26.py PROOF_DATA_ZIP LFLIB_DIR OUT_JSONL [s ...] [--geo=geo24] [--first N]
       [--perturb] (m + 2%)  [--perturb-plan] (one trial plane + .02)  [--perturb-ref] (a24 reference)
"""
import sys, io, json, zipfile, time, importlib
from fractions import Fraction as Fr
from math import ceil
import numpy as np

V = 10 ** 7
HERE = __file__.rsplit('/', 1)[0]
sys.path.insert(0, HERE + '/../lf66'); sys.path.insert(0, HERE)


def load(zp, P, s):
    with zipfile.ZipFile(zp) as zf:
        rec = json.loads(zf.read(P.NEG.format(s)))
        cert = json.loads(zf.read(P.TAIL))
        with zf.open(P.TAB.format(s)) as fh:
            data = np.load(io.BytesIO(fh.read()), allow_pickle=False)['z']
    assert cert[0] == P.B and cert[1][:14] == P.S and cert[2] == P.T
    assert data.shape == (len(P.B), len(P.X), len(P.Y), 24)
    return rec, cert, data


def main():
    argv = sys.argv[1:]
    first = None
    if '--first' in argv:
        first = int(argv[argv.index('--first') + 1]); del argv[argv.index('--first') + 1]
    geo = 'geo26'
    for a in argv:
        if a.startswith('--geo='):
            geo = a[6:]
    args = [a for a in argv if not a.startswith('--')]
    perturb = '--perturb' in argv
    zp, libdir, outp = args[:3]
    sys.path.insert(0, libdir)
    import lflib, sixw
    from rec66 import Quad, pareto, score_int, ids_for
    P = importlib.import_module(geo)
    bands = [int(x) for x in args[3:]] or P.S[:-1]
    tag = geo + (':m+2%' if perturb else '')
    if '--perturb-plan' in argv:
        sixw.PAIRS[1] = (sixw.PAIRS[1][0] + 20000, sixw.PAIRS[1][1]); tag = geo + ':plan'
    if '--perturb-ref' in argv:            # use the a24 reference chord (stored ordinate) instead
        tag = geo + ':ref'
    Wm = {}; Wa = {}
    for i in range(3):
        mixed, ax, info = sixw.packed(i)
        Wm[i] = Quad(mixed); Wa[i] = Quad(ax)
    cut = Quad(sixw.pack_axial(sixw.axial_weights(Fr('2.13'), 80)))
    done = set()
    try:
        for line in open(outp):
            q = json.loads(line); done.add((q['s'], q['b'], q['k'], q['tag']))
    except FileNotFoundError:
        pass
    out = open(outp, 'a')
    ids = ids_for(P)
    for s in bands:
        t = P.S[P.S.index(s) + 1]
        rec, cert, data = load(zp, P, s)
        tails = {(r[0], r[1], r[2]): (r[3], r[4]) for r in cert[3]}
        assert [r[:4] for r in rec] == [[s, t, b, k] for b in P.B for k in P.K]
        for ri, r in enumerate(rec):
            if first is not None and ri >= first:
                break
            t0 = time.time()
            b, k, m = r[2], r[3], r[4]
            if (s, b, k, tag) in done:
                continue
            if perturb:
                m = m * 102 // 100
            common = [(h, d, h) for h, d in P.common_rows(s, t, b, k)]
            if '--perturb-ref' in argv:
                ent2 = P.entries(data[P.B.index(b)], t, b, tails[s, t, b], k, ref=None)
            else:
                ent2 = P.entries(data[P.B.index(b)], t, b, tails[s, t, b], k)
            assert len(ids) == len(ent2)
            A = np.empty((len(ent2), 3, 3), dtype=np.int64)
            A[:, :, :2] = ent2; A[:, :, 2] = ent2[:, :, 0]
            R = ceil(Fr(k * P.scale(b), 1000) / P.down(1 - Fr(t, 1000) ** 2))

            def make(mask):
                z = A.copy(); a = A.copy()
                for bit, off in [(1, ids[:, 1] > P.TIE), (2, ids[:, 2] < 17)]:
                    if mask & bit:
                        continue
                    z[off, bit, 2] = R
                    if bit == 1:
                        bd = ids[:, 1] == P.TIE
                        z[bd, bit, 2] = np.maximum(R, z[bd, bit, 2])
                    a[off, bit, 0] = common[0][0]; a[off, bit, 1] = common[0][1]; a[off, bit, 2] = common[0][2]
                return z, a
            nb = min(Quad.to_units(cut.integrate19(common, make(3)[1])))
            vals = {}
            for mask in range(4):
                Zm, A0 = make(mask)
                for j in (0, 1):
                    i = j + (mask >> 1)
                    vals[mask, j] = (Quad.to_units(Wa[i].integrate19(common, A0)),
                                     Quad.to_units(Wm[i].integrate19(common, Zm)))
            fronts = []
            for mask in range(2):
                for j in (0, 1):
                    a = vals[mask, j]; c = vals[3 - mask, 1 - j]
                    z = np.array([a[0], a[1], c[0], c[1]], dtype=np.int64).T
                    z += j * V * np.array([-7, -4, 7, 4], dtype=np.int64)
                    assert z.min() > 0
                    for f in pareto(z):
                        fronts.append((mask, j, int(f), tuple(int(x) for x in z[f])))
            best = None; bestx = None
            Gt = lflib.G_hi(lflib.root_lo(Fr(nb, m), 3))
            g_int = ceil(V * Gt)
            mhi = Fr(m)
            for mask, j, f, (n1, l1, n2, l2) in fronts:
                sc = score_int(m, n1, l1) + score_int(m, n2, l2)
                if best is None or sc > best[0]:
                    best = (sc, mask, j, f)
                Phi = lflib.F_hi(Fr(n1) / mhi, Fr(l1) / mhi) + lflib.F_hi(Fr(n2) / mhi, Fr(l2) / mhi) + Gt
                if bestx is None or Phi > bestx[0]:
                    bestx = (Phi, mask, j, f, (n1, l1, n2, l2))
            sc, mask, j, f = best
            row = dict(s=s, t=t, b=b, k=k, m=m, n_stored=r[5], n_ours=nb, count_stored=r[6],
                       count_ours=len(fronts), g_stored=r[7], g_ours=g_int, sc_stored=r[8], sc_ours=sc,
                       worst_stored=r[9:14], worst_ours=[mask, j, *ids[f].tolist()],
                       Phi_hi=str(bestx[0]), Phi_hi_float=float(bestx[0]), Phi_neg=bestx[0] < 0,
                       Phi_entry=[bestx[1], bestx[2], *ids[bestx[3]].tolist()], Phi_record=list(bestx[4]),
                       tag=tag, sec=round(time.time() - t0, 1))
            out.write(json.dumps(row) + '\n'); out.flush()
            print(s, ri, b, k, 'n', r[5] == nb, 'cnt', r[6], len(fronts), 'sc', r[8], sc, 'g', r[7], g_int,
                  'Phi', f'{float(bestx[0]):.4e}', row['sec'], flush=True)


if __name__ == '__main__':
    main()
