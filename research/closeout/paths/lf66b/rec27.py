"""rec27: rebuild every record of the 6+6 a27 range (tmp/a27neg.json, 41 b-nodes x 2 k-nodes) with our
own code -- b-bound n, n_sigma, l_sigma, Pareto front, sc, g -- and score it exactly with our
Theorem 6.1 bound (lflib).  Also checks m = 3.50 + 8.5(k-1) (the stored budget formula).
Archive read as DATA only.  Reuses ../lf66/rec66.py (Quad, pareto, score_int) and sixw.py.
usage: python3 -IB rec27.py PROOF_DATA_ZIP LFLIB_DIR OUT_JSONL [--perturb] (m + 2%) [--perturb-big] (m x 2) [--perturb-plan]
"""
import sys, json, zipfile, time
from fractions import Fraction as Fr
from math import ceil
import numpy as np

V = 10 ** 7
HERE = __file__.rsplit('/', 1)[0]
sys.path.insert(0, HERE + '/../lf66'); sys.path.insert(0, HERE)


def main():
    argv = sys.argv[1:]
    args = [a for a in argv if not a.startswith('--')]
    zp, libdir, outp = args[:3]
    sys.path.insert(0, libdir)
    import lflib, sixw, geo27 as P
    from rec66 import Quad, pareto, score_int
    perturb = '--perturb' in argv
    big = '--perturb-big' in argv
    tag = 'a27' + (':m+2%' if perturb else '') + (':m*2' if big else '')
    if '--perturb-plan' in argv:
        sixw.PAIRS[1] = (sixw.PAIRS[1][0] + 20000, sixw.PAIRS[1][1]); tag = 'a27:plan'
    with zipfile.ZipFile(zp) as zf:
        rec = json.loads(zf.read(P.NEG))
        Bs, Ts, Ys, mu, U = json.loads(zf.read(P.SUP))
    assert Bs == P.B and Ts == P.T and Ys == P.Y
    assert [r[:3] for r in rec] == [[b, k, P.m_of_k(k)] for b in P.B for k in P.K]
    Wm = {}; Wa = {}
    for i in range(3):
        mixed, ax, info = sixw.packed(i)
        Wm[i] = Quad(mixed); Wa[i] = Quad(ax)
    cut = Quad(sixw.pack_axial(sixw.axial_weights(Fr('2.13'), 80)))
    ids = P.ids()
    s, t = 0, 240
    out = open(outp, 'w')
    for ri, r in enumerate(rec):
        t0 = time.time()
        b, k, m = r[0], r[1], r[2]
        if perturb:
            m = m * 102 // 100
        if big:
            m = m * 2
        common = [(h, d, h) for h, d in P.common_rows(s, t, b, k)]
        ent2 = P.entries(U[P.B.index(b)], t, b, k)
        assert len(ent2) == len(ids)
        A = np.empty((len(ent2), 3, 3), dtype=np.int64)
        A[:, :, :2] = ent2; A[:, :, 2] = ent2[:, :, 0]
        R = ceil(Fr(k * P.scale(b), 1000) / P.down(1 - Fr(t, 1000) ** 2))

        def make(mask):
            z = A.copy(); a = A.copy()
            for bit, off in [(1, ids[:, 1] >= P.TIE), (2, ids[:, 2] < 17)]:
                if mask & bit:
                    continue
                z[off, bit, 2] = R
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
        for mask, j, f, (n1, l1, n2, l2) in fronts:
            sc = score_int(m, n1, l1) + score_int(m, n2, l2)
            if best is None or sc > best[0]:
                best = (sc, mask, j, f)
            Phi = lflib.F_hi(Fr(n1, m), Fr(l1, m)) + lflib.F_hi(Fr(n2, m), Fr(l2, m)) + Gt
            if bestx is None or Phi > bestx[0]:
                bestx = (Phi, mask, j, f, (n1, l1, n2, l2))
        sc, mask, j, f = best
        row = dict(b=b, k=k, m=m, n_stored=r[3], n_ours=nb, count_stored=r[4], count_ours=len(fronts),
                   g_stored=r[5], g_ours=g_int, sc_stored=r[6], sc_ours=sc, worst_stored=r[8:13],
                   worst_ours=[mask, j, *ids[f].tolist()], Phi_hi=str(bestx[0]), Phi_hi_float=float(bestx[0]),
                   Phi_neg=bestx[0] < 0, Phi_entry=[bestx[1], bestx[2], *ids[bestx[3]].tolist()],
                   Phi_record=list(bestx[4]), tag=tag, sec=round(time.time() - t0, 1))
        out.write(json.dumps(row) + '\n'); out.flush()
        print(ri, b, k, 'n', r[3] == nb, 'cnt', r[4], len(fronts), 'sc', r[6], sc, 'g', r[5], g_int,
              'worst', r[8:13] == row['worst_ours'], 'Phi', f'{float(bestx[0]):.4e}', row['sec'], flush=True)


if __name__ == '__main__':
    main()
