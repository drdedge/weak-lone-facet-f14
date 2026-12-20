"""rec66: recompute n_sigma, l_sigma and the sc term of every 6+6 record (tmp/a24neg<s>.json)
with our own code, and re-score every record with lflib.score_hi (exact, outward rounded).

The archive is read as DATA only (zipfile, json, numpy.load(allow_pickle=False)).  Rows and
entries are rebuilt by ../lfread/proto66.py (our code, checked 741/741 on n); the trial
partitions and node weights by sixw.py (our code).  The integer quadrature below uses the
archive's packing (floor/ceil at 10^10, floor to 10^-7) so that stored numbers can be compared
bit for bit; every rounding is outward, so each value is a lower bound of the exact-weight
quadrature, which is itself a lower bound of the trial functional for a concave row minimum.

usage: python3 -IB rec66.py PROOF_DATA_ZIP LFLIB_DIR PROTO66_DIR OUT_JSONL [s ...] [--perturb] [--slow]
       [--first N]   (records already in OUT_JSONL are skipped; --slow uses the plain integrator)
"""
import sys, io, json, zipfile, time
from fractions import Fraction as Fr
from math import ceil
import numpy as np

V = 10 ** 7
HERE = __file__.rsplit('/', 1)[0]


def load(zp, s):
    with zipfile.ZipFile(zp) as zf:
        rec = json.loads(zf.read(f'tmp/a24neg{s}.json'))
        cert = json.loads(zf.read('tmp/a24tailcert.json'))
        with zf.open(f'tmp/a24z{s}.npz') as fh:
            data = np.load(io.BytesIO(fh.read()), allow_pickle=False)['z']
    return rec, cert, data


def ids_for(P):
    ids = [(x, y) for x in P.X for y in P.Y] + [(x, -1) for x in P.X] + [(x, 1201) for x in P.X]
    return np.array([(x, y, j) for x, y in ids for j in range(19)], dtype=np.int64)


class Quad:
    """integer quadrature with the archive's node packing; sums exact (Python ints)."""
    def __init__(self, nodes):
        a = np.array(nodes, dtype=np.int64)
        self.p0, self.p1, self.p2, self.p3 = a[:, 0], a[:, 1], a[:, 2], a[:, 3]
        self.colsum = int((a[:, 0] + a[:, 2] + a[:, 3]).max())

    def val(self, h, d, c):
        # h, d, c broadcastable int64 arrays (entries x 1) ; returns entries x nodes
        return h * self.p0 + d * np.where(d < 0, self.p2, self.p1) - c * self.p3

    def integrate(self, common, ent, chunk=96):
        """common: list of (h,d,c); ent: (N,3,3) int64.  returns list of Python ints (1e-7)."""
        allc = np.abs(np.array(common, dtype=np.int64)).max()
        assert max(int(allc), int(np.abs(ent).max())) < 50 * 10 ** 6
        assert 50 * 10 ** 6 * self.colsum < 2 ** 62       # every node value fits in int64
        assert min(r[0] for r in common) > 0 and min(r[2] for r in common) >= 0
        assert ent[:, :, 0].min() > 0 and ent[:, :, 2].min() >= 0
        fixed = None
        for h, d, c in common:
            v = self.val(np.int64(h), np.int64(d), np.int64(c))
            fixed = v if fixed is None else np.minimum(fixed, v)
        N = len(ent)
        hi = np.zeros(N, dtype=np.int64); lo = np.zeros(N, dtype=np.int64)
        n = len(self.p0)
        for s0 in range(0, n, chunk):
            sl = slice(s0, s0 + chunk)
            p0, p1, p2, p3 = self.p0[sl], self.p1[sl], self.p2[sl], self.p3[sl]
            m = np.broadcast_to(fixed[sl], (N, len(p0))).copy()
            for r in range(3):
                h = ent[:, r, 0][:, None]; d = ent[:, r, 1][:, None]; c = ent[:, r, 2][:, None]
                v = h * p0 + d * np.where(d < 0, p2, p1) - c * p3
                np.minimum(m, v, out=m)
            hi += (m >> 31).sum(axis=1)
            lo += (m & ((1 << 31) - 1)).sum(axis=1)
        return [(int(a) << 31) + int(b) for a, b in zip(hi.tolist(), lo.tolist())]

    def integrate19(self, common, ent, chunk=96):
        """same as integrate, for entries grouped 19 per grid point whose rows 0 and 1 coincide
        within each group (checked): the shared part min(common, row0, row1) is formed once."""
        N = len(ent); assert N % 19 == 0
        E = ent.reshape(N // 19, 19, 3, 3)
        assert (E[:, :, :2, :] == E[:, :1, :2, :]).all()
        allc = np.abs(np.array(common, dtype=np.int64)).max()
        assert max(int(allc), int(np.abs(ent).max())) < 50 * 10 ** 6
        assert 50 * 10 ** 6 * self.colsum < 2 ** 62
        assert min(r[0] for r in common) > 0 and min(r[2] for r in common) >= 0
        assert ent[:, :, 0].min() > 0 and ent[:, :, 2].min() >= 0
        fixed = None
        for h, d, c in common:
            v = self.val(np.int64(h), np.int64(d), np.int64(c))
            fixed = v if fixed is None else np.minimum(fixed, v)
        G0 = E[:, 0]
        hi = np.zeros(N, dtype=np.int64); lo = np.zeros(N, dtype=np.int64)
        n = len(self.p0)
        for s0 in range(0, n, chunk):
            sl = slice(s0, s0 + chunk)
            p0, p1, p2, p3 = self.p0[sl], self.p1[sl], self.p2[sl], self.p3[sl]
            base = np.broadcast_to(fixed[sl], (len(G0), len(p0))).copy()
            for r in range(2):
                h = G0[:, r, 0][:, None]; d = G0[:, r, 1][:, None]; c = G0[:, r, 2][:, None]
                np.minimum(base, h * p0 + d * np.where(d < 0, p2, p1) - c * p3, out=base)
            h = ent[:, 2, 0][:, None]; d = ent[:, 2, 1][:, None]; c = ent[:, 2, 2][:, None]
            m = h * p0 + d * np.where(d < 0, p2, p1) - c * p3
            np.minimum(m, np.repeat(base, 19, axis=0), out=m)
            hi += (m >> 31).sum(axis=1)
            lo += (m & ((1 << 31) - 1)).sum(axis=1)
        return [(int(a) << 31) + int(b) for a, b in zip(hi.tolist(), lo.tolist())]

    @staticmethod
    def to_units(tot):
        return [t // 10 ** 9 for t in tot]          # floor, units 1e-7


def icbrt(z):
    assert z >= 0
    a = int(round(z ** (1 / 3))) if z < 2 ** 1000 else 1 << (z.bit_length() // 3)
    while a ** 3 > z:
        a -= 1
    while (a + 1) ** 3 <= z:
        a += 1
    return a


def score_int(m, n, l):
    """the archive's integer upper bound of F(n/m, l/m) in units 1e-7 (re-implemented)."""
    assert n > 0 and l > 0 and V < m < 10 ** 10
    b = l * V // m
    return 3 * V + 2 * (1 + icbrt(m * V ** 3 // n)) - icbrt(b * b * V)


def pareto(z):
    """indices of the minimal rows of an (N,4) int array (one representative per distinct
    minimal vector, the first in order)."""
    z = np.asarray(z)
    order = np.lexsort((np.arange(len(z)), z.sum(axis=1)))   # by sum, then index
    front = []
    F = np.empty((0, 4), dtype=z.dtype)
    for i in order:
        a = z[i]
        if len(F) and np.any(np.all(F <= a, axis=1)):
            continue
        front.append(i); F = np.vstack([F, a])
    return front


def main():
    argv = sys.argv[1:]
    if '--first' in argv:
        del argv[argv.index('--first') + 1]
    args = [a for a in argv if not a.startswith('--')]
    perturb = '--perturb' in sys.argv
    slow = '--slow' in sys.argv
    zp, libdir, protodir, outp = args[:4]
    sys.path.insert(0, libdir); sys.path.insert(0, protodir); sys.path.insert(0, HERE)
    import lflib, proto66 as P, sixw
    bands = [int(x) for x in args[4:]] or P.S[:-1]
    if '--perturb-plan' in sys.argv:       # negative control for the partitions
        sixw.PAIRS[1] = (sixw.PAIRS[1][0] + 20000, sixw.PAIRS[1][1])
        tag = 'plan'
    else:
        tag = perturb
    Wm = {}; Wa = {}
    for i in range(3):
        mixed, ax, info = sixw.packed(i)
        Wm[i] = Quad(mixed); Wa[i] = Quad(ax)
    cut = Quad(sixw.pack_axial(sixw.axial_weights(Fr('2.13'), 80)))
    done = set()
    try:
        for line in open(outp):
            q = json.loads(line); done.add((q['s'], q['b'], q['k'], q['perturb']))
    except FileNotFoundError:
        pass
    out = open(outp, 'a')
    for s in bands:
        t = P.S[P.S.index(s) + 1]
        rec, cert, data = load(zp, s)
        tails = {(r[0], r[1], r[2]): (r[3], r[4]) for r in cert[3]}
        for ri, r in enumerate(rec):
            t0 = time.time()
            b, k, m = r[2], r[3], r[4]
            if (s, b, k, tag) in done:
                continue
            if '--first' in sys.argv and ri >= int(sys.argv[sys.argv.index('--first') + 1]):
                break
            if perturb:                 # negative control: raise m by 2% (score increases)
                m = m * 102 // 100
            common2 = P.common_rows(s, t, b, k)
            common = [(h, d, h) for h, d in common2]
            ent2 = P.entries(data[P.B.index(b)], t, b, tails[s, t, b], k)
            ids = ids_for(P)
            assert len(ids) == len(ent2)
            A = np.empty((len(ent2), 3, 3), dtype=np.int64)
            A[:, :, :2] = ent2; A[:, :, 2] = ent2[:, :, 0]
            R = ceil(Fr(k * P.scale(b), 1000) / P.down(1 - Fr(t, 1000) ** 2))
            def make(mask):
                z = A.copy(); a = A.copy()
                for bit, off in [(1, ids[:, 1] > 520), (2, ids[:, 2] < 17)]:
                    if mask & bit:
                        continue
                    z[off, bit, 2] = R
                    if bit == 1:
                        bd = ids[:, 1] == 520
                        z[bd, bit, 2] = np.maximum(R, z[bd, bit, 2])
                    a[off, bit, 0] = common[0][0]; a[off, bit, 1] = common[0][1]
                    a[off, bit, 2] = common[0][2]
                return z, a
            integ = 'integrate' if slow else 'integrate19'
            nb = min(Quad.to_units(getattr(cut, integ)(common, make(3)[1])))
            vals = {}
            for mask in range(4):
                Zm, A0 = make(mask)
                for j in (0, 1):
                    i = j + (mask >> 1)
                    nn = Quad.to_units(getattr(Wa[i], integ)(common, A0))
                    ll = Quad.to_units(getattr(Wm[i], integ)(common, Zm))
                    vals[mask, j] = (nn, ll)
            fronts = []
            for mask in range(2):
                for j in (0, 1):
                    a = vals[mask, j]; c = vals[3 - mask, 1 - j]
                    z = np.array([a[0], a[1], c[0], c[1]], dtype=np.int64).T
                    z += j * V * np.array([-7, -4, 7, 4], dtype=np.int64)
                    assert z.min() > 0
                    for f in pareto(z):
                        fronts.append((mask, j, int(f), tuple(int(x) for x in z[f])))
            # archive-style integer sc and our exact score
            best = None; bestx = None
            a_lo = lflib.root_lo(Fr(nb, m), 3)
            Gt = lflib.G_hi(a_lo)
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
            idw = ids[f].tolist()
            row = dict(s=s, t=t, b=b, k=k, m=m, n_stored=r[5], n_ours=nb, count_stored=r[6],
                       count_ours=len(fronts), g_stored=r[7], g_ours=g_int, sc_stored=r[8],
                       sc_ours=sc, worst_stored=r[9:14], worst_ours=[mask, j, *idw],
                       Phi_hi=str(bestx[0]), Phi_hi_float=float(bestx[0]), Phi_neg=bestx[0] < 0,
                       Phi_entry=[bestx[1], bestx[2], *ids[bestx[3]].tolist()],
                       Phi_record=list(bestx[4]), perturb=tag,
                       sec=round(time.time() - t0, 1))
            out.write(json.dumps(row) + '\n'); out.flush()
            print(s, ri, b, k, 'n', r[5] == nb, 'cnt', r[6], len(fronts), 'sc', r[8], sc,
                  'g', r[7], g_int, 'Phi', f'{float(bestx[0]):.4e}', row['sec'], flush=True)


if __name__ == '__main__':
    main()
