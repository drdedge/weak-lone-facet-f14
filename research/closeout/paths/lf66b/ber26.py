"""ber26 (copy of ../lf66/ber66.py for the a26 range: the grids come from geo26.py and the tables
from tmp/a25z<s>.npz; the test itself is unchanged).  usage: python3 -IB ber26.py ZIP LF66B_DIR [s ...] [--perturb]
ber66: our own replay of the 6+6 pole-4/5/6 table certificate (the a24ber 'check' step) on the
stored tables tmp/a24z<s>.npz, 13 bands x 19 b-nodes x 38 x 30 grid nodes x 22 ordinates.

Re-typed by hand from the archive's text (tmp/a24ber.py, formulas of tmp/c24replay.md); nothing is
imported from the archive.  Integer arithmetic only (Python ints).  The node quantities
(radial lower bounds h, H with their Bernstein interpolation losses, offsets o, p) are rebuilt
from scale(b) and the grids; the stored columns 0,1 must equal the rebuilt o, p.
Each ordinate y certified at time t satisfies, with u the grid cotangent and O = m*offset,
  (m-1) sqrt((1+u^2)(t^2 + y^2 + (beta t)^2 s1^2)) + sqrt((y+O)^2 + max_s s^2 f) < m A + O - u t - loss,
  f = (beta t)^2 - 2 O beta t - 2 O y/(1+c),    (squared exactly; see README R7)
usage: python3 -IB ber66.py PROOF_DATA_ZIP PROTO66_DIR [s ...] [--perturb]
  --perturb: raises every stored pole-6 ordinate by 2000 (1e-6 units); must FAIL.
"""
import sys, io, zipfile, time
from itertools import product
from math import isqrt
import numpy as np

G = 10 ** 6; M = 10 ** 12; D = 10 ** 9


def bits(n):
    return product((0, 1), repeat=n)


def incident(A, n, up=True):
    z = np.pad(A, [(1, 1)] * n, mode='edge')
    op = np.maximum if up else np.minimum
    for i in range(n):
        z = op(np.take(z, range(z.shape[i] - 1), i), np.take(z, range(1, z.shape[i]), i))
    return z


def sel(a, *p):
    return a[tuple(slice(i, i + r - 1) if r > 1 else slice(None) for i, r in zip(p, a.shape))]


def node_tables(P):
    B, X, Y = P.B, P.X, P.Y
    A = np.array([[(G - b * x) * 1000 + isqrt(G * (G + b * b) * (G + x * x)) + 1 for x in X] for b in B], object)
    x = np.array(X, object)[None, :]
    y = np.array(Y, object)[None, None, :]
    J = G + x[:, :, None] * y
    N = 2 * np.array([P.scale(b) for b in B], object)[:, None] * (M // G) * (D // G)
    Fq = N * (G + x * x)
    H = Fq // A
    L = (Fq[:, :, None] * (G + y * y)) // (A[:, :, None] * J)
    def needed(tab, H):
        loss = 0
        for d, n in tab.values():
            assert np.all(d > 0)
            loss = np.maximum(loss, -(n // d))
        return H - incident(loss, H.ndim)
    t = {}
    for i, j, r, u in bits(4):
        k = (i + j, r + u)
        d = sel(A, i, r)
        n = sel(N, i, 0) * (G + sel(x, 0, r) * sel(x, 0, u)) - d * sel(H, j, u)
        p, q = t.get(k, (0, 0)); t[k] = (d + p, n + q)
    h = needed(t, H)
    t = {}
    for i, j, r, u, v, l, m, n in bits(8):
        k = (i + j, r + u + v, l + m + n)
        d = sel(A, i, r)[:, :, None] * sel(J, 0, v, n)
        num = sel(N, i, 0)[:, :, None] * (G + sel(x, 0, r) * sel(x, 0, u))[:, :, None] * (G + sel(y, 0, 0, l) * sel(y, 0, 0, m))
        p, q = t.get(k, (0, 0)); t[k] = (d + p, num - d * sel(L, j, u, m) + q)
    l = needed(t, L)
    def off(f, sigma):
        return f * G * D // (M * incident(np.maximum.reduce([sel(sigma, *p) for p in bits(f.ndim)]), f.ndim))
    o = off(h, A); p = off(l, A[:, :, None] + 1000 * J)
    assert min(h.min(), l.min(), o.min(), p.min()) > 0
    return [np.broadcast_to(a if a.ndim == 3 else a[:, :, None], l.shape) for a in (h, l, o, p)]


def main():
    args = [a for a in sys.argv[1:] if not a.startswith('--')]
    perturb = '--perturb' in sys.argv
    zp, protodir = args[:2]
    sys.path.insert(0, protodir)
    import geo26 as P
    bands = [int(v) for v in args[2:]] or P.S[:-1]
    T = P.T
    t0 = time.time()
    hT, HT, oT, pT = node_tables(P)
    print('node tables', round(time.time() - t0, 1), 's', flush=True)
    total = 0; bad = []; worst = None
    with zipfile.ZipFile(zp) as zf:
        for s in bands:
            t = P.S[P.S.index(s) + 1]
            with zf.open(P.TAB.format(s)) as fh:
                data = np.load(io.BytesIO(fh.read()), allow_pickle=False)['z']
            assert data.shape == (len(P.B), len(P.X), len(P.Y), 24)
            c1 = isqrt((G - s * s) * M * M // G) + 1          # >= 10^12 sqrt(1 - s0^2)
            c0 = isqrt((G - t * t) * M * M // G)              # <= 10^12 sqrt(1 - s1^2)
            cnt = 0
            def prove(m, h, u, o, v0, y, loss):
                nonlocal worst
                w = 3600 * v0; a = m * o
                rhs = m * h - loss + (a - 10 * u * v0) * G
                first = (m - 1) * (G + u * u) * (((10000 * v0) ** 2 + y * y) * G + w * w * t * t)
                den = M + (c1 if y >= 0 else c0)
                hh = (w * w - 2 * w * a) * den - 2 * a * y * M
                second = (y + a) ** 2 * M - ((-G * max(s * s * hh, t * t * hh)) // den)
                if not (second >= 0 and first >= 0):
                    return False
                r = rhs * rhs - first - second
                return rhs > 0 and r > 0 and r * r > 4 * first * second
            for bi, b in enumerate(P.B):
                z = data[bi].astype(object)
                if perturb:
                    z[:, :, 6:] += 2000
                assert np.max(np.abs(z)) < 25 * G
                h = hT[bi].tolist(); H = HT[bi].tolist(); o = oT[bi].tolist(); p = pT[bi].tolist()
                a = z.tolist()
                for i, x in enumerate(P.X):
                    for j, u in enumerate(P.Y):
                        r = a[i][j]
                        if not (r[0] == o[i][j] and r[1] == p[i][j]):
                            bad.append(('offset', s, b, x, u)); continue
                        for k, v in enumerate([0, T[-1]]):
                            cnt += 2
                            if not prove(1, h[i][j], x, r[0], v, r[2 + k], 0):
                                bad.append(('p4', s, b, x, u, v))
                            if not prove(1, H[i][j], u, r[1], v, r[4 + k], 0):
                                bad.append(('p5', s, b, x, u, v))
                        f = [(abs(u - P.Y[l]) * 250, a[i][l]) for l in [j - 1, j + 1] if 0 <= l < len(P.Y)]
                        for k, v in enumerate(T):
                            loss = max(d * abs(w[6 + k] - r[6 + k]) for d, w in f)
                            cnt += 1
                            if not prove(2, H[i][j], u, r[1], v, r[6 + k], loss):
                                bad.append(('p6', s, b, x, u, v))
            total += cnt
            print('band', s, t, 'comparisons', cnt, 'failed so far', len(bad), round(time.time() - t0, 1), 's', flush=True)
    print('total comparisons', total, 'failed', len(bad), bad[:5])
    print('PASS' if not bad else 'FAIL')
    sys.exit(0 if not bad else 1)


if __name__ == '__main__':
    main()
