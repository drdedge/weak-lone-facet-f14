"""rec57: regenerate the 5+7 (T7509) L2-pivot terminal records from the stored row tables with our
own code (lib57.py, w57.py), compare them with the stored records (all 9 integers), and bound
every record with our exact score (lflib pieces, outward rounded).

Families (as named in the archive's ledgers, read as data):
  body : tmp/a40c_{z}_{p}_{i+1:02d}.json   (64 files x 864 records; kernel spec a40core.py)
  tail : tmp/a39out_{z}_{i+2}_{j}.json     (14 files x 1632 records; spec a39outer.py)
  edge : tmp/a40edge.json                  (14 batches x 96 records; spec a40edge.py)

usage: python3 -IB rec57.py PROOF_DATA_ZIP LFLIB_DIR OUT_JSONL FAMILY [job ...]
         [--neg-m PERMILLE]  (negative control: raise both budgets by PERMILLE/1000)
         [--neg-n]           (negative control: use quadrature order n+1 instead of the stored n)
         [--limit R]         (only the first R records of each job; for controls)
         [--slow]            (plain recursive search lib57.bound; default: lib57.bound_fast, the same tree)
Environment LF57_CACHE: directory for our cached F/G tables.
Jobs: body z,p,i ; tail z,i,j ; edge z,i,j.  Without jobs, all jobs of the family.
One JSON line per record: key, stored, ours, match, exact (2^-40 fixed point), location.
Finished jobs (all records present in OUT_JSONL) are skipped.
"""
import sys, os, json, time
from itertools import product
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import lib57 as L  # noqa: E402

VALUED = ('--neg-m', '--limit')
ARGS = [a for i, a in enumerate(sys.argv) if i > 0 and not a.startswith('--') and sys.argv[i - 1] not in VALUED]


def opt(name, default=None):
    for i, a in enumerate(sys.argv):
        if a == name:
            return sys.argv[i + 1]
    return default


NEGM = int(opt('--neg-m', 0))
NEGN = '--neg-n' in sys.argv
LIMIT = int(opt('--limit', 10 ** 9))
SLOW = '--slow' in sys.argv          # plain recursive search instead of the vectorised one
CACHE = os.environ.get('LF57_CACHE')  # directory for our own F/G tables (.npy)


def bud(m):
    return m if not NEGM else (m * (1000 + NEGM)) // 1000


def levels(res, nc, nx):
    Y, m = res
    R = Y.reshape(17, nc * (Y.shape[1] // (nc * nx)), nx, 16).min(axis=2)
    return [(R.min(axis=1, keepdims=True), m), (R, m), (Y, m)]


def score(u, v, stop):
    (R, m), (S, n) = u, v
    out, est = (L.bound if SLOW else L.bound_fast)(R, S, bud(m), bud(n), stop, exact=True)
    return out, est


def emit(fh, key, stored, ours, est, extra=None):
    rec = dict(key=key, stored=stored, ours=ours, match=stored == ours,
               exact=est[0], exact_f=L.efloat(est[0]), loc=est[1])
    if extra:
        rec.update(extra)
    fh.write(json.dumps(rec, separators=(',', ':')) + '\n')
    fh.flush()
    return rec


def body_jobs():
    return list(product([0, 40], [0, 1], range(-1, 15)))


def run_body(fh, z, p, i):
    n, stored = L.rd(f'a40c_{z}_{p}_{i + 1:02d}.json')
    if NEGN:
        n += 1
    want = {tuple(r[:4]): r for r in stored}
    W = L.weights(i, n, L.V, 13)
    Bs = []
    for k in L.pieces(z, 0):
        for c in (p, p + 2):
            t = L.t_for(k, i)
            Bs.append((k[0], c, levels(L.integrate(t, c, i, W), 1, len(t['x']))))
    for u, t in enumerate(L.pair3(z, z + 40)):
        Bs.append((-1 - u, p, levels(L.integrate(t, p, i, W), 1, len(t['x']))))
    done = 0
    for k in L.pieces(z, 1):
        for c in (p, p + 2):
            t = L.t_for(k, i)
            nc = 2 if i >= 0 else 1
            X = levels(L.integrate(t, c, i, W), nc, len(t['x']))
            for b, l, Y in Bs:
                if done >= LIMIT:
                    return
                top = 1 if NEGM else 2          # controls stop at level 1 (no pruning: level 2 is huge)
                for lev in range(top + 1):
                    out, est = score(X[lev], Y[lev], -2000)
                    if out[0] < 0 or lev == top:
                        break
                key = [k[0], c, b, l]
                emit(fh, ['body', z, p, i] + key, want[tuple(key)][4:], [lev] + out, est)
                done += 1


def tail_jobs():
    out = []
    for i in (-2, 15, -1):
        for j, k in zip(*(lambda g: (g, g[1:]))([0, 16] if i == -1 else [0, 9, 12, 16])):
            for z in (0, 40):
                out.append((z, i, j, k))
    return out


def run_tail(fh, z, i, j, k):
    n, stored = L.rd(f'a39out_{z}_{i + 2}_{j}.json')
    if NEGN:
        n += 1
    want = {tuple(r[:4]): r for r in stored}
    rev = [(h * L.K[j] // 1000, d) for h, d in L.REV]
    W = L.scheme(i, j, n)
    allowed = np.clip(np.arange(17), j, k)
    done = 0
    for r in range(2):
        Bs = [(key, c, L.integrate(L.small(key), c, i, W, rev=rev)) for key in L.pieces(z, 0) for c in (r, r + 2)]
        for a in L.pieces(z, 1):
            for l in (r, r + 2):
                X, M = L.integrate(L.small(a), l, i, W, rev=rev)
                U = (X[allowed], M[allowed])
                for b, c, Bv in Bs:
                    if done >= LIMIT:
                        return
                    out, est = score(U, Bv, -4000)
                    key = [a[0], b[0], l, c]
                    emit(fh, ['tail', z, i, j] + key, want[tuple(key)][4:], out, est)
                    done += 1


EDGE = None


def run_edge(fh, z, i, j, k):
    global EDGE
    if EDGE is None:
        EDGE = {(zz, ii, jj, kk): rows for zz, ii, jj, kk, rows in L.rd('a40edge.json')}
    stored = EDGE[z, i, j, k]
    assert len(stored) == 96
    want = {tuple(r[:3]): r for r in stored}
    rev = [(h * L.K[j] // 1000, d) for h, d in L.REV]
    W = L.scheme(i, j, 5 + int(NEGN))
    allowed = np.clip(np.arange(17), j, k)
    done = 0
    for p in (0, 1):
        ends = [L.integrate(t, p, i, W, rev=rev) for t in L.pair3(z, z + 40)]
        for key in L.pieces(z, 1):
            for c in (p, p + 2):
                X, M = L.integrate(L.small(key), c, i, W, rev=rev)
                for tag, Y in enumerate(ends):
                    if done >= LIMIT:
                        return
                    out, est = score((X[allowed], M[allowed]), Y, -3000)
                    kk = [key[0], c, tag]
                    emit(fh, ['edge', z, i, j] + kk, want[tuple(kk)][3:], out, est)
                    done += 1


def main():
    zp, lfdir, outp, fam = ARGS[:4]
    L.open_zip(zp)
    L.load_lflib(lfdir)
    if not SLOW:
        L.tables(CACHE)
    jobs = [tuple(map(int, a.split(','))) for a in ARGS[4:]]
    if fam == 'body':
        jobs = jobs or body_jobs()
        run, size = run_body, 864
    elif fam == 'tail':
        jobs = jobs or [j[:3] for j in tail_jobs()]
        run, size = run_tail, 1632
    elif fam == 'edge':
        jobs = jobs or [j[:3] for j in tail_jobs()]
        run, size = run_edge, 96
    else:
        raise SystemExit('family?')
    kk = {j[:3]: j for j in tail_jobs()}
    have = {}
    if os.path.exists(outp):
        for line in open(outp):
            r = json.loads(line)
            have[tuple(r['key'][1:4])] = have.get(tuple(r['key'][1:4]), 0) + 1
    with open(outp, 'a') as fh:
        for job in jobs:
            if have.get(tuple(job), 0) >= min(size, LIMIT):
                continue
            assert have.get(tuple(job), 0) == 0, ('partial job; remove its lines first', job)
            t0 = time.time()
            if fam == 'body':
                run(fh, *job)
            else:
                run(fh, *kk[tuple(job)])
            print(fam, job, 'done', round(time.time() - t0, 1), flush=True)


if __name__ == '__main__':
    main()
