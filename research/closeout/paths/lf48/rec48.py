"""rec48: regenerate the 4+8 bulk ledgers a44_bulk / a46_bulk / a47_bulk from stored tables,
compare every step's [count, max, total] with the stored ledger, and score every accepted
record with our exact bound.

Usage (from /tmp):  python3 -IB rec48.py PROOF_DATA_ZIP LFLIB_DIR OUT.jsonl FAMILY z,l[,depth] ...
                     [--steps a:b] [--neg-n] [--neg-em A/B] [--noexact]
FAMILY in a44, a46, a47.  Writes one JSON line per step (and the per-record lines, gzip them).
Specs and the recursion re-typed from tmp/a44run.py, tmp/a46run.py, tmp/a47run.py (text only).
"""
import sys, os, json, time
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import numpy as np
import lib48 as L
import lib57

V43, V46 = L.V43, L.V46


def specs44(l, r, i, j, z):
    V = V43
    mid = (V[i] + V[j]) // 2
    if l == 14:
        yield [9, 26, 2, 4200, 3, 13, 1120, 700, 490]
        yield [5, 4, 2, 3800, 4, 13, 1190, 500, 490]
    elif l == 12:
        yield [5, 3, 2, 3650, 4, 13, 1100, 780, 490]
    elif l == 9:
        if j <= 9:
            yield [6, 3, 2, 3100, 4, 25, 1050, 730, 480]
        elif i < 15:
            yield [6, 3, 2, 5000, 4, 13, 1050, 730, 490]
        else:
            yield [6, 4, 2, 7600, 4, 13, 1050, 730, 490]
        yield [4, 2, 1, max(2850, min(7800, mid)), 5, 13, 1040, 720, 490]
        yield [3, 1, 1, max(2850, min(7800, mid)), 5, 25, 1040, 720, 490]
    else:
        mask = 25 if j <= 8 else 13
        v = 3100 if j <= 8 else 4900 if i < 15 else 7800
        yield [6, 3, 2, v, 4, mask, 1008, 730, 500]
        yield [3, 2, 2, min(mid, 11000), 5, mask, 1006, 740, 490]
    if j - i <= 2:
        yield [2, 1, 1, mid, 6, 25 if 2 <= i <= 7 else 13, 1007, 810, 490]
    if j - i == 1:
        for u in ([25, 13] if i < 8 else [13, 25]):
            yield [1, 1, 1, mid, 7, u, 1007, 810, 490]


def specs46(l, r, i, j, z):
    V = V46
    if l >= 12:
        yield [6, 5, 2, 1700, 4, 13, 1100, 675, 490]
    elif j <= 20:
        yield [6, 5, 2, 1200, 4, 25, 1007, 750, 490]
    elif j <= 26:
        yield [6, 3, 2, 1450, 4, 25, 1007, 750, 490]
    else:
        yield [4, 2, 2, 2150, 5, 25, 1007, 760, 490]
        yield [3, 1, 1, 2180, 6, 25, 1007, 785, 490]
    if j - i <= 2:
        yield [2, 1, 1, max(1200, (V[i] + V[j]) // 2), 6, 25, 1007, 785, 490]


def specs47(l, r, i, j, z):
    V = V43
    mid = min(13400, (V[i] + V[j]) // 2)
    if l:
        yield [7, 6, 2, 4100, 4, 13, 1150, 700, 490]
    else:
        yield [6, 3, 2, mid, 4, 13, 1030, 720, 490]
        yield [3, 2, 2, mid, 5, 13, 1020, 700, 490]
    yield [3, 1, 1, mid, 5, 25, 1008, 720, 490]
    yield [2, 1, 1, mid, 6, 13, 1008, 700, 490]


FAM = {
    'a44': (L.A44, specs44, lambda l: {14: (16, [0, 25]), 12: (14, [0, 25]), 9: (12, [0, 9, 15, 25]),
                                         0: (9, [0, 3, 6, 9, 12, 16, 20, 25])}[l]),
    'a46': (L.A46, specs46, lambda l: ({0: 9, 9: 12, 12: 14, 14: 16}[l], [0, 31] if l >= 12 else [0, 20, 26, 29, 31])),
    'a47': (L.A47, specs47, lambda l: ({0: 12, 12: 16}[l], [0, 25] if l >= 12 else [0, 6, 12, 18, 22, 25])),
}


class Job:
    def __init__(self, fam, z, l, depth, out, recs, stepsel=None, need_exact=True):
        self.var, self.specs, geo = FAM[fam]
        self.fam, self.z, self.l, self.depth = fam, z, l, depth
        self.r, self.slopes = geo(l)
        self.out, self.recs, self.stepsel = out, recs, stepsel
        self.need_exact = need_exact
        self.log = []
        self.opens = []
        self.t0 = time.time()

    def step(self, test, rem):
        n = len(self.log)
        if self.stepsel is not None and not (self.stepsel[0] <= n < self.stepsel[1]):
            raise StopIteration
        rl = []
        t = time.time()
        rest, v = L.hits(self.var, self.z, test, rem, rl, need_exact=self.need_exact)
        ex = [q['exact'] for q in rl]
        emax = max(ex) if ex and all(e is not None for e in ex) else None
        hows = {}
        for q in rl:
            for h in q['how']:
                hows[h] = hows.get(h, 0) + 1
            q.update(fam=self.fam, z=self.z, l=self.l, step=n)
            self.recs.write(json.dumps(q) + '\n')
        self.recs.flush()
        line = dict(fam=self.fam, z=self.z, l=self.l, depth=self.depth, step=n, i=test[2], j=test[3],
                    spec=test[4:], res=v, exact_max=emax, exact_max_float=None if emax is None else emax / 2 ** 40,
                    nrec=len(rl), hows=hows, sec=round(time.time() - t, 1))
        self.out.write(json.dumps(line) + '\n')
        self.out.flush()
        print(json.dumps(line), flush=True)
        return rest, v

    def piece(self, i, j, rem, depth):
        for s in self.specs(self.l, self.r, i, j, self.z):
            if not rem:
                return
            if j - i > 2 and depth > 0 and len(self.log) > 0 and s[0] <= 3:
                continue
            rem, v = self.step([self.l, self.r, i, j, *s], rem)
            self.log.append([i, j, s, v])
        if not rem:
            return
        if j - i == 1 or depth == 0:
            self.opens.extend([i, j, a[0], b[0]] for a, b in rem)
            print('gap', self.z, self.l, i, j, len(rem), flush=True)
            return
        m = (i + j) // 2
        for u, v in [(i, m), (m, j)]:
            self.piece(u, v, rem, depth - 1)

    def run(self):
        z, l = self.z, self.l
        if self.fam == 'a47':
            todo = L.full(z, L.LONG44)
            assert len(todo) == 210
        else:
            todo = [(a, b) for a, b in L.full(z) if not (l >= 14 and a[1] <= 300)]
            assert len(todo) == (120 if l == 14 else 150)
        try:
            for i, j in zip(self.slopes, self.slopes[1:]):
                self.piece(i, j, todo, self.depth)
            if self.fam == 'a44' and (z, l, self.depth) == (0, 0, 10) and self.opens:
                assert self.opens == [[3, 4, 600, 500]]
                rem = [t for t in todo if (t[0][0], t[1][0]) == (600, 500)]
                assert len(rem) == 1
                spec = [1, 1, 1, 3000, 9, 25, 1007, 780, 490]
                rem, w = self.step([0, 9, 3, 4, *spec], rem)
                assert not rem
                self.log.append([3, 4, spec, w])
                self.opens = []
        except StopIteration:
            return None
        return [self.log, self.opens]


def main():
    zp, lfdir, outp, fam = sys.argv[1:5]
    args = [a for a in sys.argv[5:] if not a.startswith('--')]
    opts = sys.argv[5:]
    stepsel = None
    if '--steps' in opts:
        a, b = opts[opts.index('--steps') + 1].split(':')
        stepsel = (int(a), int(b))
        args = [x for x in args if x != opts[opts.index('--steps') + 1]]
    if '--neg-n' in opts:
        L.NEG['n'] = 1
    if '--neg-em' in opts:
        v = opts[opts.index('--neg-em') + 1]
        L.NEG['em'] = tuple(int(x) for x in v.split('/'))
        args = [x for x in args if x != v]
    L.open_zip(zp)
    lib57.load_lflib(lfdir)
    lib57.tables(os.environ.get('LF57_CACHE'))
    need_exact = '--noexact' not in opts
    with open(outp, 'a') as out, open(outp.replace('.jsonl', '') + '.recs.jsonl', 'a') as recs:
        for a in args:
            z, l, *d = map(int, a.split(','))
            depth = d[0] if d else 10
            job = Job(fam, z, l, depth, out, recs, stepsel, need_exact)
            data = job.run()
            name = f'{fam}_bulk_{z}_{l}_{depth}.json'
            if data is None:
                line = dict(summary=name, partial=True, steps=len(job.log))
            else:
                stored = L.rd(name)
                same = stored == data
                line = dict(summary=name, steps=len(job.log), opens=len(job.opens), equal=same,
                            sec=round(time.time() - job.t0, 1))
                if not same:
                    diff = [(k, s, d) for k, (s, d) in enumerate(zip(stored[0], data[0])) if s != d][:5]
                    line.update(stored_steps=len(stored[0]), first_diffs=diff)
            out.write(json.dumps(line) + '\n')
            out.flush()
            print(json.dumps(line), flush=True)


if __name__ == '__main__':
    main()
