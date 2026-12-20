"""run48b: replay the stored H32 / H23 / H33 ledgers with h48 and compare bit for bit.

usage: run48b.py ZIP LFDIR OUT.jsonl FAM JOB [JOB ...] [--neg-n] [--neg-m a/b] [--neg-em a/b] [--stages k]
  FAM sweep    JOB z,l,r      -> h44sweep_{z}_{l}_{r}.json      (h44sweep.batch)
  FAM outside  JOB z,i        -> h44outside_{z}_{-i}.json       (h44outside.batch, i = -2, -3)
  FAM vertical JOB z          -> h44vertical_{z}.json           (h44vertical.complete)
  FAM reverse  JOB z,i        -> h44reverse_{z}_{i}.json        (h44reverse.batch, i = 0, 1, 2)
  FAM duet     JOB z,i        -> h44duet_{z}_{-i}.json          (h44duet.batch, i = 0, -1 .. -6)
  FAM twin     JOB z,i        -> h44twin_{z}_{-i}.json          (h44twin.batch)
  FAM finish   JOB all        -> h44finish.json                 (h44finish.main)
--stages k stops after k stages (smoke tests / negative controls; the file is then not compared whole).
"""
import sys, os, json, time
from itertools import pairwise

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import h48 as H      # noqa: E402
import lib57         # noqa: E402


class Stop(Exception):
    pass


class Job:
    def __init__(self, fam, name, out, limit):
        self.fam, self.name, self.out, self.limit = fam, name, out, limit
        self.stored = H.rd(name)
        self.k = 0
        self.t0 = time.time()
        self.stat = dict(tests=0)
        self.diffs = 0

    def stored_rows(self):
        s = self.stored
        if self.fam == 'vertical':
            return s
        if self.fam == 'finish':
            return [w for tag, w in s]
        return s[0]

    def stage(self, sfam, *args):
        if self.limit is not None and self.k >= self.limit:
            raise Stop
        exl = []
        left, rec = H.stage(sfam, *args, self.stat, exl)
        st = self.stored_rows()
        ref = st[self.k] if self.k < len(st) else None
        eq = ref == rec
        self.diffs += not eq
        e = exl[0]
        line = dict(file=self.name, stage=self.k, z=rec[0], l=rec[1], r=rec[2], i=rec[3], j=rec[4], weight=rec[5],
                    levels=rec[6], before=rec[7], n=rec[8], stops=rec[11], best=rec[10][:1], equal=eq,
                    corners=e['corners'], exact_max=e['exact_max'],
                    exact_max_float=None if e['exact_max'] is None else e['exact_max'] / 2 ** 40,
                    nonneg=e['nonneg'], worst=e['worst'], tests=self.stat['tests'], sec=e['sec'])
        if not eq:
            line['ours'] = rec
            line['stored'] = ref
        self.out.write(json.dumps(line) + '\n')
        self.out.flush()
        print(json.dumps({k: v for k, v in line.items() if k not in ('worst', 'ours', 'stored')}), flush=True)
        self.k += 1
        return left, rec


def sweep(job, z, l, r):
    ALL = H.FAMS['sweep'].ALL
    records, pending = [], []
    spans = [(0, 25, 5)] if l else [(0, 6, 3), (6, 12, 9), (12, 18, 15), (18, 22, 20), (22, 25, 24)]
    for a, b, idx in spans:
        todo = ALL
        low = (z == 0 and not l)
        seq = ([([idx, 5, 13], [[36, 1, 3], [6, 1, 2], [2, 1, 2]]), ([idx, 6, 25], [[5, 1, 2], [2, 1, 1]])] if low else
               [([idx, 3 if l else 4, 13], [[36, 1, 4], [6, 1, 3]]), ([idx, 5, 13], [[6, 1, 2], [2, 1, 2]])])
        for w, steps in seq:
            if not todo:
                break
            todo, row = job.stage('sweep', z, l, r, a, b, todo, w, steps)
            records.append(row)
        if todo:
            pending.append([a, b, [list(v) for v in todo]])
    return [records, pending]


def outside(job, z, idx):
    ALL = H.FAMS['outside'].ALL
    records, pending = [], []
    for l, r in pairwise([0, 8, 11, 13, 14, 16] if idx in [-1, -4] else [0, 12, 16]):   # h44batch.bands
        todo = ALL
        for n, m, levels in [(3, 13, [[36, 1, 4], [8, 1, 2]]), (5, 13, [[6, 1, 2], [2, 1, 2]]), (6, 25, [[4, 1, 2], [1, 1, 1]])]:
            if not todo:
                break
            todo, row = job.stage('outside', z, l, r, idx, idx, todo, [idx, n, m], levels)
            records.append(row)
        if todo:
            pending.append([l, r, [list(v) for v in todo]])
    return [records, pending]


def vertical(job, z):
    ALL = H.FAMS['vertical'].ALL
    data = []
    for l, r in pairwise([0, 8, 11, 13, 14, 16]):
        rem = ALL
        for n, m in [(4, 13), (5, 25), (6, 13)]:
            if not rem:
                break
            rem, row = job.stage('vertical', z, l, r, -4, -4, rem, [-4, n, m], [[36, 1, 4], [6, 1, 2], [2, 1, 2]])
            data.append(row)
        assert not rem, (z, l, r, rem)
    return data


def reverse(job, z, idx):
    ALL = H.FAMS['reverse'].ALL
    records, pending = [], []
    for l, r in pairwise([0, 8, 11, 13, 14, 16] if idx == 2 else [0, 8, 12, 16]):
        todo = ALL
        for n, m, levels in [(4, 13, [[36, 1, 4], [8, 1, 2]]), (5, 25, [[6, 1, 2], [2, 1, 2]]), (6, 13, [[4, 1, 2], [1, 1, 1]])]:
            if not todo:
                break
            todo, row = job.stage('reverse', z, l, r, idx, idx, todo, [idx, n, m], levels)
            records.append(row)
        if todo:
            pending.append([l, r, [list(v) for v in todo]])
    return [records, pending]


def duet_twin(job, fam, z, i):
    ALL = H.FAMS[fam].ALL
    sequence = [(i, i, i)] if i < 0 else [(0, 12, 5), (12, 20, 16), (20, 25, 23)]
    groups = [0, 8, 11, 13, 14, 16] if i in (-4, -6) else [0, 8, 12, 16] if i in (-1, -5) else [0, 12, 16]
    if fam == 'duet':
        seqs = [(4, 13, [[36, 1, 4], [8, 1, 2]]), (4, 141, [[24, 1, 3], [6, 1, 2]]), (5, 89, [[6, 1, 2], [2, 1, 2]]), (6, 13, [[4, 1, 2], [2, 1, 1]])]
    else:
        seqs = [(4, 13, [[36, 1, 4], [8, 1, 2]]), (5, 25, [[6, 1, 2], [2, 1, 2]]), (6, 13, [[4, 1, 2], [1, 1, 1]])]
    records, pending = [], []
    for l, r in pairwise(groups):
        for a, b, idx in sequence:
            todo = ALL
            for n, m, levels in seqs:
                if not todo:
                    break
                todo, row = job.stage(fam, z, l, r, a, b, todo, [idx, n, m], levels)
                records.append(row)
            if todo:
                pending.append([l, r, a, b, [list(v) for v in todo]])
    return [records, pending]


def finish(job):
    """h44finish.leftover + main: the duet residual cells below K[14]"""
    rem = []
    for z in [0, 40, 80]:
        for mode in range(7):
            rec, pending = H.rd(f'h44duet_{z}_{mode}.json')
            for l, r, i, j, cells in pending:
                assert l == 12 and r == 16 and i == j == -mode and mode in (2, 3, 5)
                assert cells and all(a == 0 and 0 <= b < 15 for a, b in cells)
                rem.append([z, i, cells])
    assert H.LONG43[:2] == [100, 200] and H.K[12] == 1095 and H.K[14] == 1165 and H.K[16] == 1285
    records = []
    for z, i, cells in rem:
        left, row = job.stage('duet', z, 12, 14, i, i, [tuple(c) for c in cells], [i, 4, 13], [[36, 1, 4], [8, 1, 2], [2, 1, 1]])
        assert not left and row[8] == len(cells)
        records.append([[z, i, cells], row])
    return records


def main():
    argv = sys.argv[1:]
    opts = [a for a in argv if a.startswith('--')]
    args = [a for a in argv if not a.startswith('--')]
    limit = None
    for o, key in (('--neg-m', 'm'), ('--neg-em', 'em')):
        if o in opts:
            v = argv[argv.index(o) + 1]
            H.NEG[key] = tuple(int(x) for x in v.split('/'))
            args.remove(v)
    if '--neg-n' in opts:
        H.NEG['n'] = 1
    if '--stages' in opts:
        v = argv[argv.index('--stages') + 1]
        limit = int(v)
        args.remove(v)
    zp, lfdir, outp, fam, *jobs = args
    H.open_zip(zp)
    lib57.load_lflib(lfdir)
    lib57.tables(os.environ.get('LF57_CACHE'))
    with open(outp, 'a') as out:
        for jb in jobs:
            v = [int(x) for x in jb.split(',')] if jb != 'all' else []
            if fam == 'sweep':
                name = f'h44sweep_{v[0]}_{v[1]}_{v[2]}.json'
                run = lambda j: sweep(j, *v)
            elif fam == 'outside':
                name = f'h44outside_{v[0]}_{-v[1]}.json'
                run = lambda j: outside(j, *v)
            elif fam == 'vertical':
                name = f'h44vertical_{v[0]}.json'
                run = lambda j: vertical(j, *v)
            elif fam == 'reverse':
                name = f'h44reverse_{v[0]}_{v[1]}.json'
                run = lambda j: reverse(j, *v)
            elif fam in ('duet', 'twin'):
                name = f'h44{fam}_{v[0]}_{-v[1]}.json'
                run = lambda j: duet_twin(j, fam, *v)
            elif fam == 'finish':
                name = 'h44finish.json'
                run = finish
            else:
                raise ValueError(fam)
            job = Job(fam, name, out, limit)
            try:
                data = run(job)
                same = data == job.stored
                line = dict(summary=name, stages=job.k, stage_diffs=job.diffs, equal=same, neg=H.NEG,
                            tests=job.stat['tests'], sec=round(time.time() - job.t0, 1))
            except Stop:
                line = dict(summary=name, partial=True, stages=job.k, stage_diffs=job.diffs, neg=H.NEG,
                            tests=job.stat['tests'], sec=round(time.time() - job.t0, 1))
            out.write(json.dumps(line) + '\n')
            out.flush()
            print(json.dumps(line), flush=True)


if __name__ == '__main__':
    main()
