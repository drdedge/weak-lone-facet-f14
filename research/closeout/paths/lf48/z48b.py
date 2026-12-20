"""z48b: our own clean-room regeneration of the 4+8 low-terminal second calculation, Z44
(z44bulk_{z}_{phase}_0.json and z44last.json), and our exact bound for every record.

Re-typed by hand from the archive's text (read only as a specification; nothing executed):
  lowpack        <- tmp/z44pack.c (z48.pack with MODE['low']: a terminal group is skipped on the
                    sign-1 own axis only when its gap minimum is strictly positive)
  table / fields <- tmp/z44box.py (z44_ tables, grid W = HEAD[:-1] + 1050..2250 step 100)
  batch / stage  <- tmp/z44bulk.py (identical to z43batch apart from fields and kernel)
  report/section <- tmp/z44close.py (ledger walk; stages with n == 0 are not replayed, as there)
Everything else (weights, trees, judge, a35score, our exact bound) is z48.
"""
import sys, os, json, time
from itertools import product, pairwise
from collections import Counter
from functools import lru_cache
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import z48                # noqa: E402
from z48 import L48, lib57, ALL, BL, ZZ, Y, fl   # noqa: E402

HEAD = [-650, -350, -180, -60, 30, 110, 180, 250, 320, 390, 460, 530, 600, 670, 740, 810, 880, 950, 1000, 1050]
W = HEAD[:-1] + list(range(1050, 2251, 100))
assert W[0] == -650 and W[-1] == 2250 and len(W) == 32 and z48.V[0] == W[-1]


@lru_cache(30)
def table(key):
    assert key[-1] == 1
    row = L48.rd('z44_' + '_'.join(map(str, key)) + '.json')
    assert row['key'] == list(key) and row['grid'] == W
    h = np.array(row['term'], np.int64)
    g = np.array(row['gv'], np.int64)
    assert h.shape == g.shape == (len(Y), len(W), 4)
    assert h.min() > 0 and h.max() < 50 * 10 ** 6 and g.min() >= 0 and g.max() < 50 * 10 ** 6
    return h, g


def fields(arm, phase, l, r):
    key, c = arm
    R, F0, A, B, E, m = z48.integers(arm, phase, 0, 1)
    if not key[-1]:
        return R, F0, A, B, E, m
    h, g = table(key)
    E = np.empty((len(Y), r - l + 1, 3), np.int64)
    E[:, :, 0] = h[:, l:r + 1, c]
    E[:, :, 1] = -1000 * np.array(W[l:r + 1], np.int64)
    E[:, :, 2] = g[:, l:r + 1, c]
    return R, F0, A, B, E, m


def report(z, phase, log, diffs, recompute=True):
    stats = Counter()
    covered = {}
    worst = [None]

    def credit(l, r, items, label, exs=None):
        for i, j in items:
            assert (i, j) in ALL
            for v in range(l, r):
                assert (i, j, v) not in covered
                covered[i, j, v] = (label, None if exs is None else exs.get((i, j)))
                stats[label] += 1

    def section(data, visits, initial):
        records, left = data
        assert len(visits) == len(records)
        pending = []
        for q, record in zip(visits, records, strict=True):
            a, b, total, steps, rest = record
            assert (a, b) == tuple(q) and total == len(initial) and a < b <= 31
            count = total
            todo = initial[:]
            allex = {}
            for row in steps:
                spec, select, n, extra = row
                assert 0 <= n <= count and select == 65535
                if not n:
                    continue
                turns, worst_row, stops = extra
                assert len(worst_row) == 11 and worst_row[0] < 0 and stops >= worst_row[-2] > 0
                stats.update(steps=1, boxes=n, corners=8 * n, stops=stops)
                count -= n
                if recompute:
                    t0 = time.time()
                    plan = z48.panels(spec)
                    passed, ext, exs = z48.grouping(z, phase, a, b, plan, todo, select)
                    todo = [u for u in todo if u not in set(passed)]
                    actual = [spec, select, len(passed), ext]
                    same = actual == row
                    allex.update(exs)
                    emax = max(exs.values()) if exs else None
                    if emax is not None:
                        worst[0] = emax if worst[0] is None else max(worst[0], emax)
                    line = dict(fam='z44', z=z, phase=phase, l=a, r=b, spec=spec, n=n, ours=len(passed), equal=same,
                                peak=worst_row[0], exact_max=emax, exact_max_float=fl(emax),
                                nonneg=[[i, j, fl(e)] for (i, j), e in exs.items() if e >= 0], sec=round(time.time() - t0, 1))
                    if not same:
                        line.update(stored=row, actual=actual)
                        diffs.append(line)
                    log.write(json.dumps(line) + '\n')
                    log.flush()
                    print(json.dumps({k: line[k] for k in ('z', 'phase', 'l', 'r', 'n', 'ours', 'equal', 'exact_max_float', 'sec')}), flush=True)
            residual = list(map(tuple, rest))
            assert residual == sorted(set(residual)) and set(residual) <= set(initial) and len(residual) == count
            if recompute and residual != todo:
                diffs.append(dict(fam='z44', z=z, phase=phase, l=a, r=b, residual_differs=True))
            credit(a, b, set(initial) - set(residual), 'integral', allex if recompute else None)
            pending.extend([[a, b, i, j] for i, j in residual])
        assert pending == left
        return pending

    work = [(i, j) for i, j in ALL if not (phase == 14 and BL[i + 1] <= 300)]
    credit(0, 31, set(ALL) - set(work), 'section')
    main = L48.rd(f'z44bulk_{z}_{phase}_0.json')
    tail = section(main, [(0, 19), (19, 25), (25, 31)], work)
    if (z, phase) == (0, -1):
        assert len(tail) == 14 and all(row[:2] == [25, 31] for row in tail)
        assert not section(L48.rd('z44last.json'), [(25, 27), (27, 29), (29, 31)], [tuple(x[2:]) for x in tail])
    else:
        for a, b, i, j in tail:
            assert (phase == 12 and BL[i + 1] <= 200) or (phase == 14 and BL[i + 1] <= 400)
            credit(a, b, [(i, j)], 'section')
    assert set(covered) == set(product(range(10), range(15), range(31)))
    assert stats['integral'] + stats['section'] == 4650
    return stats, covered, worst[0]


def main():
    zp, lfdir, outp = sys.argv[1:4]
    jobs = [tuple(map(int, a.split(','))) for a in sys.argv[4:] if not a.startswith('--')]
    if '--neg-n' in sys.argv:
        z48.NEG['n'] = 1
    z48.MODE['low'] = True
    z48.MODE['fields'] = fields
    L48.open_zip(zp)
    lib57.load_lflib(lfdir)
    lib57.tables(os.environ.get('LF57_CACHE'))
    z48.tabs(os.environ.get('LF57_CACHE'))
    with open(outp, 'a') as log:
        for z, phase in jobs:
            t0 = time.time()
            diffs = []
            st, cov, worst = report(z, phase, log, diffs)
            ex = [e for (m, e) in cov.values() if m == 'integral']
            line = dict(summary=[z, phase], cover=len(cov), tally=dict(st), diffs=len(diffs),
                        exact_worst=worst, exact_worst_float=fl(worst),
                        cells_nonneg=sum(1 for e in ex if e is None or e >= 0),
                        section=sum(1 for (m, e) in cov.values() if m == 'section'), sec=round(time.time() - t0, 1))
            log.write(json.dumps(line) + '\n')
            log.flush()
            print(json.dumps(line), flush=True)


if __name__ == '__main__':
    main()
