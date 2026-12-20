"""Write jobs.tsv: the four remaining lf66d slices split into closed sub-boxes.

Each slice is split into 4 x 4 x 4 = 64 closed sub-boxes along box coordinates 0, 2 and 4
(equal parts in exact rationals; neighbours share their cut face). A closed cover of every
sub-box by the same unchanged kernel is a closed cover of the slice, so the verdict is the
same as for the unsplit run. Only the node counts differ.
Usage: python3 -IB jobs.py   (writes jobs.tsv next to this file)
"""
from fractions import Fraction as F
from itertools import product
from pathlib import Path

SLICES = [
    # name, script, kind, full box (from the slice's own log header), extra args
    ('c27up_g0b', 'cov4b.py', 'c27up',
     [('-1', '1'), ('0', '1'), ('1/10', '3963/5000'), ('4/5', '1'), ('-49/50', '-4/5')],
     ['--fifth', '4', '96', '--alphas', '0,5,10,15,20,28,35,42,55']),
    ('c26up_g0', 'cov4.py', 'c26up',
     [('-1', '1'), ('0', '1'), ('-1', '1'), ('0', '1'), ('-1', '-3/4')], []),
    ('c27up_g0a', 'cov4.py', 'c27up',
     [('-1', '1'), ('0', '1'), ('1/10', '3963/5000'), ('4/5', '1'), ('-1', '-49/50')], []),
    # l22_32 removed 20 Dec: it PASSed in the container (1,412,379 nodes, min gap 6.6e-7).
]
SPLIT = {0: 4, 2: 4, 4: 4}


def parts(lo, hi, n):
    lo, hi = F(lo), F(hi)
    cuts = [lo + (hi - lo) * k / n for k in range(n + 1)]
    return list(zip(cuts[:-1], cuts[1:]))


def main():
    out = []
    for name, script, kind, box, extra in SLICES:
        axes = sorted(SPLIT)
        for idx in product(*[range(SPLIT[a]) for a in axes]):
            sets = []
            for a, i in zip(axes, idx):
                lo, hi = parts(*box[a], SPLIT[a])[i]
                sets += ['--set', str(a), str(lo), str(hi)]
            # coordinates that are not split are set to the slice's own range explicitly
            for a in range(5):
                if a not in SPLIT:
                    sets += ['--set', str(a), box[a][0], box[a][1]]
            job = name + '_' + ''.join(map(str, idx))
            out.append('\t'.join([job, script, kind] + sets + extra))
    p = Path(__file__).resolve().parent / 'jobs.tsv'
    p.write_text('\n'.join(out) + '\n', encoding='utf-8')
    print('wrote', len(out), 'jobs to', p.name)


if __name__ == '__main__':
    main()
