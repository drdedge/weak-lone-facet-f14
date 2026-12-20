"""Summarise the full receipt-147 M and arc runs of ../lfread2/rc147.py (sharded with --only).

Reads the shard logs, checks that every box index 0..N-1 of each group appears exactly once,
counts PASS / FAIL, and totals the leaf checks per panel file. The totals are compared with the
archive's published replay counts per file (z48Short.log, as quoted in ../lfread2/README.md §5):
equality means our branch and bound followed the same splitting tree as the specification.

  python -IBS rc147_summary.py SHARD_LOG [SHARD_LOG ...]
"""
import re, sys
from collections import defaultdict

N = {'M': 495, 'arc': 570}
# per-file totals in file order (z48Short.log, quoted in ../lfread2/README.md)
EXPECT = {'M': [1382481, 3583898, 247434], 'arc': [9742170, 1507308]}
LINE = re.compile(r'^(PASS|FAIL) (\w+) (\d+) (\S+) (\d+) checks (\d+)')


def main(paths):
    seen = defaultdict(dict)
    order = defaultdict(list)
    for p in paths:
        for line in open(p, encoding='utf-8', errors='replace'):
            m = LINE.match(line)
            if not m:
                continue
            verdict, grp, j, fname, i, n = m.groups()
            j, n = int(j), int(n)
            if j in seen[grp]:
                print('DUPLICATE', grp, j)
                return 1
            seen[grp][j] = (verdict, fname, n)
            if fname not in order[grp]:
                order[grp].append(fname)
    bad = 0
    for grp, total in N.items():
        got = seen.get(grp, {})
        missing = sorted(set(range(total)) - set(got))
        fails = sorted(j for j, v in got.items() if v[0] != 'PASS')
        per = defaultdict(int)
        for j, (_, f, n) in sorted(got.items()):
            per[f] += n
        files = sorted(per, key=lambda f: min(j for j, v in got.items() if v[1] == f))
        tots = [per[f] for f in files]
        match = tots == EXPECT[grp]
        print('%s: boxes %d/%d, PASS %d, FAIL %d, missing %d' % (grp, len(got), total,
              len(got) - len(fails), len(fails), len(missing)))
        for f, t, e in zip(files, tots, EXPECT[grp] + [None] * len(files)):
            print('   %-40s leaf checks %10d   archive replay %s   %s'
                  % (f, t, e, 'EQUAL' if t == e else 'DIFFERENT'))
        print('   per-file totals equal to the archive replay counts: %s' % match)
        if fails:
            print('   FAIL boxes:', fails)
        if missing:
            print('   missing boxes:', missing[:50])
        bad += bool(fails or missing or not match)
    return 1 if bad else 0


if __name__ == '__main__':
    if len(sys.argv) < 2:
        sys.exit(__doc__)
    sys.exit(main(sys.argv[1:]))
