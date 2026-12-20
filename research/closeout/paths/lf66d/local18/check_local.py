"""Check the local run: every job PASS with rc=0, and the jobs of each slice tile its box exactly.

Usage: python3 -IB check_local.py   (exit code 0 only if every slice is fully covered and PASS)
"""
import re
import sys
from fractions import Fraction as F
from itertools import product
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, HERE.as_posix())
import jobs as J  # noqa: E402


def main():
    bad = 0
    lines = [l.split('\t') for l in (HERE / 'jobs.tsv').read_text(encoding='utf-8').splitlines() if l.strip()]
    by = {}
    for c in lines:
        by.setdefault(c[0].rsplit('_', 1)[0], []).append(c)
    for name, script, kind, box, extra in J.SLICES:
        js = by.get(name, [])
        # tiling: the split boxes are exactly the product of equal closed parts of the slice box
        want = set()
        axes = sorted(J.SPLIT)
        for idx in product(*[range(J.SPLIT[a]) for a in axes]):
            b = [(F(lo), F(hi)) for lo, hi in box]
            for a, i in zip(axes, idx):
                b[a] = J.parts(*box[a], J.SPLIT[a])[i]
            want.add(tuple(b))
        got = set()
        nodes = 0
        gap = None
        npass = 0
        for c in js:
            args = c[3:]
            b = [(F(lo), F(hi)) for lo, hi in box]
            k = 0
            while '--set' in args[k:]:
                k = args.index('--set', k)
                b[int(args[k + 1])] = (F(args[k + 2]), F(args[k + 3]))
                k += 1
            got.add(tuple(b))
            log = HERE / 'logs_local' / (c[0] + '.log')
            t = log.read_text(encoding='utf-8') if log.exists() else ''
            m = re.search(r' PASS nodes (\d+)', t)
            ok = bool(m) and t.rstrip().endswith('rc=0')
            if ok:
                npass += 1
                nodes += int(m.group(1))
                g = re.search(r'min gap ([0-9.e+-]+)', t)
                if g:
                    gap = float(g.group(1)) if gap is None else min(gap, float(g.group(1)))
            else:
                state = 'FAIL' if ' FAIL ' in t else ('missing' if not t else 'unfinished')
                print('  not passed:', c[0], state)
        tiled = got == want and len(js) == len(want)
        verdict = 'PASS' if tiled and npass == len(js) else 'NOT YET'
        if verdict != 'PASS':
            bad += 1
        print('%-10s %s  jobs %d/%d pass, tiling %s, nodes %d, min gap %s'
              % (name, verdict, npass, len(js), 'exact' if tiled else 'WRONG', nodes, gap))
    print('ALL SLICES PASS' if not bad else '%d slice(s) not yet complete' % bad)
    sys.exit(1 if bad else 0)


if __name__ == '__main__':
    main()
