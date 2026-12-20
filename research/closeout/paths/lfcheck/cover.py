"""T3c: exact cover check. Do the closed terminal cells (plus the cells removed by preliminary tests)
cover each arm's whole domain, with no gaps? Shared faces are allowed; overlaps are allowed.

  python -IBS cover.py DOMAIN.json RECORDS.jsonl [PRELIM.jsonl ...]
  python -IBS cover.py --selftest

DOMAIN.json: {"4+8": {"bL": [lo, hi], "kL": [lo, hi], ...}, "5+7": {...}, "6+6": {...}}
RECORDS / PRELIM: JSONL with "arm" and "cell" {coord: [lo, hi]} (check_records layout); a cell that
omits a domain coordinate spans it. Bounds may be ints, decimal strings or "p/q"; floats are taken
at the decimal they print as. A cell with a coordinate outside the arm's domain coordinates is an
error (unknown cell name), reported and counted.

Method (exact, Fractions): recursive split. A box is covered if some cell contains it; otherwise it
is split at a cell boundary strictly inside it, in the coordinate with the most such boundaries,
and both closed halves must be covered. Only cells meeting the box in positive measure are kept,
so a lower-dimensional sliver never counts as covering. The first gap found is printed as a box.
"""
import json, sys
from fractions import Fraction as Fr


def num(x):
    if isinstance(x, float):
        return Fr(repr(x))
    return Fr(x)


def covered(box, cells, coords, depth=0, budget=None):
    """box: dict coord -> (lo, hi); cells: list of dicts coord -> (lo, hi). Returns None or a gap box."""
    if budget is not None:
        budget[0] += 1
        if budget[0] > budget[1]:
            raise RuntimeError('node budget exceeded')
    live = [c for c in cells if all(c[k][0] < box[k][1] and box[k][0] < c[k][1] for k in coords)]
    if not live:
        return box
    for c in live:
        if all(c[k][0] <= box[k][0] and box[k][1] <= c[k][1] for k in coords):
            return None
    best, cuts = None, []
    for k in coords:
        pts = sorted({p for c in live for p in c[k] if box[k][0] < p < box[k][1]})
        if len(pts) > len(cuts):
            best, cuts = k, pts
    if best is None:            # cannot happen: some live cell does not contain the box
        return box
    x = cuts[len(cuts) // 2]
    for half in ((box[best][0], x), (x, box[best][1])):
        b2 = dict(box)
        b2[best] = half
        g = covered(b2, live, coords, depth + 1, budget)
        if g is not None:
            return g
    return None


def load(paths, dom):
    cells = {a: [] for a in dom}
    unknown = 0
    for p in paths:
        for ln, line in enumerate(open(p, encoding='utf-8'), 1):
            line = line.strip()
            if not line:
                continue
            r = json.loads(line)
            a = r['arm']
            if a not in dom:
                print('unknown arm %r at %s:%d' % (a, p, ln))
                unknown += 1
                continue
            bad = [k for k in r['cell'] if k not in dom[a]]
            if bad:
                print('unknown cell name(s) %s at %s:%d (id %s)' % (bad, p, ln, r.get('id')))
                unknown += 1
                continue
            c = {k: (dom[a][k] if k not in r['cell'] else (num(r['cell'][k][0]), num(r['cell'][k][1])))
                 for k in dom[a]}
            if any(lo > hi for lo, hi in c.values()):
                print('empty cell at %s:%d (id %s)' % (p, ln, r.get('id')))
                unknown += 1
                continue
            cells[a].append(c)
    return cells, unknown


def run(domfile, paths):
    raw = json.load(open(domfile, encoding='utf-8'))
    dom = {a: {k: (num(v[0]), num(v[1])) for k, v in d.items()} for a, d in raw.items()}
    cells, unknown = load(paths, dom)
    fails = unknown
    for a, d in dom.items():
        coords = sorted(d)
        budget = [0, 50_000_000]
        g = covered(dict(d), cells[a], coords, budget=budget)
        if g is None:
            print('%s: COVERED by %d closed cells (%d split nodes)' % (a, len(cells[a]), budget[0]))
        else:
            fails += 1
            print('%s: GAP %s' % (a, {k: [str(v[0]), str(v[1])] for k, v in g.items()}))
    print('unknown or malformed cells %d; arms not covered %d' % (unknown, fails - unknown))
    return 1 if fails else 0


def selftest():
    import tempfile, os
    tmp = tempfile.mkdtemp()
    dom = {'6+6': {'b': ['1/10', '1'], 'k': ['1', '1.255'], 'sqrtz': ['0', '0.24']}}
    json.dump(dom, open(os.path.join(tmp, 'dom.json'), 'w'))
    bs = [Fr(1, 10) + Fr(i, 20) for i in range(19)]
    ks = [Fr(1), Fr('1.1'), Fr('1.2'), Fr(1255, 1000)]
    ss = [Fr(i, 100) for i in range(25)]
    recs = []
    for i in range(len(bs) - 1):
        for j in range(len(ks) - 1):
            for s in range(len(ss) - 1):
                recs.append({'arm': '6+6', 'id': '%d-%d-%d' % (i, j, s),
                             'cell': {'b': [str(bs[i]), str(bs[i + 1])], 'k': [str(ks[j]), str(ks[j + 1])],
                                      'sqrtz': [str(ss[s]), str(ss[s + 1])]}})
    good = os.path.join(tmp, 'good.jsonl')
    with open(good, 'w') as fh:
        for r in recs:
            fh.write(json.dumps(r) + '\n')
    holey = os.path.join(tmp, 'holey.jsonl')       # one cell shrunk by 1e-12 in b: a thin gap
    with open(holey, 'w') as fh:
        for n, r in enumerate(recs):
            if n == 100:
                r = json.loads(json.dumps(r))
                r['cell']['b'][1] = str(Fr(r['cell']['b'][1]) - Fr(1, 10 ** 12))
            fh.write(json.dumps(r) + '\n')
    sliver = os.path.join(tmp, 'sliver.jsonl')    # the removed cell replaced by a zero-width face
    with open(sliver, 'w') as fh:
        for n, r in enumerate(recs):
            if n == 100:
                r = json.loads(json.dumps(r))
                r['cell']['b'][0] = r['cell']['b'][1]
            fh.write(json.dumps(r) + '\n')
    a = run(os.path.join(tmp, 'dom.json'), [good])
    b = run(os.path.join(tmp, 'dom.json'), [holey])
    c = run(os.path.join(tmp, 'dom.json'), [sliver])
    ok = (a, b, c) == (0, 1, 1)
    print('selftest %s (tiling covered, thin gap found, zero-width sliver rejected)' % ('PASS' if ok else 'FAIL'))
    return 0 if ok else 1


if __name__ == '__main__':
    if '--selftest' in sys.argv:
        sys.exit(selftest())
    if len(sys.argv) < 3:
        sys.exit(__doc__)
    sys.exit(run(sys.argv[1], sys.argv[2:]))
