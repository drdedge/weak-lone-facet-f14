"""summ48: summary of the regenerated 4+8 first-calculation ledgers.

Usage (from /tmp): python3 -IB summ48.py PROOF_DATA_ZIP RUNDIR [OUT.tsv.gz]
Reads RUNDIR/{a44,a46,a47,a48,a49,a51}.jsonl (step lines and summaries) and the matching
*.recs.jsonl (or .recs.jsonl.gz) per-record files.  Checks
  * every regenerated step equals the stored step (spec and [count, max, total]);
  * every stored ledger file was regenerated and is equal as a whole;
  * set-level coverage: the accepted cells (long key, short key, slope index) of every job tile
    the job's domain exactly once, and every accepted pair carries all 8 parity corners;
  * our exact bound < 0 for every accepted record (and lists any >= 0 in full).
"""
import sys, os, json, gzip, zipfile
from collections import defaultdict, Counter
from itertools import product, pairwise

zp, rundir = sys.argv[1], sys.argv[2]
tsv = sys.argv[3] if len(sys.argv) > 3 else None
Z = zipfile.ZipFile(zp)
CORNERS = sorted((u, v) for u, v in product(range(4), repeat=2) if u % 2 == v % 2)


def stored(name):
    return json.loads(Z.read('tmp/' + name))


def opened(p):
    if os.path.exists(p):
        return open(p)
    if os.path.exists(p + '.gz'):
        return gzip.open(p + '.gz', 'rt')
    return None


def ledger_name(d):
    f = d['fam']
    if f in ('a44', 'a46', 'a47'):
        return f"{f}_bulk_{d['z']}_{d['l']}_{d['depth']}.json"
    if f == 'a48':
        return f"a48high_{d['z']}_{d['l']}_{d['r']}.json"
    if f == 'a49':
        return f"{'a49u' if d['arm'] == 2 else 'a49'}_{d['arm']}_{d['z']}_{d['l']}_{d['r']}_{d['zone']}.json"
    return f"a51_{d['arm']}_{d['z']}.json"


def stored_step(d, cache):
    name = ledger_name(d)
    if name not in cache:
        cache[name] = stored(name)[0]
    s = cache[name][d['step']]
    if d['fam'] in ('a44', 'a46', 'a47'):
        return s == [d['i'], d['j'], d['spec'], d['res']]
    return s == [d['spec'], d['res']]


def main():
    cache = {}
    fam_stats = defaultdict(lambda: dict(steps=0, steps_equal=0, ledgers=0, ledgers_equal=0, records=0,
                                         exact_neg=0, exact_max=None, where=None, stored_max=None, hows=Counter()))
    bad = []
    nonneg = []
    for fam in ('a44', 'a46', 'a47', 'a48', 'a49', 'a51'):
        p = os.path.join(rundir, fam + '.jsonl')
        if not os.path.exists(p):
            continue
        st = fam_stats[fam]
        for line in open(p):
            d = json.loads(line)
            if 'summary' in d:
                if d.get('partial'):
                    continue
                st['ledgers'] += 1
                st['ledgers_equal'] += int(d['equal'])
                if not d['equal']:
                    bad.append(d)
                continue
            st['steps'] += 1
            ok = stored_step(d, cache)
            st['steps_equal'] += int(ok)
            if not ok:
                bad.append(d)
        # records
        cover = defaultdict(Counter)       # job -> Counter of cells
        corners = defaultdict(set)
        f = opened(os.path.join(rundir, fam + '.recs.jsonl'))
        out = gzip.open(tsv, 'at') if tsv else None
        for line in (f or []):
            q = json.loads(line)
            st['records'] += 1
            e = q['exact']
            for h in q['how']:
                st['hows'][h] += 1
            if e is None or e >= 0:
                nonneg.append(q)
            else:
                st['exact_neg'] += 1
            if st['exact_max'] is None or (e is not None and e > st['exact_max']):
                st['exact_max'] = e
                st['where'] = q
            s = q['rec'][1]
            st['stored_max'] = s if st['stored_max'] is None else max(st['stored_max'], s)
            t = q['test'] if 'test' in q else q['spec']
            lk, sk = tuple(q['long']), tuple(q['short'])
            if fam in ('a44', 'a46', 'a47'):
                job = (fam, q['z'], q['l'])
                cells = [(lk, sk, k) for k in range(t[2], t[3])]
            elif fam == 'a48':
                job = (fam, q['z'], q['l'], q['r'])
                cells = [(lk, sk, 0)]
            elif fam == 'a49':
                job = (fam, q['arm'], q['z'], q['l'], q['r'], q['zone'])
                cells = [(lk, sk, 0)]
            else:
                job = (fam, q['arm'], q['z'], tuple(t[:6]))
                cells = [(lk, sk, 0)]
            key = (job, lk, sk, tuple(t))
            corners[key].add(tuple(q['c']))
            if tuple(q['c']) == (0, 0):
                for c in cells:
                    cover[job][c] += 1
            if out:
                out.write('\t'.join(map(str, [fam, json.dumps(job), json.dumps(t), lk, sk, q['c'], q['rec'][0], q['rec'][1],
                                              q['rec'][-2], e, '' if e is None else e / 2 ** 40])) + '\n')
        if out:
            out.close()
        cor_ok = all(sorted(v) == CORNERS for v in corners.values())
        st['corner_sets'] = len(corners)
        st['corners_complete'] = cor_ok
        # domains
        dom_ok = True
        dom_n = 0
        for job, cnt in cover.items():
            dom_n += 1
            if any(v != 1 for v in cnt.values()):
                dom_ok = False
            exp = expected_domain(job)
            if exp is not None:
                holes = exp - set(cnt)
                extra = set(cnt) - exp
                if extra:
                    dom_ok = False
                if holes:
                    st.setdefault('holes', {})[json.dumps(job)] = len(holes)
        st['cover_jobs'] = dom_n
        st['cover_exactly_once'] = dom_ok
    for fam, st in fam_stats.items():
        w = st.pop('where')
        st['hows'] = dict(st['hows'])
        if st['exact_max'] is not None:
            st['exact_max_float'] = st['exact_max'] / 2 ** 40
            st['worst'] = {k: w[k] for k in w if k in ('fam', 'z', 'l', 'r', 'arm', 'zone', 'test', 'spec', 'long', 'short', 'c', 'rec')}
        print(fam, json.dumps(st))
    print('step/ledger mismatches', len(bad))
    for d in bad[:20]:
        print('  MISMATCH', json.dumps(d)[:400])
    print('records with exact bound >= 0 or missing:', len(nonneg))
    for q in nonneg:
        print('  NONNEG', json.dumps(q))


LONG43 = [100, 200, 300, 400, 500, 600, 700, 750, 800, 850, 895]
LONG44 = [-51, 0, 100, 200, 300, 400, 500, 550, 600, 700, 800, 850, 900, 1000, 1101]
SHORT = [0, 100, 200, 300, 400, 450, 500, 550, 600, 700, 800, 900, 1000, 1100, 1200, 1334]
GRID50 = [-76, *range(0, 1301, 100), 1334]


def pairs(z, lg, sg=SHORT, sflag=0):
    Zt = min(z + 40, 100)
    return [((a, b, z, Zt, 1), (c, d, z, Zt, sflag)) for a, b in pairwise(lg) for c, d in pairwise(sg)]


def expected_domain(job):
    fam = job[0]
    if fam in ('a44', 'a46'):
        _, z, l = job
        P = [p for p in pairs(z, LONG43) if not (l >= 14 and p[0][1] <= 300)]
        nv = 25 if fam == 'a44' else 31
        return {(a, b, k) for a, b in P for k in range(nv)}
    if fam == 'a47':
        _, z, l = job
        return {(a, b, k) for a, b in pairs(z, LONG44) for k in range(25)}
    if fam == 'a48':
        _, z, l, r = job
        return {(a, b, 0) for a, b in pairs(z, LONG43) if not (l >= 14 and a[1] <= 300)}
    if fam == 'a49':
        _, arm, z, l, r, zone = job
        P = pairs(z, LONG43) if arm == 2 else pairs(z, LONG44)
        return {(a, b, 0) for a, b in P if not (arm == 2 and l >= 14 and a[1] <= 300)}
    return None          # a51: holes are the stored meridian cells (checked against the ledger)


if __name__ == '__main__':
    main()
