"""summ57: summarise the regenerated 5+7 records (JSONL from rec57.py / rec3.py).

For every family: number of records, number reproduced bit for bit (all 9 integers, plus the
level / mode fields), the largest stored score, the largest exact bound (ours), the record that
attains it, and every record whose exact bound is >= 0 (printed in full).  Also checks that the
regenerated keys are exactly the stored keys (each stored record regenerated once).
Writes a compact TSV (family, key, stored score, exact bound as an integer in 2^-40 and as float,
match) next to the summary.

usage: python3 -IB summ57.py PROOF_DATA_ZIP OUT_TSV JSONL ...
"""
import sys, json, zipfile
from collections import defaultdict


def stored_keys(z, fam):
    rd = lambda n: json.loads(z.read('tmp/' + n))
    keys = set()
    if fam == 'body':
        for zz in (0, 40):
            for p in (0, 1):
                for i in range(-1, 15):
                    for r in rd(f'a40c_{zz}_{p}_{i + 1:02d}.json')[1]:
                        keys.add(('body', zz, p, i, *r[:4]))
    elif fam == 'tail':
        for zz in (0, 40):
            for i in (-2, 15, -1):
                for j in ((0,) if i == -1 else (0, 9, 12)):
                    for r in rd(f'a39out_{zz}_{i + 2}_{j}.json')[1]:
                        keys.add(('tail', zz, i, j, *r[:4]))
    elif fam == 'edge':
        for zz, i, j, k, rows in rd('a40edge.json'):
            for r in rows:
                keys.add(('edge', zz, i, j, *r[:3]))
    elif fam == 'core':
        for zz in (0, 40):
            for p in (0, 1):
                for i in range(15):
                    for r in rd(f'a41core_{zz}_{p}_{i}.json')[1]:
                        keys.add(('core', zz, p, i, *r[:4]))
    elif fam == 'outer':
        for zz in (0, 40):
            for i in (-1, 14, -2, 15):
                g = [0, 16] if i in (-1, 14) or zz == 0 else [0, 6, 9, 12, 16]
                for j in g[:-1]:
                    for r in rd(f'h41out_{zz}_{i + 2}_{j}.json')[3]:
                        keys.add(('outer', zz, i, j, *r[:4]))
    elif fam == 'high':
        for m in ('head', 'body', 'flip'):
            for zz in (0, 40):
                for r in rd(f'h40out_{m}_{zz}.json')[1]:
                    keys.add(('high', m, zz, *r[:4]))
    return keys


def main():
    z = zipfile.ZipFile(sys.argv[1])
    out = open(sys.argv[2], 'w')
    out.write('family\tkey\tstored_s\texact_2^-40\texact\tmatch\n')
    fams = defaultdict(list)
    for f in sys.argv[3:]:
        for line in open(f):
            r = json.loads(line)
            fams[r['key'][0]].append(r)
    allok = True
    for fam, R in fams.items():
        keys = [tuple(r['key']) for r in R]
        dup = len(keys) - len(set(keys))
        sk = stored_keys(z, fam)
        complete = set(keys) == sk
        nmatch = sum(r['match'] for r in R)
        sidx = 1 if fam in ('body', 'core') else 0     # body/core rows carry level (and mode) first
        if fam == 'core':
            sidx = 2
        ss = [r['stored'][sidx] for r in R]
        worst = max(R, key=lambda r: r['exact'])
        nonneg = [r for r in R if r['exact'] >= 0]
        allok &= (nmatch == len(R)) and not nonneg and not dup
        print(f'{fam}: records {len(R)} (stored {len(sk)}; regenerated key set == stored key set: {complete}; duplicates {dup})')
        print(f'   reproduced bit for bit: {nmatch}/{len(R)}')
        print(f'   largest stored score s: {max(ss)} (x1e-7)   largest exact bound: {worst["exact_f"]:.6e}  at {worst["key"]}  (stored {worst["stored"]})')
        print(f'   records with exact bound >= 0: {len(nonneg)}')
        for r in nonneg:
            print('   NONNEG', json.dumps(r))
        bad = [r for r in R if not r['match']]
        for r in bad[:20]:
            print('   MISMATCH', json.dumps(r))
        gap = max((r['exact_f'] - r['stored'][sidx] * 1e-7) for r in R)
        gap2 = min((r['exact_f'] - r['stored'][sidx] * 1e-7) for r in R)
        print(f'   exact - stored/1e7 in [{gap2:.3e}, {gap:.3e}]')
        for r in R:
            out.write(f"{fam}\t{','.join(map(str, r['key']))}\t{r['stored'][sidx]}\t{r['exact']}\t{r['exact_f']:.9e}\t{int(r['match'])}\n")
    print('ALL', 'OK' if allok else 'NOT OK')


if __name__ == '__main__':
    main()
