"""Merge the census tie ledger.

Inputs (read only, unchanged):
  ../censusties/tie_status.tsv        12,486 trees: 12,414 YES / 67 YES-A / 5 UNKNOWN
  ../replay67/tie_status_update.tsv   67 rows: the YES-A trees replayed to YES (NB item 55)
  T5888, T6597                        YES at ties (../ties5888, NB item 51)
Output: tie_status_merged.tsv (tree_id, status, basis, source).
Statuses: YES (excluded at ties) or LIVE (the three live arms, which go through the preprint route).
Usage: cd /tmp && python3 -IB <this dir>/merge.py <this dir>
"""
import csv, sys, os, hashlib
d = sys.argv[1]
P = os.path.dirname(os.path.abspath(d.rstrip('/')))
def rows(p):
    with open(p, newline='') as f:
        return list(csv.DictReader(f, delimiter='\t'))
base = rows(os.path.join(P, 'censusties', 'tie_status.tsv'))
upd = rows(os.path.join(P, 'replay67', 'tie_status_update.tsv'))
assert len(base) == 12486 and len({r['tree_id'] for r in base}) == 12486
yesa = {r['tree_id'] for r in base if r['new_tie_status'] == 'YES-A'}
unk = {r['tree_id'] for r in base if r['new_tie_status'] == 'UNKNOWN'}
assert len(yesa) == 67 and unk == {'5888', '6597', '7077', '7509', '7719'}
assert len(upd) == 67 and {r['tree_id'] for r in upd} == yesa and all(r['status'] == 'YES' for r in upd)
updm = {r['tree_id']: r for r in upd}
LIVE = {'7077': '4+8 live arm: preprint route (paths/lf48, lf48b, lf48d)',
        '7509': '5+7 live arm: preprint route (paths/lf57, lf57v, lf57a)',
        '7719': '6+6 live arm: preprint route (paths/lf66, lf66b, lf66c, lf66d, lf66r)'}
out = []
for r in base:
    t, s = r['tree_id'], r['new_tie_status']
    if s == 'YES':
        out.append((t, 'YES', r['basis'], 'censusties'))
    elif s == 'YES-A':
        u = updm[t]
        out.append((t, 'YES', 'replayed (NB 55): ' + u['reader'] + '; margin: ' + u['min_margin'], 'replay67'))
    elif t in ('5888', '6597'):
        out.append((t, 'YES', 'excluded at ties, #192 closures reviewed and replayed (NB 51)', 'ties5888'))
    else:
        out.append((t, 'LIVE', LIVE[t], 'nonstrict13 + Lone Facet records'))
n = {}
for o in out:
    n[o[1]] = n.get(o[1], 0) + 1
assert n == {'YES': 12483, 'LIVE': 3}, n
p = os.path.join(d, 'tie_status_merged.tsv')
with open(p, 'w', newline='') as f:
    w = csv.writer(f, delimiter='\t', lineterminator='\n')
    w.writerow(['tree_id', 'status', 'basis', 'source'])
    w.writerows(out)
src = {}
for o in out:
    src[o[3]] = src.get(o[3], 0) + 1
print('trees', len(out), 'YES', n['YES'], 'LIVE', n['LIVE'], 'by source', dict(sorted(src.items())))
print('sha256', hashlib.sha256(open(p, 'rb').read()).hexdigest())
