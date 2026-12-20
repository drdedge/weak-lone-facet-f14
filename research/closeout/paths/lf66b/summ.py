"""summ: verdict counts for rec26/rec27 output (one JSON line per record) and a per-record TSV.
usage: python3 -IB summ.py IN.jsonl OUT.tsv"""
import sys, json
from fractions import Fraction as F
rows = [json.loads(l) for l in open(sys.argv[1])]
keys = ['n', 'count', 'g', 'sc', 'worst']
eq = {k: sum(r[k + '_stored'] == r[k + '_ours'] for r in rows) for k in keys}
neg = sum(F(r['Phi_hi']) < 0 for r in rows)
best = max(rows, key=lambda r: F(r['Phi_hi']))
d = [float(F(r['Phi_hi']) - F(r['g_stored'] + r['sc_stored'], 10 ** 7)) for r in rows]
same = sum(r['Phi_entry'] == r['worst_ours'] for r in rows)
print('records', len(rows), 'distinct keys', len({(r.get('s'), r['b'], r['k']) for r in rows}))
print('stored == ours:', eq)
print('exact Phi_hi < 0:', neg, '/', len(rows), '; maximising entry = archive worst entry:', same)
print('largest Phi_hi', best['Phi_hi_float'], 'at', {k: best.get(k) for k in ('s', 't', 'b', 'k')},
      'stored g+sc', best['g_stored'] + best['sc_stored'])
print('Phi_hi - (g+sc)/1e7 in [%.3e, %.3e]' % (min(d), max(d)))
print('entries in the Pareto fronts', sum(r['count_ours'] for r in rows))
bad = [r for r in rows if not F(r['Phi_hi']) < 0]
for r in bad:
    print('NONNEGATIVE RECORD', json.dumps(r))
with open(sys.argv[2], 'w') as fh:
    fh.write('s\tt\tb\tk\tm\tn\tcount\tg\tsc_stored\tsc_ours\tPhi_hi_float\tPhi_neg\tPhi_hi_exact\n')
    for r in rows:
        fh.write('\t'.join(str(x) for x in [r.get('s', 0), r.get('t', 240), r['b'], r['k'], r['m'], r['n_ours'],
                 r['count_ours'], r['g_ours'], r['sc_stored'], r['sc_ours'], r['Phi_hi_float'], r['Phi_neg'], r['Phi_hi']]) + '\n')
print('ALL REPRODUCED AND NEGATIVE' if all(v == len(rows) for v in eq.values()) and neg == len(rows) else 'NOT ALL')
