"""summ66: summarise logs/rec66_all.jsonl into logs/records66.tsv and a verdict block.
usage: python3 -IB summ66.py JSONL TSV"""
import sys, json
from fractions import Fraction as F
rows = [json.loads(l) for l in open(sys.argv[1])]
keys = sorted({(r['s'], r['b'], r['k']) for r in rows})
assert len(keys) == len(rows)
with open(sys.argv[2], 'w') as f:
    f.write('s\tt\tb\tk\tm\tn_stored\tn_ours\tcount_stored\tcount_ours\tg_stored\tg_ours\tsc_stored\tsc_ours'
            '\tworst_stored\tworst_ours\tPhi_hi_exact\tPhi_hi_float\tPhi_neg\n')
    for r in sorted(rows, key=lambda r: (r['s'], r['b'], r['k'])):
        f.write('\t'.join(str(x) for x in [r['s'], r['t'], r['b'], r['k'], r['m'], r['n_stored'], r['n_ours'],
                r['count_stored'], r['count_ours'], r['g_stored'], r['g_ours'], r['sc_stored'], r['sc_ours'],
                ','.join(map(str, r['worst_stored'])), ','.join(map(str, r['worst_ours'])), r['Phi_hi'],
                f"{r['Phi_hi_float']:.10e}", r['Phi_neg']]) + '\n')
n = len(rows)
print('records', n)
print('n reproduced', sum(r['n_stored'] == r['n_ours'] for r in rows))
print('Pareto count reproduced', sum(r['count_stored'] == r['count_ours'] for r in rows))
print('g reproduced', sum(r['g_stored'] == r['g_ours'] for r in rows))
print('sc reproduced', sum(r['sc_stored'] == r['sc_ours'] for r in rows))
print('worst entry reproduced', sum(r['worst_stored'] == r['worst_ours'] for r in rows))
print('exact-score argmax = archive argmax', sum(r['Phi_entry'] == r['worst_ours'] for r in rows))
neg = [r for r in rows if r['Phi_neg']]
print('Phi_hi < 0', len(neg), 'of', n)
w = max(rows, key=lambda r: F(r['Phi_hi']))
print('largest exact upper bound Phi_hi', w['Phi_hi_float'], 'at', (w['s'], w['b'], w['k']),
      'stored g+sc', w['g_stored'] + w['sc_stored'])
gs = max(rows, key=lambda r: r['g_stored'] + r['sc_stored'])
print('largest stored g+sc', gs['g_stored'] + gs['sc_stored'], 'at', (gs['s'], gs['b'], gs['k']), 'Phi_hi', gs['Phi_hi_float'])
d = [r['Phi_hi_float'] - (r['g_stored'] + r['sc_stored']) / 1e7 for r in rows]
print('Phi_hi - (g+sc)/1e7: min %.3e max %.3e (exact bound is below the integer one)' % (min(d), max(d)))
for r in rows:
    if not r['Phi_neg']:
        print('NONNEGATIVE RECORD', json.dumps(r))
