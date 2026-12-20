"""grule: the stored g with the archive's own cube-root rule (floor of (n/m)^(1/3) at 1e-10, re-typed from
the TEXT of tmp/a16cross.py rd()), then g = ceil(1e7 G(a)) exactly; compares with the stored g.
usage: python3 -IB grule.py REC.jsonl"""
import sys, json
from fractions import Fraction as F
from math import ceil
U = 10 ** 10


def icbrt(u):
    r = 1 << ((u.bit_length() + 2) // 3)
    while r ** 3 > u:
        r = (2 * r + u // r ** 2) // 3
    while (r + 1) ** 3 <= u:
        r += 1
    assert r ** 3 <= u < (r + 1) ** 3
    return r


ok = 0; n = 0
for line in open(sys.argv[1]):
    r = json.loads(line)
    a = F(icbrt(r['n_stored'] * U ** 3 // r['m']), U)
    G = F(3, 16) * max(F(0), 2 - a) ** 2 * (1 + 3 / a ** 2 + 2 / a ** 3) ** 2
    g = ceil(10 ** 7 * G)
    n += 1; ok += g == r['g_stored']
    if g != r['g_stored']:
        print('differs', r.get('s'), r['b'], r['k'], g, r['g_stored'])
print('archive cube-root rule reproduces stored g:', ok, '/', n)
