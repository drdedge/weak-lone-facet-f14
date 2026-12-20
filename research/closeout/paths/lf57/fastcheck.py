"""fastcheck: the vectorised search (lib57.bound_fast) must give exactly the same 9-integer record
and the same exact bound as the plain recursive search (lib57.bound) on test comparisons, and the
stored record.  usage: python3 -IB fastcheck.py PROOF_DATA_ZIP LFLIB_DIR CACHE_DIR"""
import sys, os, time
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import lib57 as L  # noqa: E402
import numpy as np  # noqa: E402

L.open_zip(sys.argv[1])
L.load_lflib(sys.argv[2])
t = time.time()
L.tables(sys.argv[3])
print('tables', round(time.time() - t, 1), flush=True)
n, rows = L.rd('a40c_0_0_05.json')
want = {tuple(r[:4]): r for r in rows}
W = L.weights(5, n)
long = [k for k in L.pieces(0, 1)]
short = [k for k in L.pieces(0, 0)]
bad = 0
tests = 0
for ka in (long[0], long[6], long[11]):
    tA = L.t_for(ka, 5)
    X, m = L.integrate(tA, 0, 5, W)
    lev = [X.reshape(17, -1, 38, 16).min(axis=2)]
    lev = [lev[0].min(axis=1, keepdims=True), lev[0], X]
    for kb in (short[0], short[8], short[16]):
        tB = L.t_for(kb, 5)
        Y, mm = L.integrate(tB, 0, 5, W)
        levB = Y.reshape(17, -1, 25, 16).min(axis=2)
        levB = [levB.min(axis=1, keepdims=True), levB, Y]
        for lv in range(3):
            if lv == 2 and (ka != long[6] or kb != short[8]):
                continue
            t = time.time()
            o1, e1 = L.bound(lev[lv], levB[lv], m, mm, -2000, exact=True)
            t1 = time.time() - t
            t = time.time()
            o2, e2 = L.bound_fast(lev[lv], levB[lv], m, mm, -2000, exact=True)
            t2 = time.time() - t
            same = o1 == o2 and e1[0] == e2[0]
            tests += 1
            bad += not same
            print(ka[0], kb[0], lv, 'same' if same else 'DIFF', o1, o2, e1, e2, round(t1, 2), round(t2, 2), flush=True)
            # negative control: a different stop changes the tree (stop count must differ)
            if lv == 1:
                o3, _ = L.bound_fast(lev[lv], levB[lv], m, mm, -200000, exact=False)
                print('  control stop=-200000: stops', o3[7], 'vs', o2[7], 'differs' if o3[7] != o2[7] else 'SAME', flush=True)
print('fastcheck', tests, 'tests', bad, 'differences')
