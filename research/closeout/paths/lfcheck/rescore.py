"""T3b: exact re-score of terminal records with lflib.score_hi (Fractions, outward rounding, G squared).

Input: JSONL, one record per line. Two layouts are accepted.

  (1) check_records layout (paths/sandwich/check_records.py docstring):
      {"id", "arm", "cell", "record": {"m", "b", "n+", "n-", "l+", "l-"}, "score"}
      numbers may be ints, decimal strings or "p/q" strings; "unit" (optional, default 1) divides
      every record field and the claimed score (e.g. "unit": 10000000 for the archive's 1e-7 units).
  (2) lf66 / lf66b rebuild logs (rec66_all.jsonl, rec26_all.jsonl, rec27_all.jsonl): keys
      s, t, b, k, m, n_ours, Phi_record = [n+, l+, n-, l-] (maximising entry), Phi_hi, g_ours, sc_ours,
      all in 1e-7 units. The claimed score is (g_stored + sc_stored)/1e7, the archive's stored
      integer bound.

A record FAILS if its exact upper bound is >= 0 (the tie 0 counts as a failure) while the claimed
score is < 0. For layout (2) the exact bound must also equal the logged Phi_hi exactly.
Prints every failure in full and the worst (largest) exact bound per arm.

  python -IBS rescore.py LFLIB_DIR FILE.jsonl[@ARM] [FILE.jsonl[@ARM] ...]
  python -IBS rescore.py LFLIB_DIR --selftest    (a tampered record must FAIL)
"""
import json, sys
from fractions import Fraction as Fr
from pathlib import Path


def num(x):
    if x is None:
        return None
    if isinstance(x, str):
        return Fr(x)          # "p/q" or a decimal string, exact
    if isinstance(x, float):
        return Fr(repr(x))    # the decimal the float prints as
    return Fr(x)


def selftest():
    """layout (1): the first a24 record (s = 0, b = .10, k = 1), as logged by lf66, and copies with
    m raised by 2% and with l+ lowered by 2%: the original must pass, both copies must FAIL."""
    import tempfile, os
    base = {'id': 'a24-s0-b100-k1000', 'arm': '6+6', 'unit': 10 ** 7,
            'record': {'m': 63463178, 'b': 458612250, 'n+': 573249476, 'l+': 548411319,
                       'n-': 470891591, 'l-': 466157612}, 'score': 36026 - 39841}
    hi_m = json.loads(json.dumps(base)); hi_m['id'] += '-m+2%'
    hi_m['record']['m'] = '%d/50' % (base['record']['m'] * 51)
    lo_l = json.loads(json.dumps(base)); lo_l['id'] += '-l+-2%'
    lo_l['record']['l+'] = '%d/50' % (base['record']['l+'] * 49)
    path = os.path.join(tempfile.mkdtemp(), 'self.jsonl')
    with open(path, 'w') as fh:
        for r in (base, hi_m, lo_l):
            fh.write(json.dumps(r) + '\n')
    return path


def main(argv):
    if len(argv) < 2:
        sys.exit(__doc__)
    sys.path.insert(0, str(Path(argv[0]).resolve()))
    import lflib
    assert lflib.G_hi(Fr(1)) == Fr(27, 4), 'lflib without the outer square of G'
    if argv[1] == '--selftest':
        argv = [argv[0], selftest()]
        expect_fail = 2
    else:
        expect_fail = None
    worst = {}
    nrec = nfail = nmis = nclaim = nabove = 0
    for spec in argv[1:]:
        path, _, arm_override = spec.partition('@')
        for ln, line in enumerate(open(path, encoding='utf-8'), 1):
            line = line.strip()
            if not line:
                continue
            r = json.loads(line)
            nrec += 1
            if 'record' in r:
                u = num(r.get('unit', 1))
                R = r['record']
                m, b = num(R['m']) / u, num(R['b']) / u
                n = [None if R['n+'] in (None, 'inf') else num(R['n+']) / u,
                     None if R['n-'] in (None, 'inf') else num(R['n-']) / u]
                l = [num(R['l+']) / u, num(R['l-']) / u]
                claimed = None if r.get('score') is None else num(r['score']) / u
                arm, rid, logged = r['arm'], r.get('id', '%s:%d' % (path, ln)), None
            else:
                U = Fr(10 ** 7)
                m, b = Fr(r['m']) / U, Fr(r['n_ours']) / U
                np_, lp, nm, lm = r['Phi_record']
                n, l = [Fr(np_) / U, Fr(nm) / U], [Fr(lp) / U, Fr(lm) / U]
                claimed = Fr(r['g_stored'] + r['sc_stored'], 10 ** 7)    # the archive's own claim
                arm = '6+6'
                rid = '%s %s s=%s t=%s b=%s k=%s' % (Path(path).name, r.get('tag', ''), r.get('s'),
                                                     r.get('t'), r['b'], r['k'])
                logged = Fr(r['Phi_hi'])
            if arm_override:
                arm = arm_override
            hi = lflib.score_hi(m, b, n, l)
            bad = hi >= 0 and (claimed is None or claimed < 0)
            if claimed is not None:
                nclaim += 1
                nabove += hi > claimed
            if logged is not None and hi != logged:
                nmis += 1
                print('MISMATCH %s: exact %s (%.9e) vs logged Phi_hi %.9e' % (rid, hi, float(hi), float(logged)))
            if bad:
                nfail += 1
                print('FAILURE %s: exact upper bound %s (%.9e) >= 0, claimed %s' % (rid, hi, float(hi), claimed))
                print('   record m=%s b=%s n=%s l=%s' % (m, b, n, l))
            if arm not in worst or hi > worst[arm][0]:
                worst[arm] = (hi, rid, claimed)
    for arm, (hi, rid, claimed) in sorted(worst.items()):
        print('worst %s: exact upper bound %.9e at %s (claimed %s)'
              % (arm, float(hi), rid, 'n/a' if claimed is None else '%.7e' % float(claimed)))
    print('records %d, FAILURE %d, mismatch with logged exact bound %d' % (nrec, nfail, nmis))
    print('records with a claimed score %d; exact bound above the claim in %d '
          '(informational: the claim is the archive\'s own rounding)' % (nclaim, nabove))
    if expect_fail is not None:
        ok = nfail == expect_fail and nrec == 3
        print('selftest %s (expected exactly %d FAILURE of 3)' % ('PASS' if ok else 'FAIL', expect_fail))
        return 0 if ok else 1
    return 1 if (nfail or nmis or nrec == 0) else 0


if __name__ == '__main__':
    sys.exit(main(sys.argv[1:]))
