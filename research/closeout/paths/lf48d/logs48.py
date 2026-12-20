"""lf48d/logs48.py -- data-level consistency of stored archive logs with the 4+8 text (S48g).

Stdlib only.  Run:  python3 -IB logs48.py PROOF_DATA_ZIP
Reads archive *.log members as text.  This checks only that the stored outputs say what the paper
says (labels: the computations behind them stay A).
"""
import sys, zipfile

OK = []


def check(name, cond, info=''):
    OK.append((name, bool(cond)))
    print(('PASS ' if cond else 'FAIL ') + name + ('  ' + str(info) if info != '' else ''), flush=True)


def main():
    z = zipfile.ZipFile(sys.argv[1]); n = {m.split('/')[-1]: m for m in z.namelist()}
    txt = lambda b: z.read(n[b]).decode('utf-8-sig').splitlines()
    # arms.tex:1994-2003: thresholds and sums of the two lower bounds (1e-6) on four z bands of width .02
    paper = {'h42M.log': ([37300000, 38150000, 39000000, 39850000], [373, 293, 1229, 210]),
             'h42Q.log': ([35800000, 36230000, 36660000, 37090000], [6, 322, 209, 1781])}
    for f, (thr, sums) in paper.items():
        rows = [l.split() for l in txt(f) if l.strip()]
        got = []
        for b in range(4):
            a, c = rows[2 * b], rows[2 * b + 1]
            assert int(a[1]) == thr[b] and int(c[1]) == -thr[b]
            assert int(a[2]) == 20000 * b and int(a[3]) == 20000 * (b + 1)   # z bands [.02b, .02(b+1)]
            got.append(int(a[-1]) - int(a[1]) + int(c[-1]) - int(c[1]))
        check(f'{f}: thresholds and z bands as in arms.tex; sums of lower bounds = {got}', got == sums)
        check(f'{f}: every sum strictly positive (strict violation of the section ratio)', all(g > 0 for g in got))
    # arms.tex:2027-2031: z41lower boxes [-.300,-.05] with S2 and [-.300,0] with S3, transverse [-1,-.5]
    sq = [l.split('[')[1].split(']')[0] for l in txt('z41lower.log') if l.startswith('square')]
    p = [list(map(int, s.split(','))) for s in sq]
    check('z41lower.log: d_3^L in [-.300,-.05] (S2) and [-.300,0] (S3), transverse in [-1,-.5]',
          p[0][:2] == [-300000, -50000] and p[1][:2] == [-300000, 0] and p[0][8:10] == [-1000000, -500000]
          and p[1][8:10] == [-1000000, -500000])
    check('z41lower.log: short pivot d ranges [0,.8] (S2) and [-.076,.8] (S3), a_S >= .78',
          p[0][4:7] == [0, 800000, 780000] and p[1][4:7] == [-76000, 800000, 780000])
    # arms.tex:2023-2027: z41extension covers .316 <= s <= .5 for both scale orders (K and O kernels)
    ext = [l.split() for l in txt('z41extension.log')]
    for ker in ('K', 'O'):
        for order in ('14', '41'):
            segs = sorted((int(a[3]), int(a[4])) for a in ext if a[0] == 'pass' and a[1] == ker and a[2] == order)
            ok = segs[0][0] == 316 and segs[-1][1] == 500 and all(x[1] == y[0] for x, y in zip(segs, segs[1:]))
            check(f'z41extension.log {ker} order {order}: pass segments tile s in [.316,.500]', ok, segs)
    nf = sum(1 for nm, c in OK if not c)
    print('SUMMARY', len(OK), 'checks', nf, 'failed')


if __name__ == '__main__':
    main()
