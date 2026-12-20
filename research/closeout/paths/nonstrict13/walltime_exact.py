"""Rigorous (outward-rounded interval) version of walltime_box.py: Lemma W wall-time lower bounds.

Same model and the same closed boxes as walltime_box.py, but every quantity is an mpmath interval
(iv, 80-bit, outward rounding), box ends and parameters are exact rationals, and
C_m(c) = cos(acos(c)/m)^m is evaluated with acos(c) = atan2(sqrt(1-c^2), c) in interval arithmetic.
Monotonicity used (all on closed boxes): C_m is nondecreasing in c on [-1, 1]; b/sqrt(1+b^2) is
increasing in b; all factors of F are nonnegative.  The auxiliary h of Lemma W may be any real, so
it is chosen by a float search and then rounded to an exact rational on a 1/2000 grid.

For each run the script prints, per b-interval of the paper's cutoff table, the certified lower
bound on the wall time 1/F and whether it is STRICTLY above the cutoff.
Run from the repository root:  python -B research/closeout/paths/nonstrict13/walltime_exact.py [all|thin]
Writes walltime_exact.log.  Uses up to 10 worker processes.
"""
import sys
from fractions import Fraction as Fr
from multiprocessing import Pool
from pathlib import Path

from mpmath import iv

sys.path.insert(0, str(Path(__file__).resolve().parent))
from walltime_box import best_h  # float search for a good h only (any h is valid)  # noqa: E402

iv.prec = 80
HERE = Path(__file__).resolve().parent


def I(x):
    x = Fr(x)
    return iv.mpf(x.numerator) / iv.mpf(x.denominator)


def C_hi(m, c):
    """upper bound of C_m at the point c (an mpf); C_m nondecreasing on [-1,1]."""
    c = iv.mpf(c)
    if c.b >= 1:
        return iv.mpf(1)
    if c.a <= -1:
        c = iv.mpf(-1)
    if m == 1:
        return iv.mpf(max(c.b, 0))
    th = iv.atan2(iv.sqrt(1 - c * c), c)
    return iv.cos(th / m) ** m


def F_box(b0, b1, z0, z1, beta, tau, i, m, side, h):
    B, Z = iv.mpf([I(b0).a, I(b1).b]), iv.mpf([I(z0).a, I(z1).b])
    beta, tau, h = I(beta), I(tau), I(h)
    g = iv.sqrt(1 + B ** 2)
    b1i = I(b1)
    r = C_hi(i, (b1i / iv.sqrt(1 + b1i ** 2)).b)          # r <= C_i(b1/g(b1))
    a = 1 + h * tau
    c = iv.sqrt(1 - Z)
    nx = iv.sqrt(a * a * (1 + beta * beta * Z) + h * h)
    num = -a * (B + beta * Z) + side * h * c
    cos = num / (g * nx)
    F = r * iv.mpf(nx.b) * C_hi(m, cos.b)
    return F.b                                              # upper bound of F on the box


def job(args):
    name, beta, tau, i, lo, hi, zmax, m, side, nb, a, nz, sub = args
    B0, B1 = lo + (hi - lo) * Fr(a, nb), lo + (hi - lo) * Fr(a + 1, nb)
    worst = 0
    for q in range(nz):
        Z0, Z1 = zmax * Fr(q, nz), zmax * Fr(q + 1, nz)
        hf = best_h(float(B0 + B1) / 2, float(Z0 + Z1) / 2, float(beta), float(tau), i, m, side)
        h = Fr(round(hf * 2000), 2000)
        for u in range(sub):
            b0, b1 = B0 + (B1 - B0) * Fr(u, sub), B0 + (B1 - B0) * Fr(u + 1, sub)
            for v in range(sub):
                z0, z1 = Z0 + (Z1 - Z0) * Fr(v, sub), Z0 + (Z1 - Z0) * Fr(v + 1, sub)
                worst = max(worst, F_box(b0, b1, z0, z1, beta, tau, i, m, side, h))
    wall = (1 / iv.mpf(worst)).a                            # lower bound of the wall time
    return name, B0, B1, wall


def runs(which):
    R = []

    def add(name, beta, tau, i, br, zmax, m, side, cuts, db=Fr(1, 400), dz=Fr(1, 200), sub=1):
        lo, hi = Fr(br[0]), Fr(br[1])
        nb = int(round((hi - lo) / db))
        nz = max(1, int(round(Fr(zmax) / dz)))
        R.append((name, [(name, Fr(beta), Fr(tau), i, lo, hi, Fr(zmax), m, side, nb, a, nz, sub)
                         for a in range(nb)], [(Fr(c[0]), Fr(c[1]), Fr(c[2])) for c in cuts]))
    if which == 'thin':
        add("4+8 L8 from L2 (order 7), fine", '.6', '.16', 2, ('.10', '.895'), '.10', 7, +1,
            [('.10', '.20', '2.25'), ('.20', '.30', '2.19'), ('.30', '.40', '2.145'), ('.40', '.50', '2.09'),
             ('.50', '.60', '2.06'), ('.60', '.70', '2.04'), ('.70', '.895', '2.03')], sub=8)
        add("4+8 L8 from L3 (order 6), fine", '.6', '.16', 3, ('-.051', '1.101'), '.10', 6, +1,
            [('-.051', '1.101', '2.026')], sub=8)
        add("4+8 L7 from L2 (order 6), fine", '.6', '.16', 2, ('.10', '.895'), '.10', 6, +1,
            [('.10', '.895', '2.25')], sub=8)
        add("5+7 L7 from L2 (order 6), fine", '.6', '.07', 2, ('.10', '.80'), '.08', 6, +1,
            [('.10', '.80', '2.14')], sub=8)
        add("5+7 L7 from L3 (order 5), fine", '.6', '.07', 3, ('-.14', '1.70'), '.08', 5, +1,
            [('-.14', '.80', '2.14'), ('.80', '1.70', '2.32')], sub=8)
        return R
    add("4+8 L7 from L3 (order 5)", '.6', '.16', 3, ('-.051', '1.101'), '.10', 5, +1, [('-.051', '1.101', '2.25')])
    add("4+8 L6 from L2 (order 5)", '.6', '.16', 2, ('.10', '.895'), '.10', 5, +1, [('.10', '.895', '2.32')])
    add("4+8 L6 from L3 (order 4)", '.6', '.16', 3, ('-.051', '1.101'), '.10', 4, +1, [('-.051', '1.101', '2.32')])
    add("4+8 S4 from S2 (order 3)", '.6', '.16', 2, ('0', '1.334'), '.10', 3, -1, [('0', '1.334', '2.32')])
    add("4+8 S4 from S3 (order 2)", '.6', '.16', 3, ('-.076', '1.334'), '.10', 2, -1, [('-.076', '1.334', '2.32')])
    add("5+7 L6 from L2 (order 5)", '.6', '.07', 2, ('.10', '.80'), '.08', 5, +1, [('.10', '.80', '2.32')])
    add("5+7 L6 from L3 (order 4)", '.6', '.07', 3, ('-.14', '1.70'), '.08', 4, +1, [('-.14', '1.70', '2.32')])
    add("5+7 S5 from S2 (order 4)", '.6', '.07', 2, ('.08', '1.334'), '.08', 4, -1, [('.08', '1.334', '2.32')])
    add("5+7 S5 from S3 (order 3)", '.6', '.07', 3, ('-.09', '1.62'), '.08', 3, -1, [('-.09', '1.62', '2.32')])
    add("6+6 pole 6 from pivot 2 (order 5)", '.36', '0', 2, ('.10', '1.4'), '.0576', 5, +1, [('.10', '1.4', '2.32')])
    add("6+6 pole 6 from pivot 3 (order 4)", '.36', '0', 3, ('-.02', '1.3'), '.0576', 4, +1, [('-.02', '1.3', '2.32')])
    return R


def main():
    which = sys.argv[1] if len(sys.argv) > 1 else 'all'
    R = runs(which)
    jobs = [j for _, js, _ in R for j in js]
    with Pool(10) as pool:
        out = pool.map(job, jobs, chunksize=4)
    res = {}
    for name, B0, B1, wall in out:
        res.setdefault(name, []).append((B0, B1, wall))
    lines, allok = [], True
    for name, _, cuts in R:
        rs = res[name]
        lines.append(f'{name}: certified min wall time {float(min(w for *_, w in rs)):.5f}')
        for lo, hi, T in cuts:
            w = min(w for b0, b1, w in rs if b0 >= lo and b1 <= hi)
            Ti = I(T).b
            ok = w > Ti
            allok &= ok
            lines.append(f'    b in [{float(lo):.3f}, {float(hi):.3f}]: wall >= {float(w):.5f}  cutoff {float(T)}  '
                         f'margin {float(w - Ti):+.5f}  {"ok" if ok else "FAIL"}')
    lines.append(f'{which}: all strictly above their cutoffs: {allok}')
    text = '\n'.join(lines)
    print(text)
    with open(HERE / 'walltime_exact.log', 'a', encoding='utf-8') as f:
        f.write(text + '\n')


if __name__ == '__main__':
    main()
