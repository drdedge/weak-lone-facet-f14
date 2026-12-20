"""Box-wise upper bounds for the envelope support of a zero row (q.K = 0).

On each closed box [b0,b1] x [z0,z1] fix one h (chosen at the box centre) and bound
    F(b,z,h) = r |X_h| C_m(n.X_h/|X_h|),  X_h = -J + hK,  r = C_i(b/g)  (k = 1, worst)
from above by monotone interval evaluation.  Then -q.J <= F_hi for every zero pole
m-1 steps after the pivot, so its wall time is at least 1/F_hi on the box.
Floating point with a relative slack of 1e-9 on the final value (not a formal proof).
"""
import math, sys

def C(m, c):
    c = max(-1.0, min(1.0, c))
    if m == 1:
        return max(c, 0.0)
    return math.cos(math.acos(c) / m) ** m

def imul(a, b):
    p = (a[0] * b[0], a[0] * b[1], a[1] * b[0], a[1] * b[1])
    return (min(p), max(p))

def iadd(a, b):
    return (a[0] + b[0], a[1] + b[1])

def isc(k, a):
    return (min(k * a[0], k * a[1]), max(k * a[0], k * a[1]))

def F_point(b, z, beta, tau, i, m, side, h):
    g = math.sqrt(1 + b * b)
    r = C(i, b / g)
    s, c = math.sqrt(z), math.sqrt(1 - z)
    a = 1 + h * tau
    X = (-a, h, -beta * s * a)
    nx = math.sqrt(X[0] ** 2 + X[1] ** 2 + X[2] ** 2)
    num = -(b + beta * z) * a + side * c * h
    return r * nx * C(m, num / (g * nx))

def best_h(b, z, beta, tau, i, m, side):
    hs = [k / 20.0 for k in range(-160, 161)]
    h0 = min(hs, key=lambda h: F_point(b, z, beta, tau, i, m, side, h))
    hs = [h0 + k / 2000.0 for k in range(-100, 101)]
    return min(hs, key=lambda h: F_point(b, z, beta, tau, i, m, side, h))

def F_box(b0, b1, z0, z1, beta, tau, i, m, side, h):
    gb = sorted([math.sqrt(1 + b0 * b0), math.sqrt(1 + b1 * b1)])
    if b0 <= 0 <= b1:
        gb[0] = 1.0
    g = (gb[0], gb[1])
    d_hi = b1 / math.sqrt(1 + b1 * b1)
    r_hi = C(i, d_hi)
    z = (z0, z1)
    s = (math.sqrt(z0), math.sqrt(z1))
    c = (math.sqrt(1 - z1), math.sqrt(1 - z0))
    a = 1 + h * tau
    nx2 = iadd(isc(a * a, iadd((1.0, 1.0), isc(beta * beta, z))), (h * h, h * h))
    nx = (math.sqrt(nx2[0]), math.sqrt(nx2[1]))
    num = iadd(isc(-a, iadd((b0, b1), isc(beta, z))), isc(side * h, c))
    den = imul(g, nx)  # positive
    cos_hi = max(num[1] / den[0], num[1] / den[1])
    return r_hi * nx[1] * C(m, min(1.0, cos_hi)) * (1 + 1e-9)

def run(name, beta, tau, i, brange, zmax, m, side, cuts, db=.0025, dz=.005, sub=1):
    nb = int(round((brange[1] - brange[0]) / db))
    nz = max(1, int(round(zmax / dz)))
    res = []
    for a in range(nb):
        B0 = brange[0] + (brange[1] - brange[0]) * a / nb
        B1 = brange[0] + (brange[1] - brange[0]) * (a + 1) / nb
        worst = 0.0
        for q in range(nz):
            Z0, Z1 = zmax * q / nz, zmax * (q + 1) / nz
            h = best_h((B0 + B1) / 2, (Z0 + Z1) / 2, beta, tau, i, m, side)
            for u in range(sub):
                b0, b1 = B0 + (B1 - B0) * u / sub, B0 + (B1 - B0) * (u + 1) / sub
                for v in range(sub):
                    z0, z1 = Z0 + (Z1 - Z0) * v / sub, Z0 + (Z1 - Z0) * (v + 1) / sub
                    worst = max(worst, F_box(b0, b1, z0, z1, beta, tau, i, m, side, h))
        res.append((B0, B1, 1 / worst))
    print(name, "  certified min wall time %.4f" % min(t for _, _, t in res))
    for lo, hi, T in cuts:
        sub = [t for (b0, b1, t) in res if b0 >= lo - 1e-12 and b1 <= hi + 1e-12]
        print("    b in [%.3f,%.3f]: wall >= %.4f   (paper cutoff %.3f)  %s"
              % (lo, hi, min(sub), T, "ok" if min(sub) > T else "FAIL"))
    sys.stdout.flush()

if __name__ == '__main__':
    which = sys.argv[1] if len(sys.argv) > 1 else 'all'
    if which == 'thin48':
        run("4+8 L8 from L2 (order 7), fine", .6, .16, 2, (.40, .895), .10, 7, +1,
            [(.40, .50, 2.09), (.50, .60, 2.06), (.60, .70, 2.04), (.70, .895, 2.03)], sub=8)
        run("4+8 L8 from L3 (order 6), fine", .6, .16, 3, (-.051, 1.101), .10, 6, +1, [(-.051, 1.101, 2.026)], sub=8)
        run("4+8 L7 from L2 (order 6), fine", .6, .16, 2, (.10, .895), .10, 6, +1, [(.10, .895, 2.25)], sub=8)
    if which == 'thin48b':
        run("4+8 L8 from L2 (order 7), fine, low b", .6, .16, 2, (.10, .40), .10, 7, +1,
            [(.10, .20, 2.25), (.20, .30, 2.20), (.30, .40, 2.145)], sub=8)
    if which == 'thin57':
        run("5+7 L7 from L2 (order 6), fine", .6, .07, 2, (.10, .80), .08, 6, +1, [(.10, .80, 2.14)], sub=8)
        run("5+7 L7 from L3 (order 5), fine", .6, .07, 3, (-.14, 1.70), .08, 5, +1,
            [(-.14, .80, 2.14), (.80, 1.70, 2.32)], sub=8)
    if which in ('all', '48'):
        run("4+8 L8 from L2 (order 7)", .6, .16, 2, (.10, .895), .10, 7, +1,
            [(.10, .20, 2.25), (.20, .30, 2.19), (.30, .40, 2.13), (.40, .50, 2.09),
             (.50, .60, 2.06), (.60, .70, 2.04), (.70, .895, 2.03)])
        run("4+8 L8 from L3 (order 6)", .6, .16, 3, (-.051, 1.101), .10, 6, +1, [(-.051, 1.101, 2.026)])
        run("4+8 L7 from L2 (order 6)", .6, .16, 2, (.10, .895), .10, 6, +1, [(.10, .895, 2.25)])
        run("4+8 L7 from L3 (order 5)", .6, .16, 3, (-.051, 1.101), .10, 5, +1, [(-.051, 1.101, 2.25)])
        run("4+8 L6 from L2 (order 5)", .6, .16, 2, (.10, .895), .10, 5, +1, [(.10, .895, 2.32)])
        run("4+8 L6 from L3 (order 4)", .6, .16, 3, (-.051, 1.101), .10, 4, +1, [(-.051, 1.101, 2.32)])
        run("4+8 S4 from S2 (order 3)", .6, .16, 2, (0.0, 1.334), .10, 3, -1, [(0.0, 1.334, 2.32)])
        run("4+8 S4 from S3 (order 2)", .6, .16, 3, (-.076, 1.334), .10, 2, -1, [(-.076, 1.334, 2.32)])
    if which in ('all', '57'):
        run("5+7 L7 from L2 (order 6)", .6, .07, 2, (.10, .80), .08, 6, +1, [(.10, .80, 2.14)])
        run("5+7 L7 from L3 (order 5)", .6, .07, 3, (-.14, 1.70), .08, 5, +1,
            [(-.14, .80, 2.14), (.80, 1.70, 2.32)])
        run("5+7 L6 from L2 (order 5)", .6, .07, 2, (.10, .80), .08, 5, +1, [(.10, .80, 2.32)])
        run("5+7 L6 from L3 (order 4)", .6, .07, 3, (-.14, 1.70), .08, 4, +1, [(-.14, 1.70, 2.32)])
        run("5+7 S5 from S2 (order 4)", .6, .07, 2, (.08, 1.334), .08, 4, -1, [(.08, 1.334, 2.32)])
        run("5+7 S5 from S3 (order 3)", .6, .07, 3, (-.09, 1.62), .08, 3, -1, [(-.09, 1.62, 2.32)])
    if which in ('all', '66'):
        run("6+6 pole 6 from pivot 2 (order 5)", .36, 0.0, 2, (.10, 1.4), .0576, 5, +1, [(.10, 1.4, 2.32)])
        run("6+6 pole 6 from pivot 3 (order 4)", .36, 0.0, 3, (-.02, 1.3), .0576, 4, +1, [(-.02, 1.3, 2.32)])
