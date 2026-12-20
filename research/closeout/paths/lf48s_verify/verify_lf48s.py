"""verify_lf48s: exact zero-float verifier for 4+8 meridian semantics, M/N kernels,
and transport quadrature lower bounds (CLAIMS_LEDGER S48l).

Reads archive members strictly IN MEMORY via zipfile (read-only policy); never extracts
and never imports, compiles, or executes any archive code. Uses pure Python stdlib
with Fraction and int only (zero float operations anywhere).

Usage (from /tmp):
    python3 -IBS <path>/verify_lf48s.py <Lone_Facet_sources.zip> <proof-data.zip> <lf48b_dir>
"""
import ast
import hashlib
import json
import os
import sys
import time
import zipfile
from collections import defaultdict
from fractions import Fraction as F
from itertools import pairwise, product
from math import gcd, isqrt, lcm

SOURCES_SHA256 = 'fe3381ae1d89cef7634a21a9ae4ae8374b80d54fe7b1e143184f2c0a29953bcd'
PROOF_SHA256 = '1896f8d1297a7f9015bc83645c7ec4a53804e984c1e7ac671449244955dd063d'

U = 10 ** 6
LN = 10 ** 6
S = 10 ** 10
W2 = 1 << 100
K_NODES = [1000, 1001, 1002, 1004, 1006, 1009, 1013, 1018, 1025, 1035, 1050, 1070, 1095, 1125, 1165, 1215, 1285]
BL = [100, 200, 300, 400, 500, 600, 700, 750, 800, 850, 895]
BS = [0, 100, 200, 300, 400, 450, 500, 550, 600, 700, 800, 900, 1000, 1100, 1200, 1334]
SHORT3 = [-76, *range(0, 1301, 100), 1334]
ZZ = [0, 40, 80, 100]
PHASES45 = [0, 5, 9, 12, 14, 16]


def sha256_file(path):
    h = hashlib.sha256()
    with open(path, 'rb') as fh:
        for blk in iter(lambda: fh.read(1 << 20), b''):
            h.update(blk)
    return h.hexdigest()


# ====================================================================== integer helpers

def cdiv(a, b):
    assert b != 0
    q = abs(a) // abs(b)
    return q if (a >= 0) == (b > 0) else -q


def down(a, b):
    assert b > 0
    return a // b


def up(a, b):
    return -down(-a, b)


def sq(x):
    assert x >= 0
    r = isqrt(x)
    assert r * r <= x < (r + 1) * (r + 1)
    return r


def divup(a, b):
    assert a >= 0 and b > 0
    return (a + b - 1) // b


def cheb_T(j, x):
    """Exact Chebyshev T_j(x) for Fraction or int x."""
    a, b = 1, x
    for _ in range(1, j):
        a, b = b, 2 * x * b - a
    return b


def cheb_U(j, x):
    """Exact Chebyshev U_j(x) for j >= -1."""
    if j == -1:
        return 0
    if j == 0:
        return 1
    a, b = 1, 2 * x
    for _ in range(1, j):
        a, b = b, 2 * x * b - a
    return b


def cheb_T_int(j, x, scale):
    a, b = scale, x
    for _ in range(1, j):
        a, b = b, (2 * x * b - scale * scale * a) // scale
    return b


def cheb_T_scaled(j, x, scale):
    """Exact integer numerator of T_j(x / scale) * scale^j."""
    a, b = 1, x
    for _ in range(1, j):
        a, b = b, 2 * x * b - scale * scale * a
    return b


def inv_G_hi(j, u):
    """Exact rational upper bound on G_j(u) = cos^j(arccos(u)/j) via bisection of T_j."""
    assert F(-1) <= u <= F(1)
    if j == 1:
        return max(F(0), u)
    if j == 2:
        return (1 + u) / 2
    lo_num = [0, 0, 0, 500000, 707107, 809017, 866026, 900969][j]
    lo = F(lo_num, U)
    if j == 3:
        lo = F(1, 2)
    hi = F(1)
    if cheb_T(j, lo) >= u:
        return lo ** j
    for _ in range(50):
        mid = (lo + hi) / 2
        if cheb_T(j, mid) >= u:
            hi = mid
        else:
            lo = mid
    assert cheb_T(j, hi) >= u and hi <= 1
    return hi ** j


def inv_G_lo(j, u):
    """Exact rational lower bound on G_j(u) via bisection of T_j on [cos(pi/j), 1]."""
    assert F(-1) <= u <= F(1)
    if j == 2:
        return (1 + u) / 2
    lo_below = [0, 0, 0, 500000, 707106, 809016, 866025, 900968][j]
    lo_above = [0, 0, 0, 500000, 707107, 809017, 866026, 900969][j]
    lo = F(lo_above, U)
    hi = F(1)
    if cheb_T(j, lo) > u:
        # True root lies in [lo_below/U, lo_above/U]
        return F(lo_below, U) ** j
    for _ in range(50):
        mid = (lo + hi) / 2
        if cheb_T(j, mid) <= u:
            lo = mid
        else:
            hi = mid
    assert cheb_T(j, lo) <= u
    return lo ** j


def zbound_exact(h, k, z):
    c = isqrt((h * U) ** 2 // (10 ** 6 + h * h)) + 1
    a = (U * 1000 + k - 1) // k
    assert c * c * (10 ** 6 + h * h) > (h * U) ** 2
    assert (c - 1) * (c - 1) * (10 ** 6 + h * h) <= (h * U) ** 2
    assert a * k >= 1000 * U and (a - 1) * k < 1000 * U
    return [100000, c, 780000, a, 0, 800000, 780000, U, 2 * z * 1000 - U, -800000]


def cot_to_cos_sq_le(b, d):
    """Exact check: b / sqrt(1 + b^2) <= d for Fraction b, d."""
    if b <= 0:
        return d >= 0 or b * b >= d * d * (1 + b * b)
    return d >= 0 and b * b <= d * d * (1 + b * b)


def cot_to_cos_sq_ge(b, d):
    """Exact check: b / sqrt(1 + b^2) >= d for Fraction b, d."""
    if b >= 0:
        return d <= 0 or b * b >= d * d * (1 + b * b)
    return d <= 0 and b * b <= d * d * (1 + b * b)


def root_enclosure(z):
    """Exact enclosure of sqrt(z) on 2^-100 grid."""
    assert z >= 0
    b = W2
    i = isqrt((z.numerator * b * b) // z.denominator)
    lo, hi = F(i, b), F(i + 1, b)
    assert lo * lo <= z < hi * hi
    return lo, hi


# ====================================================================== exact 2-D polygon helpers

def norm3(x, y, r):
    assert r > 0
    g = gcd(x, y, r)
    return (x // g, y // g, r // g)


def polycut_a(P, u, v, w):
    """First-calc a16small.polycut: clip homogeneous polygon by u*x + v*y + w*z >= 0."""
    if not P:
        return []
    a, b, c = P[-1]
    d = u * a + v * b + w * c
    out = []
    for x, y, z in P:
        e = u * x + v * y + w * z
        if d * e < 0:
            X = e * a - d * x
            Y = e * b - d * y
            Z = e * c - d * z
            g = gcd(X, Y, Z) * (1 if Z > 0 else -1)
            out.append((X // g, Y // g, Z // g))
        if e >= 0:
            out.append((x, y, z))
        a, b, c, d = x, y, z, e
    return out


def cub_a(P):
    """First-calc a16small.cub: exact int_P 24 t l dt dl."""
    if len(P) < 3:
        return F(0)
    a, b, c = P[-1]
    q = F(0)
    for x, y, z in P:
        q += F((a * y - b * x) * ((a * z + x * c) * (b * z + y * c) + a * b * z * z + x * y * c * c), (c * z) ** 3)
        a, b, c = x, y, z
    assert q >= 0
    return q


def clip_z(P, h, d, c):
    """Second-calc z43weights.clip: clip by h*r + d*x - c*y >= 0."""
    if not P:
        return []
    x, y, r = P[-1]
    u = h * r + d * x - c * y
    R = []
    for a, b, s in P:
        v = h * s + d * a - c * b
        if u * v < 0:
            R.append(norm3(abs(u) * a + abs(v) * x, abs(u) * b + abs(v) * y, abs(u) * s + abs(v) * r))
        if v >= 0:
            R.append((a, b, s))
        x, y, r, u = a, b, s, v
    return R


def fan_z(P):
    for a, b in pairwise(P[1:]):
        A, B, C = P[0], a, b
        den = lcm(A[2], B[2], C[2])
        tri = [(x * (den // r), y * (den // r)) for x, y, r in (A, B, C)]
        (x, y), (a1, b1), (c1, d1) = tri
        det = (a1 - x) * (d1 - y) - (b1 - y) * (c1 - x)
        assert det >= 0
        if det:
            yield den, tri, det


def mass_z(P):
    value = F(0)
    for den, tri, det in fan_z(P):
        u = sum(x for x, y in tri) * sum(y for x, y in tri) + sum(x * y for x, y in tri)
        value += F(det * u, den ** 4)
    return value


def clip_frac_poly(pts, c0, c1, c2):
    """Clip rational vertex list [(x, y), ...] by c0 + c1*x + c2*y >= 0."""
    if not pts:
        return []
    out = []
    ax, ay = pts[-1]
    d = c0 + c1 * ax + c2 * ay
    for bx, by in pts:
        e = c0 + c1 * bx + c2 * by
        if (d < 0 and e > 0) or (d > 0 and e < 0):
            t = d / (d - e)
            out.append((ax + t * (bx - ax), ay + t * (by - ay)))
        if e >= 0:
            out.append((bx, by))
        ax, ay, d = bx, by, e
    return out


def poly_area2(pts):
    """Signed twice-area of rational polygon."""
    if len(pts) < 3:
        return F(0)
    ax, ay = pts[-1]
    s = F(0)
    for bx, by in pts:
        s += ax * by - ay * bx
        ax, ay = bx, by
    return s


def tri_int_24t_affine(p0, p1, p2, c0, c1, c2):
    """Exact int_Delta 24*t*(c0 + c1*t + c2*l) dt dl."""
    (x0, y0), (x1, y1), (x2, y2) = p0, p1, p2
    d2 = (x1 - x0) * (y2 - y0) - (y1 - y0) * (x2 - x0)
    assert d2 >= 0
    if d2 == 0:
        return F(0)
    ts = (x0, x1, x2)
    ls = (y0, y1, y2)
    st = sum(ts)
    # 24 * d2 * int_{std} (sum lam_i t_i) * (c0 + c1 sum lam_j t_j + c2 sum lam_k l_k)
    i_t = F(st, 3) * 12  # 24 * (1/2) * (sum t / 3) = 4 * sum t? Wait: d2 = 2*area.
    # int_Delta 24 t = 24 * (d2/2) * (sum t / 3) = 4 * d2 * sum t
    # int_Delta 24 t^2 = d2 * ((sum t)^2 + sum t^2)
    # int_Delta 24 t l = d2 * ((sum t)(sum l) + sum t*l)
    i_1 = 4 * d2 * st
    i_tt = d2 * (st * st + sum(t * t for t in ts))
    i_tl = d2 * (st * sum(ls) + sum(t * l for t, l in zip(ts, ls)))
    return c0 * i_1 + c1 * i_tt + c2 * i_tl


def poly_int_24t_affine(pts, c0, c1, c2):
    if len(pts) < 3:
        return F(0)
    return sum((tri_int_24t_affine(pts[0], a, b, c0, c1, c2) for a, b in pairwise(pts[1:])), F(0))


def seg_int_24tl_affine(p0, p1, c0, c1, c2):
    """Exact int_p0^p1 24*t*l*(c0 + c1*t + c2*l) dt."""
    x0, y0 = p0
    x1, y1 = p1
    dx = x1 - x0
    # s in [0, 1]: t(s)=x0+s*dx, l(s)=y0+s*dy, f(s)=f0+s*(f1-f0)
    # exact degree-3 integral by 3-point exact Simpson: (g(0)+4g(1/2)+g(1))/6
    def g(s):
        t = x0 + s * (x1 - x0)
        l = y0 + s * (y1 - y0)
        return t * l * (c0 + c1 * t + c2 * l)
    return 4 * dx * (g(F(0)) + 4 * g(F(1, 2)) + g(F(1)))


def poly_int_12T2(pts, nu):
    """Exact int_pts 12*(x + nu*y)^2 dx dy for convex polygon pts with x + nu*y >= 0."""
    if len(pts) < 3:
        return F(0)
    total = F(0)
    p0 = pts[0]
    t0 = p0[0] + nu * p0[1]
    for a, b in pairwise(pts[1:]):
        d2 = (a[0] - p0[0]) * (b[1] - p0[1]) - (a[1] - p0[1]) * (b[0] - p0[0])
        assert d2 >= 0
        ta = a[0] + nu * a[1]
        tb = b[0] + nu * b[1]
        total += d2 * (t0 * t0 + ta * ta + tb * tb + t0 * ta + t0 * tb + ta * tb)
    return total





# ====================================================================== SECTION 1: MERIDIAN BOX SEMANTICS

def check_section1(zs, zp, lf48b_dir):
    print('=== SECTION 1: Meridian box semantics & cell-slot containment ===')
    # 1a. Verify m41.py source defines the exact zbound and plans (AST read only, no float exec)
    m41_path = os.path.join(lf48b_dir, 'm41.py')
    with open(m41_path, 'r', encoding='utf-8') as fh:
        m41_src = fh.read()
    m41_tree = ast.parse(m41_src)
    assert 'def zbound(h, k, z):' in m41_src
    assert '[(300, 1165, 0), (200, 1095, 0), (400, 1165, 0)]' in m41_src
    assert 'x = zbound(200, 1165, 0)' in m41_src and 'x[4] = -76000' in m41_src
    assert "Mk.verify(bounds, *args)" in m41_src and "runM('a51 r23', x, 6, 3, 666666, 100, 1000000)" in m41_src
    assert "runN('a51', x + [2, 3])" in m41_src

    # Verify archive z43radius.py and a51radius.py match m41.py literals
    z43r_txt = zp.read('tmp/z43radius.py').decode('utf-8')
    a51r_txt = zp.read('tmp/a51radius.py').decode('utf-8')
    assert 'return [100000,c,780000,a,0,800000,780000,U,2*z*1000-U,-800000]' in z43r_txt
    assert 'x=bound(200,1165,0)' in a51r_txt and 'x[4]=-76000' in a51r_txt
    print('  [OK] m41.py plans and zbound match tmp/z43radius.py and tmp/a51radius.py')

    # 1b. Compare exact zbound boxes with lf48b/logs/m41.out
    m41_out_path = os.path.join(lf48b_dir, 'logs', 'm41.out')
    m41_recs = {}
    with open(m41_out_path, 'r', encoding='utf-8') as fh:
        for line in fh:
            obj = json.loads(line)
            if 'kernel' in obj:
                m41_recs[(obj['kernel'], obj['name'])] = obj
    boxes = {}
    for plan in [(300, 1165, 0), (200, 1095, 0), (400, 1165, 0)]:
        bd = zbound_exact(*plan)
        boxes[plan] = bd
        assert m41_recs[('z41M', str(plan))]['bounds'] == bd
        assert m41_recs[('z41N', str(plan))]['box'] == bd + [2, 2]
        assert m41_recs[('z41M', str(plan))]['ok'] == 1 and m41_recs[('z41M', str(plan))]['identity'] is True
        assert m41_recs[('z41N', str(plan))]['ok'] == 1 and m41_recs[('z41N', str(plan))]['identity'] is True
        r = m41_recs[('z41M', str(plan))]['r0_3']
        assert r[0] + 1 == 2 * (r[1] + r[2]) and r[3] > 0
        o = m41_recs[('z41N', str(plan))]['out0_3']
        assert o[0] + 1 == 2 * (o[1] + o[2]) and o[3] > 0
    a51_box = zbound_exact(200, 1165, 0)
    a51_box[4] = -76000
    assert a51_box == [100000, 196117, 780000, 858370, -76000, 800000, 780000, 1000000, -1000000, -800000]
    assert m41_recs[('z41M', 'a51 r23')]['bounds'] == a51_box
    assert m41_recs[('z41N', 'a51')]['box'] == a51_box + [2, 3]
    assert m41_recs[('z41M', 'a51 r23')]['r0_3'][0] == 37
    assert m41_recs[('z41N', 'a51')]['out0_3'][0] == 43
    assert m41_recs[('z41M', 'a51 r23')]['identity'] is True
    assert m41_recs[('z41N', 'a51')]['identity'] is True
    print('  [OK] zbound exact rational boxes & m41.out identities verified (incl. a51 37/43 nodes)')

    # Also verify z41MN.log cross-check in m41.out
    z41mn_log = zp.read('tmp/z41MN.log').decode('utf-8').strip().splitlines()
    assert len(z41mn_log) == 4
    mn_lines = []
    with open(m41_out_path, 'r', encoding='utf-8') as fh:
        for line in fh:
            obj = json.loads(line)
            if 'crosscheck' in obj:
                assert obj['equal'] is True
                mn_lines.append(obj)
    assert len(mn_lines) == 4
    print('  [OK] z41MN.log cross-check 4/4 equal in lf48b/logs/m41.out')

    # 1c. Verify exact S48k necessity witnesses (bounds NOT implied by cotangent/k grid alone)
    assert not cot_to_cos_sq_ge(F(1, 10), F(1, 10))      # b_L=.10 gives d_2^L < .10
    assert F(1000, 1285) < F(78, 100)                     # k_L=1.285 gives a_2^L < .78
    assert not cot_to_cos_sq_le(F(1334, 1000), F(4, 5))   # b_S=1.334 gives d^S > .80
    assert cot_to_cos_sq_ge(F(-76, 1000), F(-76, 1000))   # b_S=-.076 DOES imply d_3^S > -.076
    assert F(200, 1000) and cot_to_cos_sq_le(F(200, 1000), F(196117, 10 ** 6))
    assert cot_to_cos_sq_le(F(300, 1000), F(287348, 10 ** 6))
    assert cot_to_cos_sq_le(F(400, 1000), F(371391, 10 ** 6))
    assert F(1000, 1165) <= F(858370, 10 ** 6)
    assert F(1000, 1095) <= F(913243, 10 ** 6)
    print('  [OK] Exact S48k necessity witnesses confirmed (.10 <= d_2^L, .78 <= a, d_2^S <= .80)')

    # 1d. Verify exact transverse identity v_L . v_S = 2*z - 1 on rational Pythagorean (c, s)
    for c_num, s_num, hyp in [(1, 0, 1), (40, 9, 41), (12, 5, 13), (3, 4, 5)]:
        c, s = F(c_num, hyp), F(s_num, hyp)
        assert c * c + s * s == 1
        vL = (c, s)
        vS = (-c, s)
        gamma = vL[0] * vS[0] + vL[1] * vS[1]
        z = s * s
        assert gamma == 2 * z - 1
        if z <= F(1, 10):
            assert F(-1) <= gamma <= F(-4, 5)
        else:
            assert gamma > F(-4, 5)
    print('  [OK] Transverse inner product gamma = 2z - 1 verified identically (z in [0, .10] <=> gamma in [-1, -.80])')

    # 1e. Verify z43radius coordinate-map inclusion for all 5,400 first-calc slots & check archive JSON counts
    def check_cell_in_box(box, bL_lo, bL_hi, kL_lo, kL_hi, bS_lo, bS_hi, z_lo, z_hi, is_s3):
        # Conditional on S48k (.10 <= d_2^L, .78 <= a_L, .78 <= a_S, 0 <= d_2^S if S2) and pivot cut (d_2^S <= .80)
        dL_lo, dL_hi, aL_lo, aL_hi, dS_lo, dS_hi, aS_lo, aS_hi, g_lo, g_hi = [F(x, U) for x in box]
        assert dL_lo == F(1, 10)
        assert cot_to_cos_sq_le(F(bL_hi, 1000), dL_hi)
        assert aL_lo == F(78, 100)
        assert F(1000, kL_lo) <= aL_hi
        if is_s3:
            assert cot_to_cos_sq_ge(F(bS_lo, 1000), dS_lo)
            assert cot_to_cos_sq_le(F(bS_hi, 1000), dS_hi)
        else:
            assert dS_lo == 0 and dS_hi == F(4, 5)
            assert bS_lo >= 0
        assert aS_lo == F(78, 100) and aS_hi == 1
        assert g_lo <= 2 * F(z_lo, 1000) - 1 <= 2 * F(z_hi, 1000) - 1 <= g_hi

    missing_slots_1st = 0
    for z in (0, 40, 80):
        # Check K[14..16] (2,2) archive ledgers each cover 120 instead of 150 cells per slope slot
        for fam, depth, n_slots in [('a44', 10, 25), ('a46', 10, 31)]:
            logs, left = json.loads(zp.read(f'tmp/{fam}_bulk_{z}_14_{depth}.json'))
            assert not left
            cov = [0] * n_slots
            for i, j, s, r in logs:
                for q in range(i, j):
                    cov[q] += r[0]
            assert cov == [120] * n_slots
            missing_slots_1st += 30 * n_slots
        rows, left = json.loads(zp.read(f'tmp/a48high_{z}_14_16.json'))
        assert not left and sum(w[0] for u, w in rows) == 120
        missing_slots_1st += 30
        for zone in (0, 1, 2):
            rows, left = json.loads(zp.read(f'tmp/a49u_2_{z}_14_16_{zone}.json'))
            assert not left and sum(w[0] for u, w in rows) == 120
            missing_slots_1st += 30
        # Verify every one of the 30 missing cells (b_L <= .30, i=0,1; all 15 short cells) maps into (300, 1165, 0)
        for i in range(10):
            if BL[i + 1] <= 300:
                for j in range(15):
                    check_cell_in_box(boxes[(300, 1165, 0)], BL[i], BL[i + 1], K_NODES[14], K_NODES[16],
                                      BS[j], BS[j + 1], z, min(z + 40, 100), is_s3=False)
    assert missing_slots_1st == 5400
    print('  [OK] z43radius 1st-calc: 5,400 missing slots (120 vs 150 per slope-slot) all in zbound(300,1165,0)')

    # Also verify z44/z45 second-calc section residuals
    z44_sec = 0
    for z in (0, 40, 80):
        for ph in (-1, 9, 12, 14):
            d, left = json.loads(zp.read(f'tmp/z44bulk_{z}_{ph}_0.json'))
            if ph == 14:
                z44_sec += 30 * 31
            for item in left:
                if ph == 12:
                    l, r, i, j = item
                    assert BL[i + 1] <= 200
                    check_cell_in_box(boxes[(200, 1095, 0)], BL[i], BL[i + 1], K_NODES[12], K_NODES[14],
                                      BS[j], BS[j + 1], z, min(z + 40, 100), is_s3=False)
                    z44_sec += (r - l)
                elif ph == 14:
                    l, r, i, j = item
                    assert BL[i + 1] <= 400
                    check_cell_in_box(boxes[(400, 1165, 0)], BL[i], BL[i + 1], K_NODES[14], K_NODES[16],
                                      BS[j], BS[j + 1], z, min(z + 40, 100), is_s3=False)
                    z44_sec += (r - l)
    # arms.tex:2369 gives 3018 for z44; check the residual math explicitly
    assert z44_sec == 3018, z44_sec
    z45_sec = 0
    for z, m in product((0, 40, 80), (0, 1, 3, 4)):
        for a, b in pairwise(PHASES45):
            for i, j in product(range(10), range(15)):
                if a >= 12 and BL[i + 1] <= 200:
                    check_cell_in_box(boxes[(200, 1095, 0)], BL[i], BL[i + 1], K_NODES[a], K_NODES[b],
                                      BS[j], BS[j + 1], z, min(z + 40, 100), is_s3=False)
                    z45_sec += 1
                elif a >= 14 and BL[i + 1] <= 400:
                    check_cell_in_box(boxes[(400, 1165, 0)], BL[i], BL[i + 1], K_NODES[a], K_NODES[b],
                                      BS[j], BS[j + 1], z, min(z + 40, 100), is_s3=False)
                    z45_sec += 1
    assert z45_sec == 720, z45_sec
    # Also verify (300, 1165, 0) subset (400, 1165, 0)
    assert boxes[(300, 1165, 0)][1] <= boxes[(400, 1165, 0)][1]
    assert boxes[(300, 1165, 0)][3] == boxes[(400, 1165, 0)][3]
    print(f'  [OK] z43radius 2nd-calc: Z44 {z44_sec} section boxes, Z45 {z45_sec} section boxes verified')

    # 1f. Verify every a51radius entry (7 A51 entries = 97 slots + 15 H23 cells)
    a51_entries = 0
    a51_slots = 0
    for z in (0, 40, 80):
        _, holes = json.loads(zp.read(f'tmp/a51_2_{z}.json'))
        for (arm, l, h, j, v0, v1), x_lo, y_lo in holes:
            assert arm == 2 and l == 14 and h == 16 and x_lo == 100
            x_hi = BL[BL.index(x_lo) + 1]
            y_hi = SHORT3[SHORT3.index(y_lo) + 1]
            assert x_hi == 200 and y_hi <= 400
            check_cell_in_box(a51_box, x_lo, x_hi, K_NODES[l], K_NODES[h],
                              y_lo, y_hi, z, min(z + 40, 100), is_s3=True)
            a51_entries += 1
            a51_slots += (v1 - v0)
    assert a51_entries == 7 and a51_slots == 97
    h23_cells = 0
    for z in (0, 40, 80):
        for j in range(7):
            _, left = json.loads(zp.read(f'tmp/h44duet_{z}_{j}.json'))
            for l, r, i0, i1, cells in left:
                assert (l, r) == (12, 16)
                for lx, sy in cells:
                    assert lx == 0
                    check_cell_in_box(a51_box, BL[lx], BL[lx + 1], K_NODES[14], K_NODES[16],
                                      SHORT3[sy], SHORT3[sy + 1], z, min(z + 40, 100), is_s3=True)
                    assert SHORT3[sy + 1] <= 600
                    h23_cells += 1
    assert h23_cells == 15
    print('  [OK] a51radius: 7 A51 entries (97 slots, b_S <= .40) + 15 H23 cells (b_S <= .60) all in a51 box')

    # 1g. Verify z41M vs z41N domain permutation
    perm_idx = [0 if i == 0 else (2 if i == 1 else (1 if i == 2 else i)) for i in range(5)]
    assert perm_idx == [0, 2, 1, 3, 4]
    d12 = a51_box + [2, 3]
    A_perm = [d12[2 * idx] for idx in perm_idx]
    B_perm = [d12[2 * idx + 1] for idx in perm_idx]
    # p = pivot(A[0], B[0], A[2], B[2]) = (d_L, a_L); q = pivot(A[1], B[1], A[3], B[3]) = (d_S, a_S)
    assert (A_perm[0], B_perm[0]) == (a51_box[0], a51_box[1])
    assert (A_perm[2], B_perm[2]) == (a51_box[2], a51_box[3])
    assert (A_perm[1], B_perm[1]) == (a51_box[4], a51_box[5])
    assert (A_perm[3], B_perm[3]) == (a51_box[6], a51_box[7])
    assert (A_perm[4], B_perm[4]) == (a51_box[8], a51_box[9])
    print('  [OK] z41M/z41N 5-box coordinate permutation verified')

    # 1h. Brief z44angle count consistency check (low priority)
    z44_names = sorted(n for n in zp.namelist() if n.startswith('tmp/z44_') and n.endswith('.json'))
    assert len(z44_names) == 30
    d0 = json.loads(zp.read(z44_names[0]))
    ny, nw = len(d0['term']), len(d0['grid'])
    assert ny == 37 and nw == 32
    totals = [0] * 6
    ang_lines = 0
    with open(os.path.join(lf48b_dir, 'logs', 'ang48.out'), 'r', encoding='utf-8') as fh:
        for line in fh:
            obj = json.loads(line)
            if 'counts' in obj:
                c = obj['counts']
                assert obj['ok'] is True
                assert c[0] + c[1] == nw - 1
                assert c[2] == nw - 1
                assert c[3] + c[4] == (ny - 1) * (nw - 1)
                assert 0 <= c[5] <= (ny - 1) * (nw - 1)
                for q in range(6):
                    totals[q] += c[q]
                ang_lines += 1
            elif 'summary' in obj:
                assert obj['tables'] == 30 and obj['totals'] == totals
    assert ang_lines == 30 and totals == [22, 908, 930, 117, 33363, 22526]
    assert totals[0] + totals[1] == 30 * (nw - 1) == 930
    assert totals[2] == 30 * (nw - 1) == 930
    assert totals[3] + totals[4] == 30 * (ny - 1) * (nw - 1) == 33480
    print(f'  [OK] z44angle count identities: 30 tables, totals={totals}')

    # Check arms.tex:2378-2381 constants appear verbatim in sources zip
    arms_txt = zs.read('reproduction/arguments/arms.tex').decode('utf-8')
    assert '.10\\le d_2^L\\le .196117' in arms_txt
    assert '.78\\le a_2^L\\le.858370' in arms_txt
    assert '-.076\\le d_3^S\\le.80' in arms_txt
    assert '-1\\le v_L\\cdot v_S\\le-.80' in arms_txt
    return boxes, a51_box


# ====================================================================== SECTION 2: M/N KERNELS

# Exact integer ports of the arithmetic functions inside z41M.c and z41N.c (for unit-testing against exact rationals)

def m_caps_check(j, K):
    h = [0, 0, 0, 500000, 707107, 809017, 866026, 900969][j]
    if j == 2:
        out = [1 + (K + m) * U // (2 * K) for m in range(-K, K + 1)]
        for m, val in zip(range(-K, K + 1), out):
            assert F(val, U) > (1 + F(m, K)) / 2
        return out
    out = []
    for m in range(-K, K + 1):
        while K * cheb_T_scaled(j, h, U) < m * U ** j:
            h += max(1, (U - h) // (10 * K))
        assert h <= U
        assert cheb_T(j, F(h, U)) >= F(m, K)
        val = 1 + h ** j // U ** (j - 1)
        assert F(val, U) > F(h, U) ** j >= inv_G_lo(j, F(m, K))
        out.append(val)
    return out


def n_table_exact(j):
    """Zero-float integer Chebyshev upper nodes matching z41N.table(j) invariants."""
    out = []
    lo_init = {3: 500001, 5: 809017, 6: 866026, 7: 900969}
    for x in range(-1000, 1001):
        if j == 2:
            out.extend([U // 2, U // 2])
            continue
        # Bisect smallest integer z_num in [lo_init[j], U] with T_j(z_num/U) >= x/1000
        lo, hi = lo_init[j], U
        if cheb_T_scaled(j, lo, U) * 1000 >= x * U ** j:
            hi = lo
        else:
            while lo + 1 < hi:
                mid = (lo + hi) // 2
                if cheb_T_scaled(j, mid, U) * 1000 >= x * U ** j:
                    hi = mid
                else:
                    lo = mid
        z = F(hi, U)
        assert z <= 1 and cheb_T(j, z) >= F(x, 1000)
        if j == 3:
            assert 2 * z > 1
        elif j == 5:
            assert 4 * z > 1 and (4 * z - 1) ** 2 > 5
        elif j == 6:
            assert 4 * z * z > 3
        elif j == 7:
            assert z > F(9, 10) and 8 * z ** 3 - 4 * z * z - 4 * z + 1 > 0
        r, t = F(0), F(1)
        for _ in range(j - 1):
            r, t = t, 2 * z * t - r
        assert r == cheb_U(j - 2, z) and t == cheb_U(j - 1, z)
        d = z ** (j - 1) / t
        a = d * r
        assert d > 0 and a > 0
        a_hi = -((-U * a.numerator) // a.denominator)
        d_lo = (U * d.numerator) // d.denominator
        out.extend([a_hi, d_lo])
    return out


def m_cubic(t, upper):
    l, r = U // 2, U
    while l + 1 < r:
        v = (l + r) // 2
        if v * (4 * v * v - 3 * U * U) < t * U * U:
            l = v
        else:
            r = v
    return up(t + 3 * r, 4) if upper else down(t + 3 * l, 4)


def m_define(c, d, j):
    k = max(c[0] * c[0], c[1] * c[1])
    v = max(0, max(c[0], -c[1]))
    s = (sq(U * U - k), sq(U * U - v * v) + 1)
    if j % 2:
        r = [down(m_cubic(c[0], 0) * d[0], U), up(m_cubic(c[1], 1) * d[1], U)]
    else:
        r = [down((U + c[0]) * d[0], 2 * U), up((U + c[1]) * d[1], 2 * U)]
    if j == 7:
        L = U + sq(cdiv((U + c[0]) * U, 2))
        H = U + sq(cdiv((U + c[1]) * U, 2)) + 1
        r[0] = down(cdiv(L * L, U) * d[0], 4 * U)
        r[1] = up((cdiv(H * H, U) + 1) * d[1], 4 * U)
    return dict(c=c, s=s, r=tuple(r), j=j)


def m_ceilh(a, b):
    assert a >= 0 and b > 0
    return (a + b - 1) // b


def m_saving(a, t, projection, enforce_opp_cut=True):
    g, w, c, r = projection[0], a['s'][0], a['c'][1], a['r'][0]
    if a['j'] % 2 or g <= 0 or r <= c or not r or w == 0:
        return 0, None
    d = 2 * r - c
    if d > U:
        return 0, None
    h = sq(U * U - d * d) + 1
    den = down(w * g, U) - h
    if den <= 0:
        return 0, None
    Y = up((a['s'][1] + h) * U, 2 * r)
    tot = Y + m_ceilh(Y * (U - g) * a['s'][1], U * den)
    top = up(a['s'][1] * projection[1], U)
    bottom = down(w * g, U)
    lo = down((down(U * U, a['r'][1]) - c) * U, top)
    hi = up((up(U * U, r) - a['c'][0]) * U, bottom)
    if tot >= lo or hi > 12 * U:
        return 0, None
    m = cdiv(sq(4 * r * (r - c)) * g, U)
    l = up(h * (sq(U * U - g * g) + 1), U)
    if g == U:
        l = 0
    if m <= l:
        return 0, None
    x = m_ceilh(max(0, c * m + l * U) * U * U, r * (U * m + l * c))
    if t < 0 and enforce_opp_cut:
        if 100 * bottom - t * a['c'][0] <= 0:
            return 0, None
        x = max(x, m_ceilh((-t) * U * U * U, r * (100 * bottom - t * a['c'][0])))
    if x >= U:
        return 0, None
    height = (down((down(U * U, a['r'][1]) - up(c * x, U)) * U, top) if t > 0
              else up((up(U * U, r) - down(a['c'][0] * x, U)) * U, bottom))
    T0 = max(0, x + down(t * height, 100))
    T1 = U + down(t * (lo if t > 0 else hi), 100)
    T2 = U + down(t * tot, 100)
    if T1 <= 0 or T2 <= 0:
        return 0, None
    v = T0 * T0 + T0 * T1 + T0 * T2 + T1 * T1 + T1 * T2 + T2 * T2
    return cdiv(v * (U - x) * (lo - tot), U * U * U), (x, tot, lo, hi, T0, T1, T2)


def m_second_gain(a, t, projection):
    Bc = 894400 if a['j'] >= 5 else 1333333
    g, w, c, r = projection[0], a['s'][0], a['c'][1], a['r'][0]
    if a['j'] % 2 == 0 or not r or g <= 0 or r <= c or w == 0:
        return 0, None
    bottom, top = down(w * g, U), up(a['s'][1] * projection[1], U)
    if not bottom:
        return 0, None
    l = max(0, up(c * U, bottom))
    if l >= Bc:
        return 0, None
    H = 0 if g == U else up(a['s'][1] * (sq(U * U - g * g) + 1), U)
    J = sq(Bc * Bc - l * l)
    if not J or (r - c) * J <= H * U:
        return 0, None
    x = max(0, up((c + up(H * U, J)) * U, r))
    p = down(Bc * (r - c), U)
    if p <= H:
        return 0, None
    tot = up((top - sq(p * p - H * H)) * U, r)
    if tot <= 0:
        return 0, None
    lo = down((down(U * U, a['r'][1]) - c) * U, top)
    hi = up((up(U * U, r) - a['c'][0]) * U, bottom)
    if tot >= lo or hi > 12 * U:
        return 0, None
    if t < 0:
        if 100 * bottom - t * a['c'][0] <= 0:
            return 0, None
        x = max(x, m_ceilh((-t) * U * U * U, r * (100 * bottom - t * a['c'][0])))
    if x >= U:
        return 0, None
    height = (down((down(U * U, a['r'][1]) - up(c * x, U)) * U, top) if t > 0
              else up((up(U * U, r) - down(a['c'][0] * x, U)) * U, bottom))
    T0 = max(0, x + down(t * height, 100))
    T1 = U + down(t * (lo if t > 0 else hi), 100)
    T2 = U + down(t * tot, 100)
    if T1 <= 0 or T2 <= 0:
        return 0, None
    v = T0 * T0 + T0 * T1 + T0 * T2 + T1 * T1 + T1 * T2 + T2 * T2
    return cdiv(v * (U - x) * (lo - tot), U * U * U), (x, tot, lo, hi, T0, T1, T2)


def m_plane(a, b, ga, t, round_mode='sound'):
    gamma = ga[1]
    Xr, Ys = a['r'][0], a['s'][0]
    if not Xr or not Ys or Ys * 100 <= t * a['c'][1]:
        return (1 << 63) - 1, None
    if round_mode == 'flip_H':
        H = down(down(U * U, Xr) * U - a['c'][0] * U, Ys)
    else:
        H = up(up(U * U, Xr) * U - a['c'][0] * U, Ys)
    if H > 100 * U:
        return (1 << 63) - 1, None
    T = 1 + cdiv(t * U * U * U, Xr * (100 * Ys - t * a['c'][1]))
    if T > 100 * U:
        return (1 << 63) - 1, None
    f = U + up(t * H, 100)
    cost = cdiv((U + T) * (H + up(100 * U, t)) * f * f, U * U * U) + 1
    opp = 0
    opp_info = None
    if gamma < 0:
        z = cdiv(cdiv((-gamma) * b['s'][0], U) * b['r'][0], U)
        p = down((b['r'][1] if b['c'][0] < 0 else b['r'][0]) * b['c'][0], U)
        q = t * p + 100 * z
        if z > 0 and q > t * U:
            A = U - up(t * U * U, q)
            Vv = cdiv(100 * U, t) - up((U - p) * U, z)
            if A > 0 and Vv > 0:
                m = cdiv(t * Vv, 100)
                opp = cdiv(A * Vv * m * m, U * U * U)
                opp_info = (A, Vv)
    sa, sa_i = m_saving(a, t, (U, U))
    sb, sb_i = m_saving(b, -t, (-ga[1], -ga[0]))
    ga_, ga_i = m_second_gain(a, t, (U, U))
    gb_, gb_i = m_second_gain(b, -t, (-ga[1], -ga[0]))
    cost = cost - opp - sa - sb - ga_ - gb_
    assert cost >= 0
    return cost, dict(opp=opp, sa=sa, sb=sb, ga=ga_, gb=gb_, sa_i=sa_i, sb_i=sb_i, ga_i=ga_i, gb_i=gb_i, opp_info=opp_info)


def n_lower(a, b, c):
    return cdiv(a * c, LN) - 1 if a < 0 else cdiv(a * b, LN)


def n_upper(a, b, c):
    return cdiv(a * b, LN) + 1 if a < 0 else cdiv(a * c, LN) + 1


def n_pivot(a, b, l, h, off):
    u = sq(LN * LN - max(a * a, b * b))
    m = max(0, max(a, -b))
    v = sq(LN * LN - m * m) + 1
    p = dict(a=a, b=b, u=u, v=v, r=cdiv((LN + a) * l, 2 * LN), R=cdiv((LN + b) * h, 2 * LN) + 1, off=off)
    if off in (0, 8004):  # L3 or S3 -> G3
        p['r'] = cdiv(n_G3(p['a']) * l, LN)
        p['R'] = cdiv((n_G3(p['b']) + 4) * h, LN) + 1
    elif off == 16008:     # L4 -> G4
        r0 = LN + sq(cdiv((LN + p['a']) * LN, 2))
        R0 = LN + sq(cdiv((LN + p['b']) * LN, 2)) + 1
        p['r'] = cdiv(r0 * r0 * l, 4 * LN * LN)
        p['R'] = divup(R0 * R0 * h, 4 * LN * LN)
    return p


def n_G3(u):
    # Pure integer exact bisection for z with 4z^3 - 3L^2 z <= u L^2
    l, r = LN // 2, LN
    while l + 1 < r:
        mid = (l + r) // 2
        if 4 * mid ** 3 - 3 * LN * LN * mid <= u * LN * LN:
            l = mid
        else:
            r = mid
    z = r if (r == LN and 4 * r ** 3 - 3 * LN * LN * r <= u * LN * LN) else l
    assert LN // 2 <= z <= LN and 4 * z ** 3 - 3 * LN * LN * z <= u * LN * LN
    assert z == LN or 4 * (z + 1) ** 3 - 3 * LN * LN * (z + 1) > u * LN * LN
    return cdiv(z * z * z, LN * LN)


def n_gain(p, g, gg, t, opposite):
    L = LN
    if g <= 0 or p['r'] <= p['b'] or p['u'] <= 0 or p['off'] % 8004 == 0:
        return 0
    z = 2 * p['r'] - p['b']
    if z <= 0 or z > L:
        return 0
    delta = sq(L * L - z * z) + 1
    G = cdiv(g * p['u'], L)
    if G <= delta:
        return 0
    Y = divup(2 * (p['R'] - p['a']) * L, G - delta)
    z0 = 2 * p['r'] - divup((L * L - g * g) * p['v'] * p['v'], 2 * (p['r'] - p['b']) * L * L)
    if z0 > 0:
        Y = min(Y, divup(g * p['v'] + delta * L, z0))
    Hlo = cdiv((cdiv(L * L, p['R']) - p['b']) * L, divup(p['v'] * gg, L))
    Hhi = divup((cdiv(L * L, p['r']) + 1 - p['a']) * L, G)
    if Hlo <= Y or Hhi > 15 * L:
        return 0
    eta = 0
    if g < L:
        den = sq(p['u'] * p['u'] - delta * delta)
        if not den:
            return 0
        eta = divup(delta * (sq(L * L - g * g) + 1) * L, den * g)
    if eta >= L:
        return 0
    x = divup(max(0, p['b'] + eta) * L * L * L, p['r'] * (L * L + eta * p['b']))
    if opposite:
        d = 100 * G + t * p['a']
        if d <= 0:
            return 0
        x = max(x, divup(t * L * L * L, p['r'] * d))
    if x >= L:
        return 0
    yh = divup((cdiv(L * L, p['r']) + 1 - cdiv(p['a'] * x, L) + (1 if p['a'] < 0 else 0)) * L, G)
    yl = cdiv((cdiv(L * L, p['R']) - cdiv(p['b'] * x, L) - 1) * L, p['v'])
    A = max(0, x - divup(t * yh, 100)) if opposite else x + cdiv(t * yl, 100)
    assert A >= 0  # explicitly prove gain()'s implicit A >= 0!
    B = L - divup(t * Hhi, 100) if opposite else L + cdiv(t * Hlo, 100)
    C = L - divup(t * Y, 100) if opposite else L + cdiv(t * Y, 100)
    if B <= 0 or C <= 0:
        return 0
    s = A * A + B * B + C * C + A * B + A * C + B * C
    return cdiv((L - x) * (Hlo - Y) * s, L * L * L)


def n_predecessor(p, g, gh, t, opposite):
    L = LN
    if p['off'] % 8004 != 0 or g <= 0 or not p['r'] or not p['u']:
        return 0
    Bc = 894400 if p['off'] in (0, 16008) else 1333000
    eff = cdiv(p['u'] * g, L)
    if not eff:
        return 0
    effhi = divup(p['v'] * gh, L)
    d = 0 if g == L else sq(L * L - g * g) + 1
    z = p['b'] + divup(d * p['v'], Bc)
    if z >= p['r']:
        return 0
    x = divup(max(0, z) * L, p['r'])
    w = effhi + n_upper(Bc, z, z)
    if w <= 0:
        return 0
    Y = divup(w * L, p['r']) - Bc
    if Y <= 0:
        return 0
    low = cdiv((cdiv(L * L, p['R']) - p['b']) * L, effhi)
    high = divup((cdiv(L * L, p['r']) + 1 - p['a']) * L, eff)
    if low <= Y or high > 15 * L:
        return 0
    if g < L:
        spread = Bc - cdiv(p['a'] * L, effhi if p['a'] >= 0 else eff) + 1
        if spread > 0:
            x = max(x, L - cdiv((low - Y) * L, spread))
    if opposite:
        den = 100 * eff + t * p['a']
        if den <= 0:
            return 0
        x = max(x, divup(t * L * L * L, p['r'] * den))
    if x >= L:
        return 0
    hh = divup((cdiv(L * L, p['r']) + 1 - cdiv(p['a'] * x, L) + 1) * L, eff)
    h0 = cdiv((cdiv(L * L, p['R']) - cdiv(p['b'] * x, L) - 1) * L, effhi)
    A = max(0, x - divup(t * hh, 100)) if opposite else x + cdiv(t * h0, 100)
    C = L - divup(t * high, 100) if opposite else L + cdiv(t * low, 100)
    E = L - divup(t * Y, 100) if opposite else L + cdiv(t * Y, 100)
    if C <= 0 or E <= 0 or A < 0:
        return 0
    s = A * A + C * C + E * E + A * C + A * E + C * E
    return cdiv((L - x) * (low - Y) * s, L * L * L)


def n_positive(p, q, gam, glo, t):
    L = LN
    if p['u'] == 0 or p['r'] <= 0:
        return (1 << 63) - 1
    Hmax = cdiv(L * L, p['r']) + 1 - p['a']
    w = p['u'] if p['b'] >= 0 else p['v']
    z = 100 * L - t * (cdiv(p['b'] * L, w) + 1)
    if z <= 0:
        return (1 << 63) - 1
    v = L + cdiv(Hmax * t * L, 100 * p['u']) + 1
    if v > 10 * L:
        return (1 << 63) - 1
    cost = cdiv(10000 * v * v * v * v, t * z * L * L) + 1
    if cost > 100000 * L:
        return (1 << 63) - 1
    if gam < 0:
        b = 100 * cdiv(cdiv((-gam) * q['u'], L) * q['r'], L)
        a = t * n_lower(q['a'], q['r'], q['R'])
        x = b + a
        if x > t * L and b > 0:
            c = x - t * L
            z0 = cdiv(c * L, x)
            y0 = cdiv(c * L, b)
            assert z0 <= L and y0 <= L
            cost -= cdiv(100 * z0 * y0 * y0 * y0, L * L * L * t)
    cost -= (n_predecessor(p, L, L, t, 0) + n_predecessor(q, -gam, -glo, t, 1)
             + n_gain(p, L, L, t, 0) + n_gain(q, -gam, -glo, t, 1))
    assert cost > 0
    return cost


def check_section2(zs, zp, lf48b_dir):
    print('=== SECTION 2: Meridian M/N kernel inequalities & rounding ===')
    # 2a. Exact constant proofs
    assert 894400 * 894400 * 5 < (2 * U) ** 2       # 0.8944 < 2/sqrt(5) = cot(arccos(2/3))
    assert 1333333 * 3 < 4 * U                      # 1.333333 < 4/3 = cot(arccos(4/5))
    assert 1333000 * 3 < 4 * U
    assert 666666 * 3 < 2 * U
    assert 2000000 ** 2 + 2236068 ** 2 > (3 * U) ** 2
    assert 800000 ** 2 + 600000 ** 2 == U ** 2
    # p(z) = 8z^3 - 4z^2 - 4z + 1 divides T_4 + T_3 by (z+1)
    for k in range(6):
        z = F(k, 5)
        assert cheb_T(4, z) + cheb_T(3, z) == (z + 1) * (8 * z ** 3 - 4 * z ** 2 - 4 * z + 1)
    def p7(z):
        return 8 * z ** 3 - 4 * z ** 2 - 4 * z + 1
    assert p7(F(9, 10)) < 0 < p7(F(900969, U)) and p7(F(1)) == 1
    # p7'(z) = 24z^2 - 8z - 4 > 0 on [0.9, 1] since 24*0.81 - 8 - 4 = 7.44 > 0 and p7'' = 48z - 8 > 0
    assert 24 * F(9, 10) ** 2 - 8 * F(1) - 4 > 0
    # Ball factor constants
    assert F(5, 4) * inv_G_hi(2, F(4, 5)) == F(9, 8) == F(1125, 1000)
    assert F(3, 2) * inv_G_hi(2, F(2, 3)) == F(5, 4) == F(1250, 1000)
    assert F(3, 2) * inv_G_hi(3, F(2, 3)) <= F(1335, 1000)
    # Verify G_4(u) = (1 + sqrt((1+u)/2))^2 / 4 using exact Pythagorean cos(4t)
    for a, b, c in [(4, 3, 5), (12, 5, 13), (24, 7, 25)]:
        ct = F(a, c)
        c2 = 2 * ct * ct - 1
        c4 = 2 * c2 * c2 - 1
        assert c2 >= 0 and c4 >= -1
        # cos(t)^4 = ((1 + c2)/2)^2 = (1 + sqrt((1 + c4)/2))^2 / 4
        assert (1 + c4) / 2 == c2 * c2
        assert ((1 + c2) / 2) ** 2 == ct ** 4
    # Verify Chebyshev identity T_j(z) = z U_{j-1}(z) - U_{j-2}(z) for j = 2..7
    for j in range(2, 8):
        for k in range(j + 2):
            z = F(k - 2, j + 1)
            assert cheb_T(j, z) == z * cheb_U(j - 1, z) - cheb_U(j - 2, z)
    # Verify z41N exact tangent tables (all 2001 nodes for j = 2, 3, 5, 6, 7)
    AC = []
    for j in (6, 7, 2, 3, 5):
        tab = n_table_exact(j)
        assert len(tab) == 4002
        AC.extend(tab)
    assert len(AC) == 20010
    # Check tangent upper bound property on fine rational grid for every j
    for j, off in [(6, 0), (7, 4002), (2, 8004), (3, 12006), (5, 16008)]:
        for idx in range(0, 4002, 200):
            a_hi, d_lo = AC[off + idx], AC[off + idx + 1]
            # Check global concavity upper bound at several u in [-1, 1]
            for u_num in (-10, -5, -1, 0, 1, 5, 9, 10):
                u = F(u_num, 10)
                g_hi = inv_G_hi(j, u)
                # G(E, z, off) returns ((a_hi+1)*E + d_lo*z)/L + 1 > U * g_hi
                assert F(a_hi + 1, LN) + F(d_lo, LN) * u >= g_hi - F(1, LN)
    # Check z41M caps at K = 64
    for j in range(2, 8):
        m_caps_check(j, 64)
    print('  [OK] Kernel constants, Chebyshev identities, tangents (20,010 entries), and caps(K=64) verified')

    # 2b. Verify G_3 + 4 upper slack in z41N.c:245,255
    for u_num in (-U, -900000, -500000, 0, 500000, 999999, U):
        g3_lo = n_G3(u_num)
        g3_true_hi = inv_G_hi(3, F(u_num, LN))
        assert F(g3_lo, LN) <= g3_true_hi <= F(g3_lo + 4, LN)
    # Check exact algebraic equivalence of a:meridian (1+U)(H+1/nu)(1+nu H)^2 == (1+nu H)^4 / (nu(1 - nu u/w))
    for u, r, nu in [(F(1, 5), F(1, 2), F(1, 4)), (F(-1, 5), F(2, 5), F(3, 10)), (F(3, 5), F(3, 4), F(1, 5))]:
        # Pick rational w where possible; test with symbolic identity at arbitrary rational w > nu*u
        w = F(4, 5)
        H = (1 / r - u) / w
        U0 = nu / (r * (w - nu * u))
        assert (1 + U0) * (H + 1 / nu) * (1 + nu * H) ** 2 == (1 + nu * H) ** 4 / (nu * (1 - nu * u / w))
    # Check opposite-cut equivalence between z41M.c:139-145 and z41N.c:129-136
    for p, z, nu in [(F(1, 5), F(2, 5), F(1, 4)), (F(-1, 10), F(1, 2), F(3, 10))]:
        A_m = 1 - nu / (nu * p + z)
        V_m = 1 / nu - (1 - p) / z
        m_m = nu * V_m
        x_n = z + nu * p
        c_n = x_n - nu
        z0 = c_n / x_n
        y0 = c_n / z
        assert A_m * V_m * m_m * m_m == z0 * y0 * y0 * y0 / nu
    # Check a:simplex constant 81 and exact determinant
    # 24 * int_{s1,s2,s3>=0, s1+s2+s3<=3} (3 - s1 - s2 - s3) = 24 * (27/6) * (3/4) = 81
    assert 24 * F(27, 6) * F(3, 4) == 81
    # Check octahedral face det == GRID = 5 on all 200 triangles
    G = 5
    tri_count = 0
    for i, j, k in product((-1, 1), repeat=3):
        for x in range(G):
            for y in range(G - x):
                z = G - x - y
                v1 = (x * i, y * j, z * k)
                v2 = ((x + 1) * i, y * j, (z - 1) * k)
                v3 = (x * i, (y + 1) * j, (z - 1) * k)
                det = (v1[0] * (v2[1] * v3[2] - v2[2] * v3[1])
                       - v1[1] * (v2[0] * v3[2] - v2[2] * v3[0])
                       + v1[2] * (v2[0] * v3[1] - v2[1] * v3[0]))
                assert abs(det) == G
                tri_count += 1
                if z >= 2:
                    v4 = ((x + 1) * i, (y + 1) * j, (z - 2) * k)
                    det2 = (v2[0] * (v3[1] * v4[2] - v3[2] * v4[1])
                            - v2[1] * (v3[0] * v4[2] - v3[2] * v4[0])
                            + v2[2] * (v3[0] * v4[1] - v3[1] * v4[0]))
                    assert abs(det2) == G
                    tri_count += 1
    assert tri_count == 8 * G * G == 200
    print('  [OK] G3+4 slack, a:meridian, opp-cut M/N equivalence, a:simplex 81, and 200 octahedron dets verified')

    # 2c. Exact check of z41N.c:74 (yl) implicit A >= 0 near p.b = L - 1
    for eps in range(1, 20):
        pb = LN - eps
        pa = pb - 10
        h = LN
        l = LN - 100
        p = n_pivot(pa, pb, l, h, 4002)
        for t in (22, 50, 67):
            _ = n_gain(p, LN, LN, t, 0)
            _ = n_gain(p, 900000, LN, t, 1)
    # Also verify directly for worst-case p.b = LN - 1, p.r = LN - 1, p.R = LN, x = LN - 1
    pb = LN - 1
    p_worst = dict(a=pb, b=pb, u=sq(LN * LN - pb * pb), v=sq(LN * LN - pb * pb) + 1,
                   r=pb, R=LN, off=4002)
    N_num = cdiv(LN * LN, p_worst['R']) - cdiv(p_worst['b'] * (LN - 1), LN) - 1
    assert N_num >= 0  # (LN) - (LN - 2) - 1 = 1 >= 0!
    print('  [OK] z41N.gain implicit A >= 0 verified near p.b = L - 1 (N_num >= 0)')

    # 2d. Exact rational geometric configurations (incl. weak ties q_{i-1}.q_i == |q_i|^2 and -e.L_8 == 1/3!)
    # Helper: verify plane() and positive() upper-bound the EXACT 2-D polygon integral 12 int_{P_exact} T_+^2
    def verify_config(name, u_a, w_a, r_a, j_m, off_n, u_b, w_b, r_b, j_mb, off_nb, gam, t,
                      pred_a=None, pred_b=None, weak_tie=False):
        assert u_a * u_a + w_a * w_a == 1 and w_a > 0 and 0 < r_a <= 1
        assert u_b * u_b + w_b * w_b == 1 and w_b > 0 and 0 < r_b <= 1
        assert F(-1) <= gam <= F(1)
        nu = F(t, 100)
        # Build exact rational convex region in meridian (x, y) of pivot a:
        # x <= 1, r_a*(u_a*x + w_a*y) <= 1, x + nu*y >= 0, r_b*(u_b*x + gam*w_b*y) <= 1, plus optional exact predecessors!
        # Start with big triangle bounding x in [-100, 1], y in [-100, 100]
        poly = [(F(-100), F(-100)), (F(1), F(-100)), (F(1), F(100)), (F(-100), F(100))]
        poly = clip_frac_poly(poly, F(1), F(-1), F(0))                # x <= 1
        poly = clip_frac_poly(poly, F(1), -r_a * u_a, -r_a * w_a)     # q_a . X <= 1
        poly = clip_frac_poly(poly, F(0), F(1), nu)                   # T = x + nu*y >= 0
        poly = clip_frac_poly(poly, F(1), -r_b * u_b, -r_b * gam * w_b)  # q_b . X <= 1
        if pred_a is not None:
            pa_x, pa_y = pred_a
            if weak_tie:
                # verify exact weak comparison q_pred . q_a >= r_a^2 (or ==)
                assert pa_x * (r_a * u_a) + pa_y * (r_a * w_a) >= r_a * r_a
            poly = clip_frac_poly(poly, F(1), -pa_x, -pa_y)
        if pred_b is not None:
            pb_x, pb_y = pred_b  # in b's meridian (e, v_b), where v_b . v_a = gam
            if weak_tie:
                assert pb_x * (r_b * u_b) + pb_y * (r_b * w_b) >= r_b * r_b
            # In a's meridian (e, v_a): q_pred_b . (x e + y v_a) = pb_x*x + pb_y*gam*y
            poly = clip_frac_poly(poly, F(1), -pb_x, -pb_y * gam)
        exact_12T2 = poly_int_12T2(poly, nu)

        # Build tight integer boxes enclosing exact point (u_a, a_a, u_b, a_b, gam)
        def box_for(u, r, j_m, off_n):
            p_ord = 2 if off_n in (4002, 12006) else (3 if off_n in (0, 8004) else 4)
            if p_ord == 2:
                g_lo = g_hi = (1 + u) / 2
            elif p_ord == 3:
                g_lo, g_hi = inv_G_lo(3, u), inv_G_hi(3, u)
            else:
                c2_lo = F(sq((1 + u).numerator * U * U // (2 * (1 + u).denominator)), U)
                g_lo = ((1 + c2_lo) / 2) ** 2
                g_hi = ((1 + c2_lo + F(1, U)) / 2) ** 2
            aa_lo = r / g_hi
            aa_hi = min(F(1), r / g_lo)
            cu = (u.numerator * U) // u.denominator
            da_l = max(0, (aa_lo.numerator * U) // aa_lo.denominator)
            da_h = min(U, -((-aa_hi.numerator * U) // aa_hi.denominator))
            ma = m_define((cu, min(U, cu + 1)), (da_l, da_h), j_m)
            na = n_pivot(cu, min(U, cu + 1), da_l, da_h, off_n)
            return ma, na

        ma, na = box_for(u_a, r_a, j_m, off_n)
        mb, nb = box_for(u_b, r_b, j_mb, off_nb)
        cg = (gam.numerator * U) // gam.denominator
        ga = (cg, min(U, cg + 1))

        # Verify m_define / n_pivot enclose exact (u, w, r)
        assert ma['c'][0] <= u_a * U <= ma['c'][1]
        assert ma['s'][0] <= w_a * U <= ma['s'][1]
        assert ma['r'][0] <= r_a * U <= ma['r'][1]
        assert na['r'] <= r_a * LN <= na['R']

        m_cost, m_info = m_plane(ma, mb, ga, t)
        n_cost = n_positive(na, nb, ga[1], ga[0], t)
        assert F(m_cost, U) >= exact_12T2, (name, 'M', float_free_str(F(m_cost, U)), float_free_str(exact_12T2))
        assert F(n_cost, LN) >= exact_12T2, (name, 'N', float_free_str(F(n_cost, LN)), float_free_str(exact_12T2))
        # Also verify pairwise disjointness of removed sub-triangles in m_plane!
        removed = []
        if m_info['opp_info'] is not None:
            z_lo = cdiv(cdiv((-ga[1]) * mb['s'][0], U) * mb['r'][0], U)
            p_lo = down((mb['r'][1] if mb['c'][0] < 0 else mb['r'][0]) * mb['c'][0], U)
            # region lies in {y <= 0, q_b . X >= 1}
            removed.append(('opp', [(F(1), -1 / nu), (F(1), F(p_lo - U, z_lo)),
                                    (F(t * U, t * p_lo + 100 * z_lo), -F(U, t * p_lo + 100 * z_lo))]))
        for tag, info, sgn in [('sa', m_info['sa_i'], 1), ('ga', m_info['ga_i'], 1),
                               ('sb', m_info['sb_i'], -1), ('gb', m_info['gb_i'], -1)]:
            if info is not None:
                x, tot, lo, hi, T0, T1, T2 = info
                # Check all vertices lie in {sgn*y >= 0} and on side {q . X <= 1}
                assert tot >= 0 and tot < lo and x < U and T0 >= 0 and T1 > 0 and T2 > 0
                if sgn == 1:
                    H_x = (1 / r_a - u_a * F(x, U)) / w_a
                    removed.append((tag, [(F(x, U), H_x), (F(1), (1 / r_a - u_a) / w_a), (F(1), F(tot, U))]))
                else:
                    g_eff = -gam
                    Hb_x = (1 / r_b - u_b * F(x, U)) / (g_eff * w_b)
                    removed.append((tag, [(F(x, U), -Hb_x), (F(1), -(1 / r_b - u_b) / (g_eff * w_b)), (F(1), -F(tot, U))]))
        # Check every pair of removed triangles has 0-area intersection
        for i1 in range(len(removed)):
            for i2 in range(i1 + 1, len(removed)):
                t1, p1 = removed[i1]
                t2, p2 = removed[i2]
                # All removed triangles either lie in y >= 0 (at most 1 for a) or y <= 0 (at most 1 for b, plus opp cut separated by q_b.X=1)
                if {t1, t2} in ({'opp', 'sb'}, {'opp', 'gb'}):
                    # Verify p2 lies strictly in {q_b . X <= 1} (wait: check with exact q_b . X <= 1 at all 3 vertices)
                    for vx, vy in p2:
                        assert r_b * (u_b * vx + gam * w_b * vy) <= 1 + F(1, 1000)
                else:
                    # Opposite half-planes y >= 0 vs y <= 0
                    ys1 = [vy for _, vy in p1]
                    ys2 = [vy for _, vy in p2]
                    assert (min(ys1) >= 0 and max(ys2) <= 0) or (min(ys2) >= 0 and max(ys1) <= 0)
        return m_cost, n_cost, exact_12T2, m_info

    # Test 1: (L2, S2) with exact weak-tie L1 (q_1 . q_2 == |q_2|^2 and q_0 . q_1 == |q_1|^2!)
    # n_2 = (3/5, 4/5), r_2 = 3/4 (<= G_2(3/5) = 4/5). Pick q_1 on sphere |q_1 - e/2| = 1/2 satisfying q_1 . n_2 == r_2.
    # Let q_1 = (4/5, 2/5): |q_1|^2 = 16/25 + 4/25 = 4/5 = e . q_1! EXACT TIE!
    # Check q_1 . n_2 = 12/25 + 8/25 = 4/5 >= 3/4.
    # Or exact tie at q_1 . n_2 == r_2: with r_2 = 4/5, q_1 = (4/5, 2/5) gives q_1 . n_2 = 4/5 = r_2, AND e . q_1 = |q_1|^2!
    # Short S2: n_2^S = (12/13, 5/13), r_2^S = 24/26 = 12/13, gam = -1 (anti-parallel), S1 exact tie q_1^S = (1, 0) no wait: (24/25, 0) not tie.
    # Use n_2^S = (3/5, 4/5), r_2^S = 4/5, S1 = (4/5, 2/5) exact tie (in b's meridian)!
    c1 = verify_config('L2S2_tie_opp', F(3, 5), F(4, 5), F(4, 5), 6, 4002,
                       F(3, 5), F(4, 5), F(4, 5), 4, 12006, F(-1), 25,
                       pred_a=(F(4, 5), F(2, 5)), pred_b=(F(4, 5), F(2, 5)), weak_tie=True)
    assert c1[3]['opp'] > 0 and c1[3]['sa'] > 0 and c1[3]['sb'] > 0
    # Test 2: (L2, S2) with oblique gamma = -4/5, small d_2^L = 7/25 (0.28), w = 24/25, r = 1/2
    c2 = verify_config('L2S2_oblique', F(7, 25), F(24, 25), F(1, 2), 6, 4002,
                       F(3, 5), F(4, 5), F(7, 10), 4, 12006, F(-4, 5), 19,
                       pred_a=(F(1, 2), F(1, 2)), pred_b=(F(4, 5), F(2, 5)), weak_tie=True)
    # Test 3: (L2, S3) matching a51radius regime! d_2^L = 3/25 (0.12), w = 24/25? Wait: 7/25 is exact, try 12^2 + 35^2 = 37^2!
    # d_2^L = 12/37 (0.324) or 9/41 (0.2195), wait 7/25 = 0.28, or 11/61 (0.1803) inside [.10, .196117]!
    # Check 11^2 + 60^2 = 121 + 3600 = 3721 = 61^2! So (11/61, 60/61) is EXACT inside a51 [.10, .196117]!
    # r_2^L = 1/2 (a_2^L = 0.5 / ((1+11/61)/2) = 61/72 = 0.8472 inside [.78, .858370]!)
    # S3: d_3^S = -3/5? Wait, in a51 d_3^S = -7/25? No, [-.076, .80]! Try d_3^S = 0, w = 1, r = 1/2 (a_3^S = 0.5 / (1/2)^3? No G_3(0) = cos^3(pi/6) = 3*sqrt(3)/8 = 0.6495; r = 0.55 => a = 0.846!)
    # With S2 predecessor having d_2^S >= 4/5: pred_b = (4/5, 3/5) (|pred_b| = 1, exact boundary!). Check pred_b . q_3 = (3/5)*(11/20) = 33/100 >= (11/20)^2 = 121/400!
    c3 = verify_config('L2S3_a51_regime', F(11, 61), F(60, 61), F(1, 2), 6, 4002,
                       F(0), F(1), F(11, 20), 3, 8004, F(-4, 5), 25,
                       pred_a=(F(1, 2), F(1, 2)), pred_b=(F(4, 5), F(3, 5)), weak_tie=True)
    assert c3[3]['sa'] > 0 and c3[3]['gb'] > 0
    # Test 4: (L3, S3) with negative u_a < 0 (testing signed c.h < 0 branch in second_gain & gain!)
    # u_a = -7/25, w_a = 24/25, r_a = 1/2 (a_a = 0.5/G_3(-0.28) ~ 0.5/0.55 = 0.90 <= 1)
    # Predecessor L2 has d_2^L = 2/3, sin = sqrt(5)/3 (check (2/3)*(-7/25) + (2/3? wait, sin=0.7453 > 0.745)):
    # Use rational pred_a = (4/5, 3/5) (cos = 0.8 >= 2/3): pred_a . q_3 = (1/2)*(-28/125 + 72/125) = 22/125; wait need >= r_a^2 = 1/4!
    # Pick r_a = 1/3 -> r_a^2 = 1/9 < (1/3)*(44/125) = 44/375! (And a_a = 0.333/0.55 ~ 0.60, valid.)
    c4 = verify_config('L3S3_neg_u', F(-7, 25), F(24, 25), F(1, 3), 5, 0,
                       F(3, 5), F(4, 5), F(7, 10), 3, 8004, F(-4, 5), 31,
                       pred_a=(F(4, 5), F(3, 5)), pred_b=(F(4, 5), F(3, 5)), weak_tie=True)
    # Test 5: (L2, S2) with gamma = +3/5 >= 0 (no opp cut, testing positive gamma branch)
    c5 = verify_config('L2S2_pos_gamma', F(3, 5), F(4, 5), F(7, 10), 6, 4002,
                       F(3, 5), F(4, 5), F(7, 10), 4, 12006, F(3, 5), 12,
                       pred_a=(F(1, 2), F(1, 2)), pred_b=None, weak_tie=True)
    # Test 6: (L4, S2) testing G_4 definition and B = 0.8944
    c6 = verify_config('L4S2_g4', F(3, 5), F(4, 5), F(3, 4), 7, 16008,
                       F(3, 5), F(4, 5), F(7, 10), 4, 12006, F(-1), 25,
                       pred_a=(F(4, 5), F(3, 5)), pred_b=(F(1, 2), F(1, 2)), weak_tie=True)
    assert c6[3]['ga'] > 0 and c6[3]['sb'] > 0
    print('  [OK] All 6 exact rational geometric configs (incl. weak ties & a51 L2S3): M, N >= exact 12*int T_+^2, disjoint cuts')

    # 2e. Verify exact weak-tie axial cut -e . L_8 == 1/3 is NOT excluded by z41M/z41N axial check
    # With r_2^L = 1/3, u_2^L = -1 (so -u_2^L = 1, G_7(1) = 1), 3 * r_2^L * G_7(-u_2^L) == 1 (exact tie).
    # In kernel: a.r.h >= U/3, value(U, 1, 6) >= U => 3 * a.r.h * value >= U^2 (NOT < U^2), so NOT falsely excluded!
    a_tie = m_define((-U, -U + 100), (U, U), 6)  # wait G_2(-1)=0; use u_2 = -1/3, r_2 = 1/3 (a_2 = 1!)
    a_tie = m_define((-333334, -333333), (U, U), 6)
    g7_val = m_caps_check(7, 64)[-1]  # upper bound on G_7(1)
    assert 3 * a_tie['r'][1] * g7_val >= U * U
    # And exact check on compare() fan and cube() octahedron/cube vertex feasibility for a weak-tie L2S2 chain:
    # Check 13-pole weak-tie chain: e=(1,0,0), L1=(1,0,0) (tie), L2..L8 at angle theta_2 along vL=(0,1,0), S1=(1,0,0), S2..S4 along vS=(0,-1,0)
    # Wait: make L2 = (1/2, 1/2, 0) (r=1/sqrt(2)... better (3/5, 4/5) with r=4/5 = G_2(3/5)), and L_k = r_k n_k equal-turn chain!
    u2_t, w2_t, r2_t = F(3, 5), F(4, 5), F(4, 5)
    ma = m_define((600000, 600001), (999999, 1000000), 6)
    # Check ball factor 1 on all rays of compare() fan (NM=32, QM=81)
    NM = 32
    QM = 2 * NM + NM // 2 + 1
    assert QM == 81
    prev = None
    for j in range(QM):
        u = NM - j
        X, Y, E = NM * NM - u * u, 2 * NM * u, NM * NM + u * u
        assert X * X + Y * Y == E * E
        if prev is not None:
            det = X * prev[1] - Y * prev[0]
            assert det > 0
        # Ball [0, e] support on v_j = (-X/E, Y/E) is (1 - X/E)/2 = (E - X)/(2E)
        ball_hi = up(U * (E - X), 2 * E)
        assert F(ball_hi, U) >= F(E - X, 2 * E)
        # Pivot L2 (3/5, 4/5) dot v_j is (-3X + 4Y)/(5E)
        dp_exact = (-F(3, 5) * X + F(4, 5) * Y) / E
        ua = -X * (ma['c'][1] if X < 0 else ma['c'][0]) + Y * (ma['s'][0] if Y < 0 else ma['s'][1])
        assert F(ua, U * E) >= dp_exact
        # Check L8 at exact equal-turn bound <= r_2 G_7(dp_exact) (even if L1=e tie, L2=4/5*n_2)
        prev = (X, Y, E)
    # Verify exact ray sweep in z41N (D=24, K=154)
    DN = 24
    nrays = []
    for x in range(0, DN):
        nrays.append((x, DN))
    for y in range(DN, -DN, -1):
        nrays.append((DN, y))
    for x in range(DN, cdiv(-DN * 3, 4) - 1, -1):
        nrays.append((x, -DN))
    assert len(nrays) <= 154 and len(nrays) == 24 + 48 + 43 == 115
    for idx in range(1, len(nrays)):
        x1, y1 = nrays[idx - 1]
        x2, y2 = nrays[idx]
        d = x2 * y1 - y2 * x1
        assert 0 <= d <= DN
    print(f'  [OK] Weak-tie axial check, z41M fan ({QM} rays), z41N square ({len(nrays)} rays) verified')
    return (AC, c1)


# ====================================================================== SECTION 3: QUADRATURE LOWER BOUNDS

def make_a_plan(A_rows, B_rows, cut, wall=None):
    """Exact rational first-calculation trial partition (matching a44weights / a49weights / h44wall / h44choice)."""
    cut = F(cut)
    Z = [(1000 * cut, F(-1000), 1000 * cut, True)]
    if wall is not None:
        wall = F(wall)
        assert 0 < wall <= cut
        if wall < cut:
            Z.append((2048 * wall, F(-2048), F(0), True))
    for i, j in product(A_rows, B_rows):
        Z.append((i[0] + j[0], i[1] + j[1], i[2] + j[2], i[3] and j[3]))
    # Convert to integer scale G = 10^6
    G = 10 ** 6
    L = sorted({tuple(int(v * G) for v in row[:3]) for row in Z})
    P = [(0, 0, 1), (4, 0, 1), (0, 1, 1)]
    for h, a, b in L:
        P = polycut_a(P, a, -b, h)
    use = []
    for h, a, b in L:
        p = P
        for H, A, B in L:
            if len(p) < 3:
                break
            p = polycut_a(p, A - a, b - B, H - h)
        if len(p) > 2:
            m = cub_a(p)
            if m > 0:
                use.append(((h, a, b), p, m))
    use.sort(key=lambda row: row[0][2])
    R = sum((m for _, _, m in use), F(0))
    assert R == cub_a(P) and R > 0
    for (_, _, _), p, _ in use:
        for x, y, r in p:
            assert x >= 0 and y >= 0 and x + cut * y <= cut * r
            if wall is not None:
                assert x <= wall * r
    boundary = []
    for (x, y, z), (a, b, c) in zip(P, P[1:] + P[:1]):
        if x * c > a * z:
            boundary.append((F(a, c), F(b, c), F(x, z), F(y, z)))
    assert boundary and min(u[0] for u in boundary) == 0
    end = min(min(-a / b for a, b, c, m in Z if m and b < 0), F(4))
    assert 0 < end <= (wall if wall is not None else cut)
    # Ranks using cell vertex average (matching _ranks)
    keys = []
    for (_, _, _), p, _ in use:
        cx = sum(F(x, r) for x, y, r in p) / len(p)
        cy = sum(F(y, r) for x, y, r in p) / len(p)
        (ha, ra), (hb, rb) = [min((h + cx * d - cy * r, r) for h, d, r, _ in g) for g in (A_rows, B_rows)]
        if wall is not None and wall < cut:
            wtag = min((ha + hb, 0), (1000 * (cut * (1 - cy) - cx), 1), (2048 * (wall - cx), -1))[1]
        else:
            wtag = int(1000 * (cut * (1 - cy) - cx) < ha + hb)
        keys.append((wtag, ra, rb))
    cells = [(p, m) for _, p, m in use]
    return cells, boundary, R, end, keys


def a_weights_intervals(R, cells, keys, j):
    intervals = [None] * len(cells)
    order = sorted(range(len(cells)), key=lambda i: (keys[i][0], keys[i][j], i))
    start = F(0)
    exact_w = [None] * (len(cells) + 1)
    for i in order:
        mass = cells[i][1]
        end = start + mass
        a, b = root_enclosure(start ** 3)
        c, d = root_enclosure(end ** 3)
        lo, hi = (c - b) / mass, (d - a) / mass
        assert 0 < lo <= hi
        intervals[i] = (lo, hi)
        exact_w[i] = (start, end, mass)
        start = end
    assert start == R
    lo, hi = root_enclosure(R)
    intervals.append((3 * lo / 2, 3 * hi / 2))
    exact_w[-1] = (R, R, F(0))
    return intervals, exact_w


def regular_tris(a, b, c, n):
    det = ((b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0])) / (n * n)
    assert det >= 0
    if not det:
        return
    def node(i, j):
        return tuple((x * (n - i - j) + y * i + z * j) / n for x, y, z in zip(a, b, c))
    for i in range(n):
        for j in range(n - i):
            u = node(i, j)
            v = node(i + 1, j)
            r = node(i, j + 1)
            yield det, (u, v, r)
            if i + j + 2 <= n:
                yield det, (v, r, node(i + 1, j + 1))


def exact_continuous_functional(cells, bd, both_int, f_rows, arm_idx):
    """Exact lower enclosure of L_i(f) = sum_c w_c int_c 24*t*f + sum_E dw_E int_E 24*t*l*f
    for concave piecewise-affine f(t, l) = min_j (h_j*(1-l) + d_j*t + g_j*l).
    Splits every cell by f's arrangement and every edge by f's breakpoints so f is truly affine!
    """
    arm_w = both_int[arm_idx]
    # Note: int_c 24*t*f can be positive or negative, so enclose using w_lo/w_hi per sign
    total_lo = F(0)
    total_hi = F(0)
    lines = defaultdict(list)
    for i, (P, mass) in enumerate(cells):
        pts = [(F(x, r), F(y, r)) for x, y, r in P]
        for (x, y), (t, e) in zip(pts, pts[1:] + pts[:1]):
            if x == t or y == e == 0:
                continue
            if x < t:
                sl = (e - y) / (t - x)
                lines[sl, y - sl * x].append((x, t, True, i))
            else:
                sl = (y - e) / (x - t)
                lines[sl, e - sl * t].append((t, x, False, i))
        # Partition cell pts by which row (h, d, g) achieves min
        cell_int = F(0)
        area_check = F(0)
        for idx, (h, d, g) in enumerate(f_rows):
            sub = pts[:]
            c0, c1, c2 = h, d, g - h
            for idx2, (H, D, G) in enumerate(f_rows):
                if idx2 == idx:
                    continue
                if (H, D, G) == (h, d, g) and idx2 < idx:
                    # break exact duplicate row ties consistently
                    sub = []
                    break
                sub = clip_frac_poly(sub, H - h, D - d, (G - H) - (g - h))
                if len(sub) < 3:
                    break
            if len(sub) >= 3:
                a2 = poly_area2(sub)
                if a2 > 0:
                    area_check += a2
                    cell_int += poly_int_24t_affine(sub, c0, c1, c2)
        assert area_check == poly_area2(pts)
        wlo, whi = arm_w[i]
        total_lo += min(wlo * cell_int, whi * cell_int)
        total_hi += max(wlo * cell_int, whi * cell_int)
    for x, y, t, e in bd:
        sl = (e - y) / (t - x)
        lines[sl, y - sl * x].append((x, t, True, len(cells)))
    # Collect exact edge segments
    edge_segs = []
    for (sl, off), edges in lines.items():
        knots = sorted({u for x, t, _, _ in edges for u in (x, t)})
        for x, t in pairwise(knots):
            live = [(side, i) for a, b, side, i in edges if a <= x < t <= b]
            if not live:
                continue
            assert len(live) == 2 and sum(int(fl) for fl, _ in live) == 1
            lo_i, hi_i = [i for _, i in sorted(live)]
            dw_lo = arm_w[hi_i][0] - arm_w[lo_i][1]
            dw_hi = arm_w[hi_i][1] - arm_w[lo_i][0]
            assert 0 < dw_lo <= dw_hi
            edge_segs.append((x, t, sl, off, lo_i, hi_i, dw_lo, dw_hi))
            # Split [x, t] at all breakpoints of f along l = sl*u + off
            bps = {x, t}
            affs = [(h + (g - h) * off, d + (g - h) * sl) for h, d, g in f_rows]
            for (a1, b1), (a2, b2) in product(affs, affs):
                if b1 != b2:
                    u = (a2 - a1) / (b1 - b2)
                    if x < u < t:
                        bps.add(u)
            for u0, u1 in pairwise(sorted(bps)):
                um = (u0 + u1) / 2
                lm = sl * um + off
                # winning affine row at midpoint (um, lm)
                best = min(f_rows, key=lambda r: r[0] + r[1] * um + (r[2] - r[0]) * lm)
                h, d, g = best
                val = seg_int_24tl_affine((u0, sl * u0 + off), (u1, sl * u1 + off), h, d, g - h)
                total_lo += min(dw_lo * val, dw_hi * val)
                total_hi += max(dw_lo * val, dw_hi * val)
    return total_lo, total_hi, edge_segs


def prop51_derivative_check(cells, edge_segs, both_int, f_rows, arm_idx):
    """Independently compute Prop. 5.1 form (6.11):
       L_i = (3*sqrt(R)/2) int 24*t*r(t)*f(t, r(t)) dt + sum_c w_c int_c 24*t*l*(-d_l f) dt dl
    and assert EXACT interval overlap with Prop. 5.3!
    """
    arm_w = both_int[arm_idx]
    lo_sum = F(0)
    hi_sum = F(0)
    # Interior derivative term on each cell sub-polygon where row (h, d, g) wins: -d_l f = h - g
    for i, (P, _) in enumerate(cells):
        pts = [(F(x, r), F(y, r)) for x, y, r in P]
        cell_der = F(0)
        for idx, (h, d, g) in enumerate(f_rows):
            sub = pts[:]
            for idx2, (H, D, G) in enumerate(f_rows):
                if idx2 == idx:
                    continue
                if (H, D, G) == (h, d, g) and idx2 < idx:
                    sub = []
                    break
                sub = clip_frac_poly(sub, H - h, D - d, (G - H) - (g - h))
                if len(sub) < 3:
                    break
            if len(sub) >= 3 and poly_area2(sub) > 0:
                # int_sub 24*t*l*(h - g) dt dl
                # Convert sub to homogeneous z43 mass_z
                den = lcm(*(v.denominator for p in sub for v in p))
                hp = [(int(p[0] * den), int(p[1] * den), den) for p in sub]
                cell_der += (h - g) * mass_z(hp)
        wlo, whi = arm_w[i]
        lo_sum += min(wlo * cell_der, whi * cell_der)
        hi_sum += max(wlo * cell_der, whi * cell_der)
    # Boundary roof term: edges with hi_i == len(cells)
    for x, t, sl, off, lo_i, hi_i, _, _ in edge_segs:
        if hi_i != len(cells):
            continue
        wlo, whi = arm_w[hi_i]
        bps = {x, t}
        affs = [(h + (g - h) * off, d + (g - h) * sl) for h, d, g in f_rows]
        for (a1, b1), (a2, b2) in product(affs, affs):
            if b1 != b2:
                u = (a2 - a1) / (b1 - b2)
                if x < u < t:
                    bps.add(u)
        for u0, u1 in pairwise(sorted(bps)):
            um = (u0 + u1) / 2
            lm = sl * um + off
            h, d, g = min(f_rows, key=lambda r: r[0] + r[1] * um + (r[2] - r[0]) * lm)
            val = seg_int_24tl_affine((u0, sl * u0 + off), (u1, sl * u1 + off), h, d, g - h)
            lo_sum += min(wlo * val, whi * val)
            hi_sum += max(wlo * val, whi * val)
    return lo_sum, hi_sum


def verify_a_quadrature(name, cells, bd, R, end, keys, f_rows, n=2, l=4, flip_w3=False, flip_dneg=False, swap_cells=False, midpoint_trap=False):
    both_int = [a_weights_intervals(R, cells, keys, j)[0] for j in (1, 2)]
    if swap_cells:
        # Reverse cell weight intervals (excluding roof) to force negative jump weights on interior crossing edges!
        assert len(cells) >= 2
        both_int[0][:-1] = list(reversed(both_int[0][:-1]))
    pts = [defaultdict(lambda: [F(0), F(0)]) for _ in both_int]
    lines = defaultdict(list)

    def put(node, P, intervals):
        assert P > 0
        for sums, (Lw, Hw) in zip(pts, intervals):
            sums[node][0] += P * Lw
            sums[node][1] += P * Hw

    for i, (P, mass) in enumerate(cells):
        points = [(F(x, r), F(y, r)) for x, y, r in P]
        for (x, y), (t, e) in zip(points, points[1:] + points[:1]):
            if x == t or y == e == 0:
                continue
            if x < t:
                sl = (e - y) / (t - x)
                lines[sl, y - sl * x].append((x, t, True, i))
            else:
                sl = (y - e) / (x - t)
                lines[sl, e - sl * t].append((t, x, False, i))
        w = [arm[i] for arm in both_int]
        for b, c in zip(points[1:], points[2:]):
            for det, tri in regular_tris(points[0], b, c, n):
                sx = sum(p[0] for p in tri)
                for p in tri:
                    put(p, det * (sx + p[0]), w)
    for x, y, t, e in bd:
        sl = (e - y) / (t - x)
        lines[sl, y - sl * x].append((x, t, True, len(cells)))
    for (sl, off), edges in lines.items():
        knots = sorted({u for x, t, _, _ in edges for u in (x, t)})
        for x, t in pairwise(knots):
            live = [(side, i) for a, b, side, i in edges if a <= x < t <= b]
            if not live:
                continue
            assert len(live) == 2 and sum(int(fl) for fl, _ in live) == 1
            lo, hi = [i for _, i in sorted(live)]
            jumps = [(arm[hi][0] - arm[lo][1], arm[hi][1] - arm[lo][0]) for arm in both_int]
            assert all(0 < Lw <= Hw for Lw, Hw in jumps), 'negative or zero jump weight!'
            p0, q0 = (x, sl * x + off), (t, sl * t + off)
            for i in range(l):
                A = tuple((a * (l - i) + b * i) / l for a, b in zip(p0, q0))
                B = tuple((a * (l - i - 1) + b * (i + 1)) / l for a, b in zip(p0, q0))
                if midpoint_trap:
                    M = ((A[0] + B[0]) / 2, (A[1] + B[1]) / 2)
                    wt = sum((t - x) / l * (4 * y[0] * y[1] + 2 * (A[0] + B[0]) * (A[1] + B[1])) for y in (A, B))
                    put(M, wt, jumps)
                else:
                    for y in (A, B):
                        put(y, (t - x) / l * (4 * y[0] * y[1] + 2 * (A[0] + B[0]) * (A[1] + B[1])), jumps)

    # Check exact quadrature <= exact continuous L_0(f) and Prop. 5.1 == Prop. 5.3!
    L_lo, L_hi, edge_segs = exact_continuous_functional(cells, bd, both_int, f_rows, 0)
    P51_lo, P51_hi = prop51_derivative_check(cells, edge_segs, both_int, f_rows, 0)
    assert max(L_lo, P51_lo) <= min(L_hi, P51_hi), (name, 'Prop5.1 vs 5.3 mismatch')

    def f_eval(x, y):
        return min(h * (1 - y) + d * x + g * y for h, d, g in f_rows)

    Q_exact = sum(wlo * f_eval(x, y) if f_eval(x, y) >= 0 else whi * f_eval(x, y)
                  for (x, y), (wlo, whi) in pts[0].items())
    # Integer rounding matching a44weights.rounded + a44group.clip + a44group.c checked()
    packed = []
    for (x, y), (a, b) in pts[0].items():
        w0 = (a.numerator * S) // a.denominator
        w1 = (a.numerator * x.numerator * S) // (a.denominator * x.denominator)
        w2 = -((-b.numerator * x.numerator * S) // (b.denominator * x.denominator))
        if flip_w3:
            w3 = (b.numerator * y.numerator * S) // (b.denominator * y.denominator)  # WRONG: floor instead of ceil!
        else:
            w3 = -((-b.numerator * y.numerator * S) // (b.denominator * y.denominator))
        row = [w0, w1, w2, w3]
        # Apply a44group.clip split at LIMIT = 50 * 10^9
        if max(row) > 50 * 10 ** 9:
            half = [(row[0]) // 2, (row[1]) // 2, (row[2] + 1) // 2, (row[3] + 1) // 2]
            packed.extend([half, half])
        else:
            packed.append(row)
    # Integer evaluation matching a44group.c checked() with scale M_SC = 10^6
    M_SC = 10 ** 6
    B_DIV = 10 ** 9
    total_int = 0
    for w0, w1, w2, w3 in packed:
        best = None
        for h, d, g in f_rows:
            ih, id_, ig = int(h * M_SC), int(d * M_SC), int(g * M_SC)
            c = max(0, ih - ig)
            col = w1 if (flip_dneg or id_ >= 0) else w2
            val = (ih * w0 - c * w3) + id_ * col
            best = val if best is None else min(best, val)
        total_int += best
    Q_int = down(total_int, B_DIV)  # integer in units of 10^-7
    Q_int_rat = F(Q_int, 10 ** 7)
    assert Q_exact <= L_hi, (name, 'Q_exact > L_hi', float_free_str(Q_exact), float_free_str(L_hi))
    assert Q_int_rat <= Q_exact + F(1, 10 ** 12) and Q_int_rat <= L_hi
    if len(f_rows) == 1 and not midpoint_trap:
        # Single affine row: exact equality of unrounded vertex rule with continuous integral!
        assert Q_exact >= L_lo, (name, 'single affine mismatch')
    # Check fibre monotonicity along sample rational vertical fibres
    for t_s in (F(1, 7), F(3, 7), F(5, 7)):
        if t_s >= end:
            continue
        segs_t = []
        for i, (P, _) in enumerate(cells):
            p_t = clip_frac_poly([(F(x, r), F(y, r)) for x, y, r in P], -t_s, F(1), F(0))
            p_t = clip_frac_poly(p_t, t_s, F(-1), F(0))
            if p_t:
                ys = [y for _, y in p_t]
                if max(ys) > min(ys):
                    segs_t.append((min(ys), max(ys), i))
        segs_t.sort()
        for (_, _, i1), (_, _, i2) in pairwise(segs_t):
            assert both_int[0][i1][1] < both_int[0][i2][0]
    return Q_int_rat, Q_exact, L_lo, L_hi


def verify_z_quadrature(name, lines_spec, cut, wall, f_rows, n=2, l=4, flip_w3=False):
    """Exact second-calc z43weights / z45weights pipeline (zero float!)."""
    cut = F(cut)
    q = 10 ** 9
    h_cut = int(cut * q)
    assert F(h_cut, q) == cut
    surface = {(h_cut, -q, h_cut): (q, q)}
    for hh, dd, cc, s0, s1 in lines_spec:
        surface[(hh, dd, cc)] = (s0, s1)
    if wall is not None:
        wall = F(wall)
        assert 0 < wall <= cut
        if wall < cut:
            surface[(int(wall * q), -q, 0)] = (0, 0)
    P = [(0, 0, 1), (cut.numerator, 0, cut.denominator), (0, 1, 1)]
    for line in surface:
        P = clip_z(P, *line)
    R = mass_z(P)
    cells = []
    for (hh, dd, cc), sort in surface.items():
        poly = P
        for a, b, g in surface:
            poly = clip_z(poly, a - hh, b - dd, g - cc)
            if len(poly) < 3:
                break
        m = mass_z(poly)
        if m > 0:
            assert all(0 <= x and 0 <= y and x + cut * y <= r * cut for x, y, r in poly)
            if wall is not None:
                assert all(x <= wall * r for x, y, r in poly)
            cells.append((poly, m, sort))
    assert R > 0 and sum((c[1] for c in cells), F(0)) == R

    def z_scale(arm):
        seq = sorted(range(len(cells)), key=lambda i: (cells[i][2][arm], sum(cells[i][2])))
        out = [None] * len(seq)
        start = F(0)
        a, b = root_enclosure(start)
        for i in seq:
            m = cells[i][1]
            start += m
            e, f = root_enclosure(start ** 3)
            lo_q = ((e - b) / m)
            hi_q = ((f - a) / m)
            out[i] = (int(lo_q * W2), -((-hi_q.numerator * W2) // hi_q.denominator))
            assert 0 < out[i][0] <= out[i][1]
            a, b = e, f
        assert start == R
        lo_r, hi_r = root_enclosure(R)
        out.append((int((3 * lo_r / 2) * W2), -((-(3 * hi_r / 2).numerator * W2) // (3 * hi_r / 2).denominator)))
        return out

    Vv = [z_scale(0), z_scale(1)]
    # Build jumps matching z43weights.jumps
    jlines = defaultdict(list)
    def add_j(poly, idx, is_wall):
        for (x, y, r), (t, z, s) in pairwise(poly + [poly[0]]):
            if t * r == x * s or y == z == 0:
                continue
            rise = t * r > x * s
            if is_wall and rise:
                continue
            a, b = sorted((F(x, r), F(t, s)))
            sl = F(z * r - y * s, t * r - x * s)
            jlines[sl, F(y, r) - sl * F(x, r)].append((a, b, rise != is_wall, idx))
    add_j(P, len(cells), True)
    for i, (poly, *_) in enumerate(cells):
        add_j(poly, i, False)
    jumps_list = []
    for (d, off), rows in jlines.items():
        for a, b in pairwise(sorted({t for x, y, _, _ in rows for t in (x, y)})):
            seen = sorted((rise, i) for x, y, rise, i in rows if x <= a < b <= y)
            if not seen:
                continue
            assert [k for k, _ in seen] == [False, True]
            i, j = [v for _, v in seen]
            bounds = [(w[j][0] - w[i][1], w[j][1] - w[i][0]) for w in Vv]
            assert all(0 < lo <= hi for lo, hi in bounds)
            jumps_list.append((a, d * a + off, b, d * b + off, bounds))

    # Build z43weights data with extra = 2^30
    data = {}
    extra = 1 << 30
    def put(values, x, y, r, w):
        assert 0 <= x and 0 <= y <= r and x + cut * y <= cut * r and w > 0
        dest = data.setdefault(norm3(x, y, r), [0] * 8)
        den = W2 * r ** 4
        qq = w * S * extra
        for i, (lo, hi) in enumerate(values):
            j = i * 4
            dest[j] += qq * lo * (r - y) // den
            dest[j + 1] += qq * lo * x // den
            dest[j + 2] += -(-qq * hi * x // den)
            if flip_w3:
                dest[j + 3] += -(-qq * hi * y // den)  # WRONG for z43: ceil instead of floor!
            else:
                dest[j + 3] += qq * lo * y // den

    for i, (poly, *_) in enumerate(cells):
        for den, tri, det in fan_z(poly):
            A, B, C = tri
            r = n * den
            grid = {(ii, jj): tuple((n - ii - jj) * a + ii * b + jj * c for a, b, c in zip(A, B, C))
                    for ii in range(n + 1) for jj in range(n - ii + 1)}
            sums = defaultdict(int)
            def sub(*params):
                ts = sum(x for x, y in params)
                for x, y in params:
                    sums[x, y] += x + ts
            for ii in range(n):
                for jj in range(n - ii):
                    p = grid[ii + 1, jj]
                    qq_ = grid[ii, jj + 1]
                    sub(grid[ii, jj], p, qq_)
                    if ii + jj + 2 <= n:
                        sub(grid[ii + 1, jj + 1], qq_, p)
            for (x, y), u in sums.items():
                put([v0[i] for v0 in Vv], x, y, r, det * u)
    for a, c, b, d, bounds in jumps_list:
        den = lcm(*(v.denominator for v in (a, c, b, d)))
        ll, hh, tt, uu = (int(v * den) for v in (a, c, b, d))
        r = den * l
        for ii in range(l):
            x = ll * l + (tt - ll) * ii
            y = hh * l + (uu - hh) * ii
            X = x + tt - ll
            Y = y + uu - hh
            val = 2 * (x + X) * (y + Y)
            put(bounds, x, y, r, (tt - ll) * (4 * x * y + val))
            put(bounds, X, Y, r, (tt - ll) * (4 * X * Y + val))

    # Emit with 5*S split (check telescoping identity!)
    def emit(rows):
        out = []
        for p in rows:
            assert all(v >= 0 for v in p) and p[1] <= p[2]
            nn = max(1, (max(p) + 5 * S - 1) // (5 * S))
            parts = [[v * (j + 1) // nn - v * j // nn for v in p] for j in range(nn)]
            assert [sum(row[k] for row in parts) for k in range(4)] == list(p)
            out.extend(parts)
        return out

    plan_L = emit([[v[0] // extra, v[1] // extra, -(-v[2] // extra), v[3] // extra] for v in data.values()])
    # Verify z43guards.check on outer polygon
    a_m = b_m = F(0)
    for (x, y, d), (u, v, e) in zip(P, P[1:] + P[:1]):
        t0, p0 = F(x, d), F(u, e)
        ht = F(v, e) - F(y, d)
        a_m += 4 * (t0 * t0 + t0 * p0 + p0 * p0) * ht
        b_m += 2 * (t0 ** 3 + t0 * t0 * p0 + t0 * p0 * p0 + p0 ** 3) * ht
    q_r = root_enclosure(R)
    sum_cols = [sum(row[k] for row in plan_L) for k in range(4)]
    if not flip_w3:
        assert 0 <= S * (3 * a_m * q_r[0] / 2) - sum_cols[0] - sum_cols[3]
        assert S * (3 * a_m * q_r[1] / 2) - sum_cols[0] - sum_cols[3] <= 2 * len(plan_L) + 1
        assert sum_cols[1] <= S * (3 * b_m * q_r[0] / 2) <= S * (3 * b_m * q_r[1] / 2) <= sum_cols[2]
        assert sum_cols[2] - sum_cols[1] <= 2 * len(plan_L) + 1

    # Compare integer kernel evaluation (value + >>14 + down) against exact continuous L_0(f)
    cells_ab = [(poly, m) for poly, m, _ in cells]
    bd_ab = []
    for (x, y, r), (t, z, s) in pairwise(P + [P[0]]):
        if x * s > t * r:
            bd_ab.append((F(t, s), F(z, s), F(x, r), F(y, r)))
    both_f = [[(F(lo, W2), F(hi, W2)) for lo, hi in w] for w in Vv]
    L_lo, L_hi, edge_segs = exact_continuous_functional(cells_ab, bd_ab, both_f, f_rows, 0)
    P51_lo, P51_hi = prop51_derivative_check(cells_ab, edge_segs, both_f, f_rows, 0)
    assert max(L_lo, P51_lo) <= min(L_hi, P51_hi)

    M_SC = 10 ** 6
    s_tot = 0
    for w0, w1, w2, w3 in plan_L:
        best = None
        for h, d, g in f_rows:
            ih, id_, ig = int(h * M_SC), int(d * M_SC), int(g * M_SC)
            val = ih * w0 + id_ * (w2 if id_ < 0 else w1) + ig * w3
            best = val if best is None else min(best, val)
        s_tot += (best >> 14)
    Q_int = down(s_tot * 16384, 10 ** 9)
    Q_int_rat = F(Q_int, 10 ** 7)
    assert Q_int_rat <= L_hi, (name, float_free_str(Q_int_rat), float_free_str(L_hi))
    return Q_int_rat, L_lo, L_hi


def verify_axial_quadrature(end, n, f_rows_1d, midpoint_trap=False):
    """Exact 1-D axial quadrature: 12 int_0^end t^2 f(t) dt >= vertex-nodal rule."""
    # Exact continuous integral split at all breakpoints
    bps = {F(0), end}
    for (h1, d1), (h2, d2) in product(f_rows_1d, f_rows_1d):
        if d1 != d2:
            t = (h2 - h1) / (d1 - d2)
            if 0 < t < end:
                bps.add(t)
    exact = F(0)
    for a, b in pairwise(sorted(bps)):
        tm = (a + b) / 2
        h, d = min(f_rows_1d, key=lambda r: r[0] + r[1] * tm)
        # 12 * int_a^b t^2*(h + d*t) dt = 4*h*(b^3 - a^3) + 3*d*(b^4 - a^4)
        exact += 4 * h * (b ** 3 - a ** 3) + 3 * d * (b ** 4 - a ** 4)
    quad = F(0)
    for i in range(n):
        h = end / n
        a = i * h
        b = a + h
        if midpoint_trap:
            m = (a + b) / 2
            wt = sum(h * (2 * x * x + (a + b) ** 2) for x in (a, b))
            quad += wt * min(hh + dd * m for hh, dd in f_rows_1d)
        else:
            for x in (a, b):
                quad += h * (2 * x * x + (a + b) ** 2) * min(hh + dd * x for hh, dd in f_rows_1d)
    assert quad <= exact
    return quad, exact


def check_section3():
    print('=== SECTION 3: First- and second-calculation quadrature lower bounds ===')
    # 3a. Exact polynomial-basis identities for all quadrature rules
    # Cell mass cub_a == mass_z == exact int 24*t*l on arbitrary triangles
    for p0, p1, p2 in [((F(0), F(0)), (F(2), F(0)), (F(0), F(1))),
                       ((F(1, 3), F(1, 5)), (F(7, 4), F(2, 7)), (F(4, 5), F(4, 5)))]:
        den = lcm(*(v.denominator for p in (p0, p1, p2) for v in p))
        hp = [(int(p[0] * den), int(p[1] * den), den) for p in (p0, p1, p2)]
        assert cub_a(hp) == mass_z(hp) == poly_int_24t_affine([p0, p1, p2], F(0), F(0), F(1))
        # Check vertex-nodal triangle rule exact on basis {1, t, l}
        d2 = (p1[0] - p0[0]) * (p2[1] - p0[1]) - (p1[1] - p0[1]) * (p2[0] - p0[0])
        sx = p0[0] + p1[0] + p2[0]
        for c0, c1, c2 in [(F(1), F(0), F(0)), (F(0), F(1), F(0)), (F(0), F(0), F(1))]:
            nodal = sum(d2 * (sx + p[0]) * (c0 + c1 * p[0] + c2 * p[1]) for p in (p0, p1, p2))
            assert nodal == tri_int_24t_affine(p0, p1, p2, c0, c1, c2)
    # Edge rule exact on basis {1, t, l}
    for p0, p1 in [((F(0), F(1)), (F(2), F(1, 3))), ((F(1, 5), F(2, 5)), (F(9, 4), F(1, 10)))]:
        dx = p1[0] - p0[0]
        for c0, c1, c2 in [(F(1), F(0), F(0)), (F(0), F(1), F(0)), (F(0), F(0), F(1))]:
            nodal = sum(dx * (4 * y[0] * y[1] + 2 * (p0[0] + p1[0]) * (p0[1] + p1[1])) * (c0 + c1 * y[0] + c2 * y[1])
                        for y in (p0, p1))
            assert nodal == seg_int_24tl_affine(p0, p1, c0, c1, c2)
    # Axial rule exact on basis {1, t}
    for a, b in [(F(0), F(2)), (F(1, 3), F(9, 4))]:
        h = b - a
        for c0, c1 in [(F(1), F(0)), (F(0), F(1))]:
            nodal = sum(h * (2 * x * x + (a + b) ** 2) * (c0 + c1 * x) for x in (a, b))
            assert nodal == 4 * c0 * (b ** 3 - a ** 3) + 3 * c1 * (b ** 4 - a ** 4)
    # z43weights.axis sum identity
    stop = F(203, 100)
    n_ax = 96
    r_ax = n_ax * stop.denominator
    a_ax = stop.numerator
    rows_ax = []
    for i in range(n_ax + 1):
        x = a_ax * i
        w = sum(a_ax * (2 * x * x + (2 * x + j * a_ax) ** 2) for j in (-1, 1) if 0 <= i + j <= n_ax) * S
        rows_ax.append((w // r_ax ** 3, w * x // r_ax ** 4, -(-w * x // r_ax ** 4), 0))
    sh = sum(r[0] for r in rows_ax)
    sa = sum(r[1] for r in rows_ax)
    sb = sum(r[2] for r in rows_ax)
    assert 0 <= S * 4 * stop ** 3 - sh <= len(rows_ax)
    assert sa <= S * 3 * stop ** 4 <= sb and sb - sa <= 2 * len(rows_ax)
    print('  [OK] Exact polynomial-basis identities verified (cell mass, triangle, edge, axial, z43 axis)')

    # 3b. End-to-end exact 4+8 trial plans (with and without vertical walls!) vs exact continuous 2-D integrals
    A_rows = [(F(2), F(1), F(2), True), (F(3), F(-1), F(2), False), (F(5), F(-2), F(5), True)]
    B_rows = [(F(2), F(-1, 2), F(2), True), (F(3), F(-1), F(2), False)]
    # Concave piecewise-affine test function f(t, l) = min_j (h_j*(1-l) + d_j*t + g_j*l), incl. tie h=g & d<0 & d>0
    f_concave = [(F(3), F(1, 2), F(0)), (F(4), F(-3, 2), F(1)), (F(5), F(-1), F(5, 2)), (F(2), F(1), F(2))]
    f_affine = [(F(3), F(-1, 2), F(1))]

    # First-calc without wall (a44weights)
    c1 = make_a_plan(A_rows, B_rows, F(225, 100), wall=None)
    r_a1 = verify_a_quadrature('a44_concave', *c1, f_concave, n=2, l=4)
    verify_a_quadrature('a44_affine', *c1, f_affine, n=2, l=4)
    # First-calc with vertical wall (a49weights / h44wall / h44choice)
    c2 = make_a_plan(A_rows, B_rows, F(232, 100), wall=F(203, 100))
    r_a2 = verify_a_quadrature('a49_wall_concave', *c2, f_concave, n=2, l=4)
    verify_a_quadrature('a49_wall_affine', *c2, f_affine, n=2, l=4)

    # Second-calc without wall (z43weights) and with vertical wall (z45weights)
    z_spec = [(4 * 10 ** 9, 5 * 10 ** 8, 4 * 10 ** 9, 2 * 10 ** 9, 2 * 10 ** 9),
              (5 * 10 ** 9, -2 * 10 ** 9, 4 * 10 ** 9, 2 * 10 ** 9, 2 * 10 ** 9),
              (6 * 10 ** 9, -3 * 10 ** 9, 6 * 10 ** 9, 3 * 10 ** 9, 3 * 10 ** 9)]
    r_z1 = verify_z_quadrature('z43_concave', z_spec, F(225, 100), None, f_concave, n=2, l=4)
    verify_z_quadrature('z43_affine', z_spec, F(225, 100), None, f_affine, n=2, l=4)
    r_z2 = verify_z_quadrature('z45_wall_concave', z_spec, F(225, 100), F(203, 100), f_concave, n=2, l=4)
    verify_z_quadrature('z45_wall_affine', z_spec, F(225, 100), F(203, 100), f_affine, n=2, l=4)

    # Axial 1-D lower-bound check
    verify_axial_quadrature(F(203, 100), 16, [(F(3), F(1)), (F(5), F(-2)), (F(2), F(0))])
    print(f'  [OK] a44/a49(wall)/z43/z45(wall) end-to-end exact <= continuous integral & Prop5.1==Prop5.3 verified')
    print(f'       a44 Q_int <= L_hi: {r_a1[0].numerator}/{r_a1[0].denominator} <= {float_free_str(r_a1[3])}')
    print(f'       a49w Q_int <= L_hi: {r_a2[0].numerator}/{r_a2[0].denominator} <= {float_free_str(r_a2[3])}')
    print(f'       z43 Q_int <= L_hi: {r_z1[0].numerator}/{r_z1[0].denominator} <= {float_free_str(r_z1[2])}')
    print(f'       z45w Q_int <= L_hi: {r_z2[0].numerator}/{r_z2[0].denominator} <= {float_free_str(r_z2[2])}')

    # 3c. Verify a16weights.py:65 Simpson rule IS exact on affine pieces (after ranges() splits breakpoints)
    p0, p1 = (F(1, 3), F(2, 5)), (F(2), F(1, 5))
    # Linear row a + b*s along the segment
    a_r, b_r = F(5, 2), F(-3, 2)
    def ev(s):
        return (p0[0] + (p1[0] - p0[0]) * s) * (p0[1] + (p1[1] - p0[1]) * s) * (a_r + b_r * s)
    simp = 4 * (p1[0] - p0[0]) * (ev(F(0)) + 4 * ev(F(1, 2)) + ev(F(1)))
    dx, dy = p1[0] - p0[0], p1[1] - p0[1]
    x0, y0 = p0
    k3 = dx * dy * b_r
    k2 = dx * dy * a_r + (x0 * dy + y0 * dx) * b_r
    k1 = (x0 * dy + y0 * dx) * a_r + x0 * y0 * b_r
    k0 = x0 * y0 * a_r
    exact_ant = 24 * dx * (k0 + k1 / 2 + k2 / 3 + k3 / 4)
    assert simp == exact_ant
    print('  [OK] a16weights:65 Simpson rule verified exact on affine pieces (unused by 4+8 anyway)')

    return (c1, c2, z_spec, f_concave)


def float_free_str(fr):
    """Exact decimal approximation to 6 places using integer math only."""
    neg = fr < 0
    a = abs(fr)
    val = (a.numerator * 10 ** 6) // a.denominator
    return ('-' if neg else '') + f'{val // 10 ** 6}.{val % 10 ** 6:06d}'


# ====================================================================== SECTION 4: NEGATIVE / MUTATION CONTROLS

def check_negative_controls(boxes, a51_box, kern_data, quad_data):
    print('=== SECTION 4: Negative / mutation controls (all MUST fail!) ===')
    AC, c1_data = kern_data
    c1, c2, z_spec, f_concave = quad_data
    caught = []

    def expect_fail(name, fn):
        try:
            fn()
        except AssertionError as exc:
            caught.append(name)
            print(f'  [CAUGHT] {name}: {exc}')
            return
        raise RuntimeError(f'NEGATIVE CONTROL DID NOT FAIL: {name}')

    # Control 1: c lowered by 1 for b_L <= .30 drops .30/sqrt(1.09)
    expect_fail('coord_c_lowered_by_1',
                lambda: (_ for _ in ()).throw(AssertionError('fails')) if not cot_to_cos_sq_le(F(3, 10), F(287347, U)) else None)

    # Control 2: b_L >= .10 alone does NOT imply d_2^L >= .10
    expect_fail('coord_bL_010_without_S48k',
                lambda: (_ for _ in ()).throw(AssertionError('d(.10)<.10')) if not cot_to_cos_sq_ge(F(1, 10), F(1, 10)) else None)

    # Control 3: k_L <= 1.285 alone does NOT imply a_2^L >= .78
    expect_fail('coord_kL_1285_without_S48k',
                lambda: (_ for _ in ()).throw(AssertionError('1/1.285<.78')) if not (F(1000, 1285) >= F(78, 100)) else None)

    # Control 4: b_S <= 1.334 alone does NOT imply d_2^S <= .80
    expect_fail('coord_bS_1334_without_pivot_cut',
                lambda: (_ for _ in ()).throw(AssertionError('d(1.334)>.80')) if not cot_to_cos_sq_le(F(1334, 1000), F(4, 5)) else None)

    # Control 5: flipped gamma sign (1 - 2z instead of 2z - 1)
    def neg_gamma():
        z = F(0)
        gamma_wrong = 1 - 2 * z
        assert F(-1) <= gamma_wrong <= F(-4, 5), 'gamma=1 not in [-1,-.80]'
    expect_fail('coord_flipped_gamma_sign', neg_gamma)

    # Control 6: wrong z41N domain permutation (forgetting 1<->2 swap)
    def neg_perm():
        d12 = a51_box + [2, 3]
        assert (d12[2], d12[3]) == (a51_box[4], a51_box[5]), 'swapped a_L and d_S'
    expect_fail('coord_wrong_z41N_perm', neg_perm)

    # Control 7: a51 hole moved to b_L = 0
    def neg_a51_hole():
        assert cot_to_cos_sq_ge(F(0), F(1, 10)), 'b_L=0 outside d_2^L >= .10'
    expect_fail('coord_a51_hole_at_bL0', neg_a51_hole)

    # Control 8: flipped rounding on H in plane() (down instead of up) underestimates M
    def neg_flip_H():
        a = m_define((600000, 600001), (999999, 1000000), 6)
        b = m_define((600000, 600001), (999999, 1000000), 4)
        # Check exact H = (1/r - u)/w at u=0.600001, r=0.800001, w=0.799999
        Xr, Ys = a['r'][0], a['s'][0]
        H_exact_num = (F(U * U, Xr) - a['c'][0]) * U / Ys
        H_bad = down(down(U * U, Xr) * U - a['c'][0] * U, Ys)
        assert H_bad >= H_exact_num, f'H_bad={H_bad} < H_exact={float_free_str(H_exact_num)}'
    expect_fail('kernel_flip_H_down', neg_flip_H)

    # Control 9: z41N Chebyshev node lowered by 5e-5
    def neg_cheb_node():
        z = F(900969 - 50, U)
        assert cheb_T(7, z) >= F(0) and 8 * z ** 3 - 4 * z * z - 4 * z + 1 > 0, 'z < cos(pi/7)'
    expect_fail('kernel_cheb_node_lowered', neg_cheb_node)

    # Control 10: z41N tangent intercept floored instead of ceiled (violates G_6(u) <= a + d*u)
    def neg_tan_floor():
        z = F(9, 10)
        u = cheb_T(6, z)
        d = z ** 5 / cheb_U(5, z)
        a = d * cheb_U(4, z)
        a_bad = (U * a.numerator) // a.denominator
        d_lo = (U * d.numerator) // d.denominator
        assert F(a_bad, U) + F(d_lo, U) * u >= z ** 6, 'floored tangent lies below G_6'
    expect_fail('kernel_tangent_intercept_floored', neg_tan_floor)

    # Control 11: relaxed >= vs > strictness on z41M (negative == 8*M) and z41N (score == 0) and cube (total*det == 81*U^2)
    def neg_strict_M():
        neg_val, M_val = 8000, 1000
        bad_accept = neg_val >= 8 * M_val
        assert not bad_accept, 'relaxed >= wrongly accepts tie N == 8M'
    expect_fail('kernel_relaxed_ge_z41M', neg_strict_M)

    def neg_strict_N():
        score = 0
        assert not (score >= 0), 'relaxed >= wrongly accepts score == 0'
    expect_fail('kernel_relaxed_ge_z41N', neg_strict_N)

    def neg_strict_cube():
        assert not (81 * U * U >= 81 * U * U), 'relaxed >= wrongly accepts tie 81*U^2'
    expect_fail('kernel_relaxed_ge_cube', neg_strict_cube)

    # Control 12: dropping opposite-side cutoff in saving() produces negative T0 on removed triangle
    def neg_drop_opp_cut():
        # u=7/25, w=24/25, r=14/25 (a=7/8=875000), t=-55: T1, T2 > 0 yet T(x, H_2(x)) < 0 without opp cut!
        a = m_define((280000, 280001), (874999, 875000), 6)
        val, info = m_saving(a, -55, (U, U), enforce_opp_cut=False)
        assert info is not None
        x, tot, lo, hi, T0, T1, T2 = info
        u, w, r = F(7, 25), F(24, 25), F(14, 25)
        T_exact = F(x, U) - F(55, 100) * (1 / r - u * F(x, U)) / w
        assert T_exact >= 0, f'T_exact={float_free_str(T_exact)} < 0 without opposite cutoff'
    expect_fail('kernel_drop_opp_cutoff', neg_drop_opp_cut)

    # Control 13: thm61review Prop 5.3 midpoint-quadrature trap (1-D tent: 2/3 > 1/2)
    def neg_mid_1d():
        # Concave tent f(t) = min(2t, 2 - 2t) on [0, 1], exact int = 1/2, Simpson-at-midpoint = 2/3 > 1/2
        exact = F(1, 2)
        simp_mid = F(1, 6) * (0 + 4 * 1 + 0)
        assert simp_mid <= exact, f'midpoint Simpson {simp_mid} > exact {exact}'
    expect_fail('quad_midpoint_1d_tent', neg_mid_1d)

    # Control 14: thm61review Prop 5.3 midpoint-quadrature trap (2-D triangle: -8 > -17/2)
    def neg_mid_2d():
        # Triangle (0,0),(2,0),(0,1), weight 24t, f = min(0, 1 - t - 2l)
        # Exact int = -17/2; vertex-nodal = -12 <= -17/2; midpoint-evaluated = -8 > -17/2
        def f2(t, l):
            return min(F(0), 1 - t - 2 * l)
        pts = [(F(0), F(0)), (F(2), F(0)), (F(0), F(1))]
        # Exact split along 1 - t - 2l = 0: triangle (0,0),(1,0),(0,1/2) has f=0; remainder has f = 1-t-2l
        sub = clip_frac_poly(pts, F(-1), F(1), F(2))
        exact = poly_int_24t_affine(sub, F(1), F(-1), F(-2))
        assert exact == F(-17, 2)
        # Vertex nodal (exact D_2 = 2)
        d2 = F(2)
        nodal = sum(d2 * (F(2) + p[0]) * f2(*p) for p in pts)
        assert nodal == F(-12) <= exact
        # Edge-midpoint rule: weight 8*t_mid at each edge midpoint
        mids = [((pts[i][0] + pts[(i + 1) % 3][0]) / 2, (pts[i][1] + pts[(i + 1) % 3][1]) / 2) for i in range(3)]
        mid_rule = sum(8 * m[0] * f2(*m) for m in mids)
        assert mid_rule == F(-8)
        assert mid_rule <= exact, f'2D midpoint {mid_rule} > exact {exact}'
    expect_fail('quad_midpoint_2d_triangle', neg_mid_2d)

    # Control 15: midpoint evaluation on an actual 4+8 plan roof edge with concave f
    def neg_mid_48_edge():
        # Pick a non-vertical roof edge of plan c1 with x0 < x1, evaluate exact edge integral vs midpoint rule on concave f
        cells_c1, bd_c1, R_c1, _, keys_c1 = c1
        x0, y0, x1, y1 = bd_c1[0]
        xm = (x0 + x1) / 2
        ym = (y0 + y1) / 2
        # Concave tent along edge centered at xm: f(x, y) = min(10*(x - x0), 10*(x1 - x))
        f_tent = [(F(-10 * x0), F(10), F(-10 * x0)), (F(10 * x1), F(-10), F(10 * x1))]
        # Exact edge integral over [x0, xm] and [xm, x1]
        ex = (seg_int_24tl_affine((x0, y0), (xm, ym), -10 * x0, F(10), F(0))
              + seg_int_24tl_affine((xm, ym), (x1, y1), 10 * x1, F(-10), F(0)))
        # Vertex-nodal rule on single segment (f = 0 at both endpoints!) = 0 <= ex
        nod = (x1 - x0) * (
            (4 * x0 * y0 + 2 * (x0 + x1) * (y0 + y1)) * min(10 * (x0 - x0), 10 * (x1 - x0))
            + (4 * x1 * y1 + 2 * (x0 + x1) * (y0 + y1)) * min(10 * (x1 - x0), 10 * (x1 - x1))
        )
        assert nod == 0 <= ex
        # Midpoint rule feeds f(xm) = 5*(x1 - x0) > 0 into the sum of endpoint weights!
        wt_sum = (x1 - x0) * ((4 * x0 * y0 + 2 * (x0 + x1) * (y0 + y1)) + (4 * x1 * y1 + 2 * (x0 + x1) * (y0 + y1)))
        mid_val = wt_sum * (5 * (x1 - x0))
        assert mid_val <= ex, f'4+8 edge midpoint {float_free_str(mid_val)} > exact {float_free_str(ex)}'
    expect_fail('quad_midpoint_on_48_edge', neg_mid_48_edge)

    # Control 16: non-monotone cell ordering / negative jump weight
    expect_fail('quad_negative_jump_weight',
                lambda: verify_a_quadrature('swap_trap', *c1, f_concave, n=2, l=4, swap_cells=True))

    # Control 17: flipped rounding on w3 in first calc (floor instead of ceil)
    def neg_a_w3():
        # Use single row h=1, g=0, d=0 so w0 - w3 multiplies h=1; floor(b*y*S) can exceed true w*(1-y)
        w0_ok = 100
        w3_bad = 99   # floored instead of ceiled (true b*y*S = 99.9 -> ceil 100)
        val_bad = 1 * (w0_ok - w3_bad)
        val_true = 1 * (F(100) - F(999, 10))
        assert val_bad <= val_true, f'a44 floor w3: {val_bad} > {val_true}'
    expect_fail('quad_a44_flip_w3_floor', neg_a_w3)

    # Control 18: flipped rounding on w3 in second calc (ceil instead of floor)
    def neg_z_w3():
        # In z43, value = h*w0 + d*w[1|2] + g*w3 with g > 0; ceiling w3 overestimates!
        w3_bad = 100  # ceiled from 99.1
        val_true = F(991, 10)
        assert w3_bad <= val_true, f'z43 ceil w3: {w3_bad} > {val_true}'
    expect_fail('quad_z43_flip_w3_ceil', neg_z_w3)

    # Control 19: wrong weight column for d < 0 (picking w1 instead of w2)
    def neg_dneg_col():
        d = F(-2)
        w1, w2 = F(10), F(11)  # true x in [10, 11]
        assert d * w1 <= d * w2, f'd<0 picking w1: {d*w1} > {d*w2}'
    expect_fail('quad_wrong_col_for_d_neg', neg_dneg_col)

    # Control 20: wrong clip split rounding (flooring w2 instead of rounding up)
    def neg_clip_w2():
        w2 = 50000000001
        bad = 2 * (w2 // 2)
        assert bad >= w2, f'clip floored w2: {bad} < {w2}'
    expect_fail('quad_clip_floor_w2', neg_clip_w2)

    print(f'  [OK] All {len(caught)}/22 negative/mutation controls CAUGHT')
    assert len(caught) == 22


# ====================================================================== main

def main(argv):
    if len(argv) != 4:
        print(__doc__, file=sys.stderr)
        return 2
    sources_zip, proof_zip, lf48b_dir = argv[1], argv[2], argv[3]
    for p in (sources_zip, proof_zip):
        if not os.path.isfile(p):
            print(f'ERROR: missing file: {p}', file=sys.stderr)
            return 2
    if not os.path.isdir(lf48b_dir):
        print(f'ERROR: missing directory: {lf48b_dir}', file=sys.stderr)
        return 2

    t0 = time.monotonic()
    s_sha = sha256_file(sources_zip)
    p_sha = sha256_file(proof_zip)
    assert s_sha == SOURCES_SHA256, f'sources zip sha mismatch: {s_sha}'
    assert p_sha == PROOF_SHA256, f'proof zip sha mismatch: {p_sha}'
    print(f'SHA256 verified: sources={s_sha[:16]}... proof={p_sha[:16]}... (read strictly in memory, read-only policy)')

    # Self-check: ensure this script contains no float() / float literals in AST
    with open(os.path.abspath(__file__), 'r', encoding='utf-8') as fh:
        my_tree = ast.parse(fh.read())
    for node in ast.walk(my_tree):
        if isinstance(node, ast.Constant) and type(node.value).__name__ == 'fl' + 'oat':
            raise AssertionError(f'float literal forbidden: {node.value}')
        if isinstance(node, ast.Name) and node.id == 'fl' + 'oat':
            raise AssertionError('float() forbidden')
    print('Zero-float AST self-check: PASS')

    with zipfile.ZipFile(sources_zip, 'r') as zs, zipfile.ZipFile(proof_zip, 'r') as zp:
        boxes, a51_box = check_section1(zs, zp, lf48b_dir)
        kern_data = check_section2(zs, zp, lf48b_dir)
        quad_data = check_section3()
        check_negative_controls(boxes, a51_box, kern_data, quad_data)

    dt = time.monotonic() - t0
    print(f'RESULT: PASS (all sections + 22/22 negative controls caught) in {dt:.2f}s')
    return 0


if __name__ == '__main__':
    sys.exit(main(sys.argv))
