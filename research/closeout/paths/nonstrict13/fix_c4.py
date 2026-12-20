"""Exact rational recheck for item C4 of FIX_ordinary_mark.md (non-strict 13-facet programme).

ordinary.tex:748-749 removes a strip "only if its upper bound does not exceed 337105/10^6",
which relies on H > c with c = 337105/10^6 (Proposition prop:root, principles.tex:1075-1164).
That proposition is a proof by contradiction from the CLOSED hypothesis H <= B.  Its only
numerical content is a finite list of rational inequalities in B and s = 237983/10^6.  This
script (own code, nothing imported from the source tree) redoes them exactly with Fractions:

  P1  64(3B-1) <= 27 B u^3                       (Step 1 contradiction)
  P2  0 < h < 1-2B,  (s-h+2(1-2B))^2 > 13 w      (Step 2: low poles cannot be visited)
  P3  u^2 > 9 w                                  (Step 2: forces j = 10)
  P4  0 < w,  9 w < 1,  1/9 <= s + w             (Step 3: tail bound and S-range)
  P5  a, b, D, E, F > 0 and C + D/(s+w) + E/(s+w)^2 > 0   (Step 3 contradiction)

with u = (B+s)/(1+B), h = u-s, w = 2su-u^2 and C..F as in principles.tex:1150-1161.
It records the margins at B = c, then scans B upward on the grid 10^-8 to find how far
the same proof (same s) still closes.  Any such B' gives H > B' > c, so every strip with
upper bound <= c is removed with strict margin >= B' - c, even on the pessimistic reading
that only H >= c were available.

It also checks two exact constants used in the B5 argument (seven-grid, ordinary.tex:1568-1569).

Run:  "C:\\Users\\david\\.venvs\\lonefacet-audit\\Scripts\\python.exe" -B research\\closeout\\paths\\nonstrict13\\fix_c4.py
"""
from fractions import Fraction as Fr

S0 = Fr(237983, 10**6)
C_PAPER = Fr(337105, 10**6)


def quantities(B, s=S0):
    u = (B + s) / (1 + B)
    h = u - s
    w = 2 * s * u - u * u
    a = (s**3 + h**3) / 6 + h * w / 2
    b = 3 * (s**5 + h**5) / 40 + h**3 * w / 4 + 3 * h * w * w / 8
    C = u * u - 10 * w
    D = 2 * u * a + u**4 / 600 - 5 * w * w
    E = a * a + 2 * u * b + 4 * u**3 * a / 600 - 10 * w**3 / 3
    F = 2 * a * b - 10 * w**4 / (4 * (1 - 9 * w))
    Smax = s + w
    final = C + D / Smax + E / Smax**2
    return dict(u=u, h=h, w=w, a=a, b=b, C=C, D=D, E=E, F=F, Smax=Smax, final=final)


def checks(B, s=S0):
    q = quantities(B, s)
    u, h, w = q['u'], q['h'], q['w']
    m = {
        'P1 27Bu^3-64(3B-1) >= 0': 27 * B * u**3 - 64 * (3 * B - 1),
        'P2a h > 0': h,
        'P2b (1-2B)-h > 0': (1 - 2 * B) - h,
        'P2c (s-h+2(1-2B))^2-13w > 0': (s - h + 2 * (1 - 2 * B))**2 - 13 * w,
        'P3 u^2-9w > 0': u * u - 9 * w,
        'P4a w > 0': w,
        'P4b 1-9w > 0': 1 - 9 * w,
        'P4c s+w-1/9 >= 0': s + w - Fr(1, 9),
        'P5a a > 0': q['a'],
        'P5b b > 0': q['b'],
        'P5c D > 0': q['D'],
        'P5d E > 0': q['E'],
        'P5e F > 0': q['F'],
        'P5f C+D/(s+w)+E/(s+w)^2 > 0': q['final'],
    }
    ok = all(v >= 0 if k.startswith(('P1', 'P4c')) else v > 0 for k, v in m.items())
    return ok, m, q


def fmt(x):
    return f'{float(x):+.12e}'


lines = []
ok, m, q = checks(C_PAPER)
lines.append(f'Proposition prop:root at B = c = 337105/10^6, s = 237983/10^6 (exact Fractions)')
for k in ('u', 'h', 'w', 'C', 'D', 'E', 'F'):
    lines.append(f'  {k:2s} = {fmt(q[k])}')
for k, v in m.items():
    lines.append(f'  {k:32s} margin {fmt(v)}')
lines.append(f'  all checks pass: {ok}')
lines.append(f'  paper claims final > 47787/10^9: {q["final"] > Fr(47787, 10**9)} '
             f'(final - 47787/10^9 = {fmt(q["final"] - Fr(47787, 10**9))})')

# Scan upward on a 10^-8 grid: first failure.
step = Fr(1, 10**8)
k = 0
last_ok = C_PAPER
while True:
    B = C_PAPER + k * step
    good, mm, _ = checks(B)
    if not good:
        failing = [name for name, v in mm.items()
                   if not (v >= 0 if name.startswith(('P1', 'P4c')) else v > 0)]
        break
    last_ok = B
    k += 1 if k < 100 else 25  # fine near c, coarser further out (still exact)
lines.append('')
lines.append(f'Upward scan (s fixed): last passing B on the scan = {last_ok} = {float(last_ok):.8f}')
lines.append(f'  first failing scanned B = {B} = {float(B):.8f}; failing checks: {failing}')
# confirm every grid point between c and the chosen B' passes is not needed: the proof is run
# once at B' itself.  Choose a round B' with margin and verify it directly.
Bp = Fr(3372, 10**4)
okp, mp, qp = checks(Bp)
lines.append(f'Direct run at B\' = 3372/10^4: all checks pass = {okp}')
for kname, v in mp.items():
    lines.append(f'  {kname:32s} margin {fmt(v)}')
if okp:
    lines.append(f'  hence H > 3372/10^4: a removed strip (upper bound <= c) has margin >= '
                 f'{Bp - C_PAPER} = {float(Bp - C_PAPER):.1e}')
else:
    lines.append("  so the proof with s fixed does NOT reach 3372/10^4: c is close to this proof's limit")

# Retune s (the proof allows any s; it only needs the checks): for B' = c + delta,
# look for s on the grid 10^-6 for which every check passes.
lines.append('')
lines.append("Retuned s for B' = c + delta (grid 10^-6 in s, exact checks):")
best = None
for delta_e7 in (1, 5, 10, 20, 50, 100):
    Bd = C_PAPER + Fr(delta_e7, 10**7)
    found = None
    for j in range(0, 2001):
        s = S0 + Fr(j, 10**6)
        good, mm, _ = checks(Bd, s)
        if good:
            found = (s, min(mm.values()))
            break
    if found:
        s, _ = found
        _, mm, _ = checks(Bd, s)
        lines.append(f"  delta = {delta_e7}e-7: passes with s = {s} ({float(s):.6f}); "
                     f"P1 margin {fmt(mm['P1 27Bu^3-64(3B-1) >= 0'])}, "
                     f"P5f margin {fmt(mm['P5f C+D/(s+w)+E/(s+w)^2 > 0'])}")
        best = (Bd, s)
    else:
        lines.append(f'  delta = {delta_e7}e-7: no s in [s0, s0+2e-3] on the grid passes')
if best:
    lines.append(f"  largest tested B' that closes: {best[0]} = {float(best[0]):.7f} with s = {best[1]}")

# B5 constants (seven-grid, b = 5): ||z_4|| >= 2H > C_{i+1}(0) for i = 1, 2.
H_low = Fr(33822, 10**5)
C2_0 = Fr(1, 2)                       # cos^2(pi/4)
C3_0_sq = Fr(27, 64)                  # (cos^3(pi/6))^2 = (3 sqrt3/8)^2
lines.append('')
lines.append('B5 constants (seven-grid, b = 5):')
lines.append(f'  2H_low - C_2(0) = {fmt(2 * H_low - C2_0)} (> 0: {2 * H_low > C2_0})')
lines.append(f'  (2H_low)^2 - C_3(0)^2 = {fmt((2 * H_low)**2 - C3_0_sq)} (> 0: {(2 * H_low)**2 > C3_0_sq})')
lines.append(f'  (2/3)^2 - C_3(0)^2 = {fmt(Fr(4, 9) - C3_0_sq)} (> 0 even with only H >= 1/3: {Fr(4, 9) > C3_0_sq})')
lines.append(f'  1 - 2*C_6(-1) = 1 - 27/32 = {fmt(1 - 2 * Fr(27, 64))} (> 0, so low poles have h_i > 0)')

print('\n'.join(lines))
