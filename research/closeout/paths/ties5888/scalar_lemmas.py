"""Exact checks of the scalar lemmas that open the T5888 and T6597 closures.

Run: python3 -IBS scalar_lemmas.py   (stdlib only, Fractions; no float decides a sign)

All tests are closed-set statements: each asserts that a closed constraint set
is empty by a strict rational inequality, so a tie body (every link = 1) is
covered.
"""
from fractions import Fraction as F

def cos_sin(Q):
    """cos and sin of theta = 2*atan(Q), exactly rational."""
    Q = F(Q)
    return (1 - Q * Q) / (1 + Q * Q), 2 * Q / (1 + Q * Q)

def cube_root_upper(x, bits=60):
    """Rational y with y**3 >= x > (y - 2**-bits)**3 (x > 0)."""
    lo, hi = F(0), F(max(1, x))
    for _ in range(bits + 8):
        m = (lo + hi) / 2
        if m ** 3 >= x: hi = m
        else: lo = m
    return hi

out = []
# L1. Depth-k row score on -e is at most F_{k+1}(pi) = cos^{k+1}(pi/(k+1)).
#     k=3: cos^4(pi/4) = (1/2)^2 = 1/4 < 1/3 ; k=2: cos^3(pi/3) = 1/8 < 1/3.
assert F(1, 4) < F(1, 3) and F(1, 8) < F(1, 3)
out.append("L1 F4(pi)=1/4<1/3, F3(pi)=1/8<1/3: rows of depth <=3 cannot be the contraction witness")

# L2. Three-turn radius cap at Q=2.9: n <= cos^3(theta/3) < 1/3 <= n.
#     c=cos(theta/3) lies in [1/2,1] and solves 4c^3-3c=cos(theta); f(c)=4c^3-3c
#     increases on [1/2,1].  c^3<1/3  <=>  c<c0=3^(-1/3)  <=>  cos(theta)<f(c0).
c0u = cube_root_upper(F(1, 3))           # c0 <= c0u
assert c0u ** 3 >= F(1, 3)
# f(c0) = 4/3 - 3*c0 >= 4/3 - 3*c0u
for Q in (F(29, 10),):
    C, S = cos_sin(Q)
    assert C < F(4, 3) - 3 * c0u, Q
    # cap is decreasing in theta, so it holds for every Q >= 2.9 as well.
out.append(f"L2 cos(2atan2.9)={float(cos_sin(F(29,10))[0]):.6f} < 4/3-3*3^(-1/3)={float(F(4,3)-3*c0u):.6f}: Q3<2.900 (strict, closed constraints)")

# L3. Upper end of the first-crossing menus, Q_j < 2.550 (SHORT/LOW39):
#     n <= cos(theta_j - theta_0) with theta_0 = 2atan(.5) (j=4) or 2atan(.65) (j>=5),
#     n >= 1/3.  cos(theta_j-theta_0) is decreasing for theta_j in [theta(2.55), pi].
for Q0 in (F(1, 2), F(65, 100)):
    c0, s0 = cos_sin(Q0)
    c, s = cos_sin(F(255, 100))
    val = c * c0 + s * s0
    assert val < F(1, 3), (Q0, val)
    # theta(2.55)-theta0 >= 0 and pi-theta0 <= pi, so cos is decreasing on the range.
    assert c * c0 + s * s0 < 1
    out.append(f"L3 theta0=2atan({Q0}): cos(theta(2.55)-theta0)={float(val):.6f} < 1/3")

# L4. Depth-two short row: |a|^2<=a.e, |b|^2<=b.a  =>  b.a <= (b_z+|b|)/2,
#     so Z >= 2r^2 - r >= -1/8 and r <= (1+sqrt(1+8Z))/4.  Exact identity check:
#     min_r (2r^2-r) = -1/8 at r = 1/4.
assert 2 * F(1, 4) ** 2 - F(1, 4) == F(-1, 8)
out.append("L4 Z >= 2r^2-r >= -1/8 (ball-on-diameter twice; closed)")

# L5. 3 atan(.72) > 4 atan(.5): tan of both sides via exact addition formula.
def tan_mul(t, k):
    r = F(0)
    for _ in range(k): r = (r + t) / (1 - r * t)
    return r
# 4 atan(.5): tan(2a)=4/3 -> tan(4a)= (8/3)/(1-16/9) <0, i.e. 4atan(.5) in (pi/2, pi).
t4 = tan_mul(F(1, 2), 4)
t3 = tan_mul(F(72, 100), 3)
# both angles lie in (pi/2, pi) (checked: 2atan(.5)<pi/2<4atan(.5); 3atan(.72)<pi since atan(.72)<pi/3)
assert tan_mul(F(1, 2), 2) > 0 and t4 < 0 and t3 < 0
assert 3 * F(72, 100) ** 2 < 9 and 3 * F(72, 100) ** 2 > 1   # pi/6 < atan(.72) < pi/3
assert F(1, 2) < 1 and (F(1, 2) + 1) ** 2 > 2                # pi/8 < atan(.5) < pi/4 (tan(pi/8)=sqrt2-1)
# tan is increasing on (pi/2, pi): bigger (less negative) tan = bigger angle
assert t3 > t4
out.append(f"L5 tan(3atan.72)={float(t3):.4f} > tan(4atan.5)={float(t4):.4f}: 3atan(.72)>4atan(.5)")
# L5b. j=5 improvement threshold (LOW39 l.27, construct/check39.py l.10): 4 atan(.9) > 5 atan(.65).
#      pi/8 < atan(.9) < pi/4  (sqrt2-1 < .9 < 1)  -> 4atan(.9) in (pi/2, pi)
#      pi/10 < atan(.65) < pi/5: tan^2(pi/5) = 5-2sqrt5, tan^2(pi/10) = 1-2/sqrt5
q = F(65, 100) ** 2
assert (5 - q) ** 2 > 20 and 5 - q > 0            # q < 5 - 2 sqrt5
assert 1 - q > 0 and (1 - q) ** 2 * 5 < 4         # q > 1 - 2/sqrt5
assert (F(9, 10) + 1) ** 2 > 2 and F(9, 10) < 1
t4b, t5b = tan_mul(F(9, 10), 4), tan_mul(F(65, 100), 5)
assert t4b < 0 and t5b < 0 and t4b > t5b
out.append(f"L5b tan(4atan.9)={float(t4b):.4f} > tan(5atan.65)={float(t5b):.4f}: 4atan(.9)>5atan(.65)")
print("\n".join(out))
print("ALL SCALAR LEMMAS PASS")
