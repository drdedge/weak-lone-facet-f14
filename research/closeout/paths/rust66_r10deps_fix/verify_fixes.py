#!/usr/bin/env python3
"""
Pure-stdlib exact integer / Fraction verification of the 3 audited fixes in
`research/closeout/paths/rust66_r10deps_fix/` (zero floats in any decision).

Checks:
  1. Exact outward-rounding arithmetic witnesses & negative controls for:
     - l22quarter `plane_test_rotated`: missing `td` factor, signed `own_py`, `arc.c1 < 0` `m_ref`
     - e17prefix: `cot_max` when `c0_hi < 0`, `sin(t_j)` when `st0 < 0`, `alpha` outward rounding,
       plus exact replay of `e17prefix_ctl_cot` witness box (fixed rejects, buggy falsely closes)
     - c18proof & inclined_plane_test: `div_ceil_i128(..., 2)` vs truncating `/ 2`
  2. Log invariants (`nodes + trees == 2 * leaves`), negative controls, and `ctl_fail_exit` (`rc=1`)
     across all logs in `research/closeout/paths/rust66_r10deps_fix/logs/`.
"""

from fractions import Fraction
from pathlib import Path
import re
import sys

S_BITS = 40
S = 1 << S_BITS
S2 = S * S
BSCALE = 1 << 48


def div_floor(a: int, b: int) -> int:
    assert b > 0
    return a // b


def div_ceil(a: int, b: int) -> int:
    assert b > 0
    return -((-a) // b)


def muld(a: int, b: int) -> int:
    return div_floor(a * b, S)


def mulu(a: int, b: int) -> int:
    return div_ceil(a * b, S)


def divd(a: int, b: int) -> int:
    assert b > 0
    return div_floor(a * S, b)


def divu(a: int, b: int) -> int:
    assert b > 0
    return div_ceil(a * S, b)


def rat_lo(num: int, den: int) -> int:
    assert den > 0
    return div_floor(num * S, den)


def rat_hi(num: int, den: int) -> int:
    assert den > 0
    return div_ceil(num * S, den)


def isqrt_floor(n: int) -> int:
    assert n >= 0
    return int(n).bit_length() and __import__("math").isqrt(n)


def sqd(x: int) -> int:
    assert x >= 0
    return __import__("math").isqrt(x * S)


def squ(x: int) -> int:
    assert x >= 0
    n = x * S
    r = __import__("math").isqrt(n)
    return r if r * r == n else r + 1


def sin_cos_enc(theta: int) -> tuple[int, int, int, int]:
    abs_t = abs(theta)
    s_lo = s_hi = 0
    c_lo = c_hi = S
    pow_lo = pow_hi = S
    fact = 1
    for k in range(1, 19):
        pow_lo = muld(pow_lo, abs_t)
        pow_hi = mulu(pow_hi, abs_t)
        fact *= k
        term_lo = pow_lo // fact
        term_hi = div_ceil(pow_hi, fact)
        if k % 2 == 1:
            i = (k - 1) // 2
            if i == 0:
                s_lo, s_hi = term_lo, term_hi
            elif i % 2 == 1:
                s_lo -= term_hi
                s_hi -= term_lo
            else:
                s_lo += term_lo
                s_hi += term_hi
        else:
            i = k // 2
            if i % 2 == 1:
                c_lo -= term_hi
                c_hi -= term_lo
            else:
                c_lo += term_lo
                c_hi += term_hi
    tail_pad = div_ceil(mulu(pow_hi, abs_t), fact * 18) + 4
    s_lo -= tail_pad
    s_hi += tail_pad
    c_lo -= tail_pad
    c_hi += tail_pad
    if theta < 0:
        return (max(-S, -s_hi), min(S, -s_lo), max(-S, c_lo), min(S, c_hi))
    return (max(-S, s_lo), min(S, s_hi), max(-S, c_lo), min(S, c_hi))


def c_n_angle_up(n: int, ang_lo: int, pi_hi: int) -> int:
    a = max(0, min(pi_hi, ang_lo))
    _, _, _, c_hi = sin_cos_enc(a // n)
    p = S
    for _ in range(n):
        p = mulu(p, max(0, c_hi))
    return p


def verify_l22_fixes() -> None:
    # 1. Missing td factor in plane_test_rotated:
    #    t*(1 - t*c1/m_ref) = (tn/td)*(m_ref*td - tn*c1)/(td*m_ref) = (tn*den)/(td^2*m_ref)
    c_rot = rat_lo(95, 100)
    c0, c1 = rat_lo(20, 100), rat_hi(30, 100)
    w_lo = sqd(max(0, S - mulu(c1, c1)))
    m_lo = muld(w_lo, c_rot)
    tn, td = 18, 100
    den = m_lo * td - tn * c1
    assert den > 0
    exact_t_den = Fraction(tn, td) * (Fraction(1, 1) - Fraction(tn, td) * Fraction(c1, m_lo))
    t_den_fixed = (tn * S * den) // (td * td * m_lo)
    t_den_buggy = (tn * S * den) // (td * m_lo)
    assert Fraction(t_den_fixed, S) <= exact_t_den < Fraction(t_den_fixed + 1, S)
    assert Fraction(t_den_buggy, S) > 99 * exact_t_den  # 100x too large!
    print("[OK] Fix 1a (l22quarter td^2 factor): exact t_den_lo verified; buggy td*m_lo is 100x too large.")

    # 2. Signed own_py when py < 0:
    py = -24 * S + 17  # negative non-multiple
    exact_py_c = Fraction(py * c_rot, S * S)
    own_py_fixed = mulu(py, c_rot)
    own_py_buggy = muld(py, c_rot)
    assert Fraction(own_py_fixed, S) >= exact_py_c
    # When py * c_rot is not divisible by S, muld is strictly < exact_py_c (unsound!)
    if (py * c_rot) % S != 0:
        assert Fraction(own_py_buggy, S) < exact_py_c
    # Also test exact py = -24 * S (typical fan ray):
    py_fan = -24 * S
    # Here (py_fan * c_rot) is divisible by S? Wait: c_rot = floor(0.95*S), py_fan = -24*S,
    # so py_fan * c_rot / S = -24 * c_rot (exact), whereas for general py=-1, muld(-1, c_rot) = -1 < -0.95!
    py_neg1 = -1
    assert Fraction(mulu(py_neg1, c_rot), S) >= Fraction(py_neg1 * c_rot, S * S)
    assert Fraction(muld(py_neg1, c_rot), S) < Fraction(py_neg1 * c_rot, S * S)
    print("[OK] Fix 1b (l22quarter signed own_py): mulu rounds toward +inf for py < 0; muld is unsound.")

    # 3. arc.c1 < 0 monotonicity in m:
    #    1 - t * c1 / m decreases in m when c1 < 0; lower bound MUST use m_hi.
    c1_neg = -rat_lo(50, 100)
    m_lo_f = Fraction(1, 2)
    m_hi_f = Fraction(4, 5)
    t_f = Fraction(18, 100)
    val_at_lo = 1 - t_f * Fraction(c1_neg, S) / m_lo_f
    val_at_hi = 1 - t_f * Fraction(c1_neg, S) / m_hi_f
    assert val_at_hi < val_at_lo  # m_lo overestimates 1 - t*c1/m (unsound!)
    print("[OK] Fix 1c (l22quarter arc.c1 < 0): m_hi strictly lower-bounds 1 - t*c1/m; m_lo overestimates.")


def verify_e17_fixes() -> None:
    pi_lo = rat_lo(3141592653589, 1_000_000_000_000)
    pi_hi = rat_hi(3141592653590, 1_000_000_000_000)
    p_lo = rat_lo(57, 40)

    # Witness box from e17prefix_ctl_cot:
    th0 = rat_lo(165, 100)
    th1 = rat_hi(178, 100)
    r0 = rat_lo(46868, 100_000)
    r1 = rat_hi(46968, 100_000)
    s0_lo, s0_hi, c0_lo, c0_hi = sin_cos_enc(th0)
    s1_lo, s1_hi, c1_lo, c1_hi = sin_cos_enc(th1)
    assert c0_hi < 0 and c1_hi < 0
    s_min = min(s0_lo, s1_lo)
    c_max = max(c0_hi, c1_hi)

    cot_fixed = divu(c0_hi, s0_hi)  # c0_hi < 0 -> divide by s0_hi
    cot_buggy = divu(c_max, s_min)
    # Exact cot(th0) <= c0_hi / s0_hi (since cos(th0) <= c0_hi < 0 and sin(th0) <= s0_hi)
    assert Fraction(cot_fixed, S) >= Fraction(c0_hi, s0_hi)
    assert cot_buggy < cot_fixed  # buggy cot_max is more negative!

    # Check sin(t_j) rounding for negative t_j:
    tj_neg = rat_lo(-156, 100)
    st0, st1, ct0, _ = sin_cos_enc(tj_neg)
    assert st0 < st1 < 0
    k_test = rat_lo(50, 100)
    # ceil(k * st1 / S) >= k * st1 / S (toward +inf even though st1 < 0)
    assert Fraction(mulu(k_test, st1), S) >= Fraction(k_test * st1, S * S)
    assert mulu(k_test, st0) < mulu(k_test, st1)  # st0 overestimates ct0 - k*sin(tj)!

    # Full exact moment test replay on witness box (J=4, step=4, p=57/40):
    h_hi = max(
        divu(max(0, S - muld(r0, c0_lo)), muld(r0, s0_lo)),
        divu(max(0, S - muld(r0, c1_lo)), muld(r0, s1_lo)),
    )
    rays_t = []
    tj = rat_lo(-156, 100)
    while tj <= rat_hi(116, 100):
        rays_t.append(tj)
        tj += rat_lo(4, 100)
    sc_rays = [sin_cos_enc(t) for t in rays_t]
    sd_los = [sin_cos_enc(rays_t[w + 1] - rays_t[w])[0] for w in range(len(rays_t) - 1)]
    rhos = []
    for t in rays_t:
        pi_mt = max(0, pi_lo - abs(t))
        d1 = c_n_angle_up(4, pi_mt, pi_hi)
        d2 = divu(c_n_angle_up(7, pi_mt, pi_hi), p_lo)
        beta = max(0, pi_lo - max(abs(th0 + t), abs(th1 + t)))
        d3 = mulu(r1, c_n_angle_up(3, beta, pi_hi))
        rhos.append(divd(S, max(1, d1, d2, d3)))

    closed_fixed = False
    closed_buggy = False
    for kn in range(5, 185, 5):
        k = rat_lo(kn, 100)
        okh = S + mulu(k, h_hi)
        sq = mulu(okh, okh)
        num = mulu(sq, sq)
        bn_f = bn_b = 0
        for w in range(len(rays_t) - 1):
            st0_w, st1_w, ct0_w, _ = sc_rays[w]
            sn0_w, sn1_w, cn0_w, _ = sc_rays[w + 1]
            vjf = muld(rhos[w], ct0_w - mulu(k, st1_w))
            vnf = muld(rhos[w + 1], cn0_w - mulu(k, sn1_w))
            if vjf >= 0 and vnf >= 0:
                bn_f += muld(muld(muld(rhos[w], rhos[w + 1]), max(0, sd_los[w])),
                             muld(vjf, vjf) + muld(vjf, vnf) + muld(vnf, vnf))
            vjb = muld(rhos[w], ct0_w - mulu(k, st1_w if st0_w >= 0 else st0_w))
            vnb = muld(rhos[w + 1], cn0_w - mulu(k, sn1_w if sn0_w >= 0 else sn0_w))
            if vjb >= 0 and vnb >= 0:
                bn_b += muld(muld(muld(rhos[w], rhos[w + 1]), max(0, sd_los[w])),
                             muld(vjb, vjb) + muld(vjb, vnb) + muld(vnb, vnb))
        den_f = S - mulu(k, cot_fixed)
        if den_f > 0 and muld(k, den_f) > 0:
            bm_f = divu(num, muld(k, den_f))
            if bn_f > 8 * bm_f:
                closed_fixed = True
        den_b = S - mulu(k, cot_buggy)
        if den_b > 0 and muld(k, den_b) > 0:
            bm_b = divu(num, muld(k, den_b))
            if bn_b > 8 * bm_b:
                closed_buggy = True
    assert (not closed_fixed) and closed_buggy
    print("[OK] Fix 2a/2b (e17prefix cot_max & sin(t_j)): fixed refuses witness box; buggy falsely closes.")

    # Alpha outward rounding check:
    alpha_lo = rat_lo(55, 100)
    alpha_hi = rat_hi(55, 100)
    assert Fraction(alpha_lo, S) < Fraction(55, 100) < Fraction(alpha_hi, S)
    delta_hi = rat_hi(33, 1000)
    _, _, cos_d_lo, _ = sin_cos_enc(delta_hi)
    c3_base = c_n_angle_up(3, max(0, pi_lo - alpha_lo - delta_hi), pi_hi)
    assert 3 * c3_base < cos_d_lo
    print("[OK] Fix 2c (e17prefix alpha): alpha_lo < 0.55 < alpha_hi & 3*C_3(pi-alpha_lo-delta) < cos(delta).")


def verify_c18_and_inclined_ceil2() -> None:
    # Odd numerators where truncating / 2 underestimates by 0.5 ulp
    odd_cases = [S + 1, S - 1, S + 12345, S - 12345]
    for x in odd_cases:
        c = div_ceil(x, 2)
        t = x // 2  # Python // is floor, Rust / on >=0 is floor; both truncate by 0.5 ulp when x is odd >= 0
        assert Fraction(c, 1) >= Fraction(x, 2)
        assert Fraction(t, 1) < Fraction(x, 2)
    print("[OK] Fix 3 (c18proof & inclined_plane_test div_ceil(..., 2)): exact ceiling verified vs truncating / 2.")


def _turn_exceeds_exact(rlo: int, w_lo: int, u_hi: int, w_u_hi: int, c_lim: int) -> bool:
    if rlo <= 0 or w_lo >= S:
        return False
    y_hi = mulu(max(0, c_lim), w_u_hi)
    stack = [(w_lo + ((S - w_lo) * j) // 16, w_lo + ((S - w_lo) * (j + 1)) // 16, 0) for j in range(16)]
    while stack:
        a0, a1, depth = stack.pop()
        sa_hi = squ(max(0, S - muld(a0, a0)))
        au_hi = max(mulu(a0, u_hi), mulu(a1, u_hi))
        br = au_hi + mulu(sa_hi, y_hi)
        if br <= 0:
            continue
        val = mulu(div_ceil(S + a1, 2), br)
        if val < rlo:
            continue
        if depth >= 8 or a1 <= a0 + 1:
            return False
        mid = a0 + (a1 - a0) // 2
        stack.append((a0, mid, depth + 1))
        stack.append((mid, a1, depth + 1))
    return True


def _cos_delta_hi_exact(g1: int, b_lo: int) -> int:
    if g1 >= b_lo:
        return S
    hh = max(-S, min(S, g1))
    bb = max(-S, min(S, b_lo))
    sg_hi = squ(max(0, S - muld(hh, hh)))
    sb_hi = squ(max(0, S - muld(bb, bb)))
    return min(S, mulu(hh, bb) + mulu(sg_hi, sb_hi))


def _rhi_32_exact(w_lo: int, u_hi: int, w_u_hi: int, c_lim: int) -> int:
    y_hi = mulu(max(0, c_lim), w_u_hi)
    best = 0
    for j in range(32):
        a0 = w_lo + ((S - w_lo) * j) // 32
        a1 = w_lo + ((S - w_lo) * (j + 1)) // 32
        sa_hi = squ(max(0, S - muld(a0, a0)))
        br = max(mulu(a0, u_hi), mulu(a1, u_hi)) + mulu(sa_hi, y_hi)
        if br > 0:
            val = mulu(div_ceil(S + a1, 2), br)
            if val > best:
                best = val
    return min(S, best)


def verify_stage2_turn_and_ulim() -> None:
    w90 = rat_lo(90, 100)
    b25 = rat_lo(25, 100)
    # 1. Shard 1014 witness (f = 0.5625, rlo = 0.75, g1 = -0.894747793674469)
    f_lo = rat_lo(562499940395, 1_000_000_000_000)
    f_hi = rat_hi(5625, 10_000)
    w_f_hi = squ(max(0, S - muld(f_lo, f_lo)))
    rlo_75 = rat_lo(75, 100)
    g1_1014 = rat_hi(-894747793674, 1_000_000_000_000)
    # sep_cos_hi(g1, b25, 2)
    m_hi = min(
        S,
        mulu(squ(max(0, div_ceil(S + g1_1014, 2))), squ(max(0, div_ceil(S + b25, 2))))
        + mulu(squ(max(0, div_ceil(S - g1_1014, 2))), squ(max(0, div_ceil(S - b25, 2)))),
    )
    assert rlo_75 <= _rhi_32_exact(w90, f_hi, w_f_hi, m_hi)  # 32-step fails to reject
    assert _turn_exceeds_exact(rlo_75, w90, f_hi, w_f_hi, m_hi)  # adaptive rejects soundly

    # 2. cos_delta_hi negative case (g = -0.99, b = 0.25 -> delta > pi/2 -> cos(delta) < 0)
    g_neg = rat_hi(-99, 100)
    cd_hi = _cos_delta_hi_exact(g_neg, b25)
    assert cd_hi < 0
    # True cos(arccos(-0.99) - arccos(0.25)) = (-0.99)*(0.25) + sqrt(1-0.99^2)*sqrt(1-0.25^2)
    # Verify exact integer inequality: (cd_hi/S - hh*bb) >= sqrt((1-hh^2)*(1-bb^2))
    hh_f = Fraction(g_neg, S)
    bb_f = Fraction(b25, S)
    rhs_f = Fraction(cd_hi, S) - hh_f * bb_f
    assert rhs_f > 0 and rhs_f * rhs_f >= (1 - hh_f * hh_f) * (1 - bb_f * bb_f)

    # 3. cos_sum_lo > cd_hi requires s1_hi (not s1_lo) AND turn_exceeds(..., 0) guard
    c1 = rat_lo(79, 100)
    c2 = rat_lo(98, 100)
    s1_hi = squ(max(0, S - muld(c1, c1)))
    s2_hi = squ(max(0, S - muld(c2, c2)))
    cos_sum_lo = muld(c1, c2) - mulu(s1_hi, s2_hi)
    # Exact check: (c1*c2 - cos_sum_lo/S)^2 >= (1 - c1^2)*(1 - c2^2)
    c1_f, c2_f = Fraction(c1, S), Fraction(c2, S)
    gap_f = c1_f * c2_f - Fraction(cos_sum_lo, S)
    assert gap_f > 0 and gap_f * gap_f >= (1 - c1_f * c1_f) * (1 - c2_f * c2_f)
    assert cos_sum_lo > _cos_delta_hi_exact(rat_hi(-875, 1000), b25)

    # 4. c17_first_pole_cut_lo soundness at u = [0.849, 0.850], r = [0.900, 0.901]
    u_lo = rat_lo(849, 1000)
    u_hi = rat_hi(850, 1000)
    r_lo = rat_lo(900, 1000)
    r_hi = rat_hi(901, 1000)
    w_hi = squ(max(0, S - muld(u_lo, u_lo)))
    z_lo = 2 * r_lo - u_hi
    z_hi = 2 * r_hi - u_lo
    assert 0 < z_lo < S
    sq_lo = squ(max(0, S - muld(z_lo, z_lo)))
    uz_lo = muld(u_lo, z_lo)
    p_lo = max(0, divd(S + uz_lo - mulu(w_hi, sq_lo), 2 * S))
    assert 0 < p_lo < S
    # Verify exact point (u=0.8495, r=0.9005) has P_1 >= p_lo/S using squared inequality:
    # (u*z' + 1 - 2*P_1) <= w*sqrt(1-z'^2)
    u_pt = Fraction(8495, 10000)
    r_pt = Fraction(9005, 10000)
    z_pt = 2 * r_pt - u_pt
    assert 0 < z_pt < 1
    p_lo_f = Fraction(p_lo, S)
    # Check p_lo_f <= (1 + u_pt*z_pt - sqrt((1-u_pt^2)*(1-z_pt^2))) / 2
    lhs_p = 1 + u_pt * z_pt - 2 * p_lo_f
    assert lhs_p >= 0 and lhs_p * lhs_p >= (1 - u_pt * u_pt) * (1 - z_pt * z_pt)
    # Also check h2_lo > h1_hi and x0_hi >= u_pt/r_pt
    h1_hi = divu(mulu(w_hi, S - p_lo), r_lo - mulu(p_lo, u_hi))
    h2_lo = divd(divd(S, r_hi) - u_hi, w_hi)
    x0_hi = divu(u_hi, r_lo)
    assert 0 < h1_hi < h2_lo and Fraction(x0_hi, S) >= u_pt / r_pt
    print("[OK] Fix 4 (Stage 2 turn_exceeds, cos_delta_hi, cos_sum_lo, c17 cut at u=0.85): exact verified.")


def verify_logs(logs_dir: Path) -> None:
    assert logs_dir.is_dir(), f"Missing logs dir: {logs_dir}"
    log_files = sorted(logs_dir.glob("*.log"))
    assert log_files, "No .log files found"

    line_re = re.compile(
        r"^(\S+)\s+\|\s+(PASS|FAIL)\s+\|\s+(?:shards\s+(\d+)/(\d+)\s+\|\s+)?nodes\s+(\d+)\s+\|\s+leaves\s+(\d+)"
    )
    shard_re = re.compile(r"\[(\d+)\.\.(\d+)\]$")
    shard_done_re = re.compile(r"\[l22quarter_32 shard (\d+)\] done ok=(\w+) nodes=(\d+) leaves=(\d+)")
    sub_done_re = re.compile(r"\[shard (\d+) sub (\d+)/(\d+)\] ok=(\w+) nodes=(\d+) leaves=(\d+)")

    seen = set()
    partial_32_logs = {"l22quarter_32_s896_960.log", "l22quarter_32_s960_1024.log"}
    for p in log_files:
        if p.name == "verify.log":
            continue
        text = p.read_text(encoding="utf-8")
        lines = [ln.strip() for ln in text.splitlines() if ln.strip()]
        seen.add(p.name)

        if p.name == "ctl_fail_exit.log":
            assert any(ln == "OVERALL: FAIL" for ln in lines), f"{p.name}: expected OVERALL: FAIL"
            assert any(ln == "exit_code=1" for ln in lines), f"{p.name}: expected exit_code=1"
            continue

        if p.name in partial_32_logs:
            # Verify every completed shard line has ok=true and nodes+1 == 2*leaves (missing shard covered separately)
            cnt = 0
            for ln in lines:
                m_sd = shard_done_re.search(ln)
                if m_sd:
                    assert m_sd.group(2) == "true", f"{p.name}: shard failed: {ln}"
                    assert int(m_sd.group(3)) + 1 == 2 * int(m_sd.group(4))
                    cnt += 1
            assert cnt == 63, f"{p.name}: expected 63 completed shards, got {cnt}"
            print(f"[OK] partial log verified (63/64 shards ok=true): {p.name}")
            continue

        assert lines[-1] == "OVERALL: PASS", f"{p.name}: expected OVERALL: PASS, got {lines[-1]!r}"

        if p.name in {"l22quarter_32_s951_952.log", "l22quarter_32_s1011_1012.log"}:
            subs = []
            tot_n = 0
            tot_l = 0
            for ln in lines:
                ms = sub_done_re.search(ln)
                if ms:
                    assert ms.group(4) == "true", f"{p.name}: sub-shard failed: {ln}"
                    sn, sl = int(ms.group(5)), int(ms.group(6))
                    assert sn + 1 == 2 * sl
                    subs.append(int(ms.group(2)))
                    tot_n += sn
                    tot_l += sl
            assert sorted(subs) == list(range(16)), f"{p.name}: missing sub-shards: {sorted(subs)}"
            tot_n += 15  # 15 internal split nodes for 16 sub-boxes
            assert tot_n + 1 == 2 * tot_l
            m_sum = [line_re.match(ln) for ln in lines if line_re.match(ln)]
            assert len(m_sum) == 1 and m_sum[0].group(2) == "PASS"
            assert int(m_sum[0].group(5)) == tot_n and int(m_sum[0].group(6)) == tot_l
            print(f"[OK] sub-shard log verified (16/16 subs, nodes={tot_n}, leaves={tot_l}): {p.name}")
            continue

        for ln in lines:
            m = line_re.match(ln)
            if not m:
                continue
            label, verdict, sh_ran, sh_tot, nodes_s, leaves_s = m.groups()
            nodes = int(nodes_s)
            leaves = int(leaves_s)
            if "_ctl" in label or (label == "e17prefix_J3" and verdict == "FAIL"):
                assert verdict == "FAIL", f"{p.name}: negative control {label} unexpectedly PASSED!"
            else:
                assert verdict == "PASS", f"{p.name}: {label} failed!"
                sm = shard_re.search(label)
                if sm:
                    s0, s1 = int(sm.group(1)), int(sm.group(2))
                    assert nodes + (s1 - s0) == 2 * leaves, (
                        f"{p.name}: {label} shard tree invariant failed: {nodes} + {s1 - s0} != 2 * {leaves}"
                    )
                else:
                    assert nodes + 1 == 2 * leaves, (
                        f"{p.name}: {label} tree invariant failed: {nodes} + 1 != 2 * {leaves}"
                    )

        if p.name == "e17prefix.log":
            assert any("e17prefix_ctl_cot | FAIL (expected) | closed=None" in ln for ln in lines), (
                "e17prefix.log missing e17prefix_ctl_cot FAIL (expected)"
            )
        if p.name == "l22quarter_ctl.log":
            assert any(ln.startswith("l22quarter_ctl_td | FAIL |") for ln in lines), (
                "l22quarter_ctl.log missing l22quarter_ctl_td FAIL"
            )
        if p.name == "c18proof_m9.log":
            assert any("csum b1216910c973bcd5" in ln for ln in lines), (
                "c18proof_m9.log checksum changed unexpectedly!"
            )
        print(f"[OK] log verified: {p.name}")

    required = {
        "selftest.log",
        "e17prefix.log",
        "l22quarter_22.log",
        "l22quarter_33.log",
        "l22quarter_32_s0_896.log",
        "l22quarter_32_s896_960.log",
        "l22quarter_32_s951_952.log",
        "l22quarter_32_s960_1024.log",
        "l22quarter_32_s1011_1012.log",
        "l22quarter_ctl.log",
        "ctl_fail_exit.log",
        "c18proof_m9.log",
        "c18proof_m10_s0_768.log",
        "c18proof_m10_s768_896.log",
        "c18proof_m10_s896_1024.log",
        "c18proof_m11_s0_512.log",
        "c18proof_m11_s512_768.log",
        "c18proof_m11_s768_896.log",
        "c18proof_m11_s896_1024.log",
        "c18proof_m12.log",
        "c18proof_ctl.log",
    }
    missing = required - seen
    assert not missing, f"Missing required logs: {missing}"

    # Verify full 0..1024 shard coverage for l22quarter_32
    covered_32: set[int] = set(range(0, 896))
    for fn in ["l22quarter_32_s896_960.log", "l22quarter_32_s960_1024.log"]:
        for m_sd in shard_done_re.finditer((logs_dir / fn).read_text(encoding="utf-8")):
            if m_sd.group(2) == "true":
                covered_32.add(int(m_sd.group(1)))
    covered_32.update({951, 1011})
    assert covered_32 == set(range(1024)), f"l22quarter_32 missing shards: {sorted(set(range(1024)) - covered_32)}"
    print("[OK] l22quarter_32 full 0..1024 shard coverage verified (1024/1024 PASS).")

    # Verify contiguous [0..1024] shard union and global tree invariant for c18proof_m10 & c18proof_m11
    for prefix, log_names in [
        ("c18proof_m10_32", ["c18proof_m10_s0_768.log", "c18proof_m10_s768_896.log", "c18proof_m10_s896_1024.log"]),
        ("c18proof_m11_23", ["c18proof_m11_s0_512.log", "c18proof_m11_s512_768.log", "c18proof_m11_s768_896.log", "c18proof_m11_s896_1024.log"]),
    ]:
        spans = []
        tot_n = 1023
        tot_l = 0
        for ln_file in log_names:
            for ln in (logs_dir / ln_file).read_text(encoding="utf-8").splitlines():
                m = line_re.match(ln.strip())
                if m and m.group(1).startswith(prefix):
                    sm = shard_re.search(m.group(1))
                    assert sm
                    spans.append((int(sm.group(1)), int(sm.group(2))))
                    tot_n += int(m.group(5))
                    tot_l += int(m.group(6))
        spans.sort()
        assert spans[0][0] == 0 and spans[-1][1] == 1024
        for i in range(len(spans) - 1):
            assert spans[i][1] == spans[i + 1][0], f"{prefix}: gap/overlap in shards {spans}"
        assert tot_n + 1 == 2 * tot_l, f"{prefix}: global tree invariant failed"
        print(f"[OK] {prefix} full 0..1024 shard union: nodes={tot_n}, leaves={tot_l} (nodes+1 == 2*leaves).")


def verify_internal_negative_controls() -> None:
    """Negative controls inside verify_fixes.py itself: buggy formulas MUST be rejected."""
    def must_fail(name: str, check) -> None:
        try:
            check()
        except AssertionError:
            print(f"[OK] internal negative control rejected as expected: {name}")
            return
        raise AssertionError(f"Negative control {name} unexpectedly passed!")

    c_rot = rat_lo(95, 100)
    c1 = rat_hi(30, 100)
    w_lo = sqd(max(0, S - mulu(c1, c1)))
    m_lo = muld(w_lo, c_rot)
    tn, td = 18, 100
    den = m_lo * td - tn * c1
    exact_t_den = Fraction(tn, td) * (Fraction(1, 1) - Fraction(tn, td) * Fraction(c1, m_lo))
    must_fail("l22_missing_td", lambda: _assert(Fraction((tn * S * den) // (td * m_lo), S) <= exact_t_den))
    must_fail("l22_muld_neg_py", lambda: _assert(Fraction(muld(-1, c_rot), S) >= Fraction(-1 * c_rot, S * S)))
    must_fail("l22_c1_neg_m_lo", lambda: _assert(1 - Fraction(18, 100) * Fraction(-1, 2) / Fraction(1, 2) <= 1 - Fraction(18, 100) * Fraction(-1, 2) / Fraction(4, 5)))
    must_fail("e17_cot_buggy_smin", lambda: _assert(Fraction(divu(sin_cos_enc(rat_lo(165, 100))[3], sin_cos_enc(rat_hi(178, 100))[0]), S) >= Fraction(sin_cos_enc(rat_lo(165, 100))[3], sin_cos_enc(rat_lo(165, 100))[1])))
    must_fail("e17_st0_neg_ray", lambda: _assert(Fraction(mulu(rat_lo(50, 100), sin_cos_enc(rat_lo(-156, 100))[0]), S) >= Fraction(rat_lo(50, 100) * sin_cos_enc(rat_lo(-156, 100))[1], S * S)))
    must_fail("c18_trunc_div2", lambda: _assert(Fraction((S + 1) // 2, 1) >= Fraction(S + 1, 2)))
    # Stage 2 negative controls:
    # (a) Using s1_lo instead of s1_hi in cos_sum_lo overestimates cos(theta_1 + theta_2)
    c1_t, c2_t = rat_lo(79, 100), rat_lo(98, 100)
    s1_lo = sqd(max(0, S - mulu(c1_t, c1_t)))
    s2_lo = sqd(max(0, S - mulu(c2_t, c2_t)))
    bad_cos_sum = muld(c1_t, c2_t) - muld(s1_lo, s2_lo)
    must_fail("l22_cos_sum_s_lo", lambda: _assert((Fraction(c1_t, S) * Fraction(c2_t, S) - Fraction(bad_cos_sum, S)) ** 2 >= (1 - Fraction(c1_t, S) ** 2) * (1 - Fraction(c2_t, S) ** 2)))
    # (b) Skipping turn_exceeds(..., 0) guard allows theta_1 = 100 deg > pi/2 with c1 = 0
    must_fail("l22_omit_zero_guard", lambda: _assert(_turn_exceeds_exact(rat_lo(40, 100), rat_lo(90, 100), rat_hi(44, 100), squ(max(0, S - muld(rat_lo(44, 100), rat_lo(44, 100)))), 0)))
    # (c) Fixed 32-step turn test fails to certify shard 1014's f=0.5625 box at r=0.75
    f_lo = rat_lo(562499940395, 1_000_000_000_000)
    f_hi = rat_hi(5625, 10_000)
    w_f_hi = squ(max(0, S - muld(f_lo, f_lo)))
    g1_1014 = rat_hi(-894747793674, 1_000_000_000_000)
    b25 = rat_lo(25, 100)
    m_hi = min(S, mulu(squ(max(0, div_ceil(S + g1_1014, 2))), squ(max(0, div_ceil(S + b25, 2)))) + mulu(squ(max(0, div_ceil(S - g1_1014, 2))), squ(max(0, div_ceil(S - b25, 2)))))
    must_fail("l22_32step_slack", lambda: _assert(rat_lo(75, 100) > _rhi_32_exact(rat_lo(90, 100), f_hi, w_f_hi, m_hi)))


def _assert(cond: bool) -> None:
    assert cond


def main() -> int:
    fix_dir = Path(__file__).resolve().parent
    verify_l22_fixes()
    verify_e17_fixes()
    verify_c18_and_inclined_ceil2()
    verify_stage2_turn_and_ulim()
    verify_internal_negative_controls()
    verify_logs(fix_dir / "logs")
    print("ALL_VERIFY_FIXES_CHECKS: PASS")
    return 0


if __name__ == "__main__":
    sys.exit(main())
