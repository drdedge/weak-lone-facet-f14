# z41MN: large-azimuth cover for the fourth long pole (γ ≥ −1/2, i.e. s ≥ 1/2)

Status: SPECIFICATION (label P). Archive TARGETS only. Sources: `z41middle.md` §"大方位衔接" (the table), drivers `z41MN.py` + `z41MN.log`, kernels `z41M.c`/`z41N.c` (read as text; M = circle meridian + cube volume, N = square meridian + octahedron volume); arms:1944-1966 and the azimuth theorem arms:1990-2020. Machinery: `COMMON_meridian48.md` (all, including §4 volume test). This item replaces, for the pole L_4, the earlier z41wide cover (run I/J of `z41AJ.md`) whose proof used u_3^L ≥ .8: the new L_4 selection only has u_2^L, u_3^L ≥ 2/3.

## 1. Claim
For the selection rule (long: first u_i < 2/3 for i ≥ 2; short: first u_i < .8) with long pole L_4 and short pole S_2 or S_3, the azimuth satisfies s = ½|v_L + v_S| < 1/2, i.e. γ = v_L·v_S < −1/2. (Together with the earlier z41wide results for L_2 and L_3 this gives s < .5 in all six configurations; the range .36 ≤ s ≤ .5 for all configurations is `z41ko.md`.)

## 2. Boxes (closed; 5-D (u_L, a_L, u_S, a_S, γ))
* Long L_4 (pole code 7 in the circle kernel, order G_5 for later poles; square-kernel code 4): u_L ∈ [−1, .666667], a_L ∈ [.80, 1]; predecessor cosine floor 2/3; predecessor-correction cotangent lower bound B = .8944 (< 2/√5; the ball-factor check "5·.8944² < 4" is why .8944 is used); predecessor ball diameter factor κ = 1.335; cut .666666; circle-kernel constants .745357 etc. as in `h42radius.md` §3.
* Short S_2: u_S ∈ [0, .8], a_S ∈ [.78, 1]. Short S_3: u_S ∈ [−1, .8], a_S ∈ [.78, 1], predecessor floor .8 (kernel selection digit 4 = S_2, 3 = S_3 in the circle code; 3 = S_3, 2 = S_2 in the square kernel's own numbering).
* γ ∈ [−.5, 1]. Axial points have arbitrary azimuth.

## 3. Tests
Exactly those of `COMMON_meridian48.md`: pre-integral tests (axial test 3 r G_{9−i}(−u) < 1; turn rule), fan section test with tilts, opposite cut, first-pole and predecessor corrections, the cube (circle kernel) or octahedron (square kernel) volume first-moment test with N1_low·Δ_low > 81, Δ ≥ .02 on the volume branch. Step 100 (1e-4), node limit 1,100,000, box-tree weights (4,5,4,5,2). All comparisons strict, outward rounding, nodes + 1 = 2·(leaves).
The assertion list of the driver (re-derive): 5·894400² < 4·10¹² (so .8944 < 2/√5), 3·666667 ≥ 2·10⁶, 2236068² > 5·10¹².

## 4. Expected output (archive TARGETS; entries: nodes, non-integral leaves, integral leaves, volume leaves, min section gap in 10⁻⁶)
| (long, short) | circle + cube | square + octahedron |
|---|---|---|
| 4, S_2 | 11991, 580, 5416, 2029, 7035 | 17469, 886, 7849, 4365, 366 |
| 4, S_3 | 12761, 1397, 4984, 1605, 3922 | 17787, 1866, 7028, 3454, 3625 |
Identity: nodes + 1 = 2·(non-integral + integral) (e.g. 11991 + 1 = 2·(580 + 5416)); the volume leaves are a subset of the integral leaves (the driver asserts that the integral count equals the sum of its per-branch counters).

## 5. Negative controls (v1, labelled)
Must FAIL (arithmetic): (M1) B_pre = .8945: the driver assertion 5·B² < 4 must fire (894500²·5 > 4·10¹²). (M2) cut .8 / B_pre 1.333333 on this floor-2/3 box: the witness (predecessor cos .7, r_pre = 1, u = .5, r = .95) must NOT be excluded; an implementation using .8 constants would wrongly exclude it (COMMON_meridian48 §3.1). (M3) κ = 1.33 (< (3/2)G_3(2/3) = 1.3313): the ball bound must be refused by the rational certificate. (M4) tie leaf N_low = 8M_up.
Regression guards: u_L up to .8 with κ 1.335 (assertion on the floor); γ ∈ [−.8,1] (the stronger L_4 range needs z41L, see z41AJ).

## 6. Ambiguities
1. Short digit conventions in the log header ("cap 7 4 1" = circle kernel, long code 7, short code 4 = S_2): decode as above.
2. Whether the volume leaves belong in the integral count (yes by the driver's identity).
3. The role of "z41L" (γ ∈ [−.84,−.5], L_4) is in `z41AJ.md` (run I/J + L).
