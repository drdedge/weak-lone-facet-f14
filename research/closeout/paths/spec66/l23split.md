# l23split: slab on the last displacement, B_± ∈ [0,1], s ∈ [.24,.708]

Common machinery: `COMMON_3d_moment.md` (read it first). Archive: `tmp/l23split.md` (statement, formulas), `tmp/l23fan.md` (formulas it reuses), drivers `tmp/l23split.py`, `tmp/l23wide.py` (independent replay), logs `tmp/l23split.log`, `tmp/l23wide.log`. SHA-256 prefixes: l23split.md 5eaa05e1204f, l23fan.md 5ec146bbbc48, l23split.log b17e9ec51796.

## Claim (one sentence)
No hypothetical body (COMMON §0) with both second cotangents B_+, B_− ∈ [0,1] independently, k_+ = 1 ≤ k_− = R, and s = ½|v_++v_−| ∈ [.24, .708] has volume centroid 0; together with `l22right` (s < 1/√2 < .708) this gives s < .24, i.e. v_+·v_− < −.8848 (tmp/l23split.md:3-7).

## Where it is used
* R10 item "l23split" of tree T7719 (lf66b README rows "l23split, l24broad, l26region"); ledger S66u (box runs), S66n (Q/R ranges).
* tmp/a27full.md:38 (Step 1: "若两余切至多为 1，应用末步分区" for s ≥ .24, both B ≤ 1); src:article/synarms.tex:119-120.
* Not used for B_σ > 1 (that is l24broad / l26region).

## Parameter domain (closed)
| variable | range | notes |
|---|---|---|
| s | [.24, .708] | closed at both ends; .708² = .501264 > 1/2 is asserted (tmp/l23split.py:126) |
| B_+, B_− | [0,1] × [0,1], independent | labels: "+" is the arm minimising A/r; every ordered pair (B_+,B_−) in the square is covered, no symmetry reduction |
| Q | [1.5, 2.4], split at 1.78 (first run) / 1.76 (replay) | 1.5 < 1.5396 = min H; 2.4 = 1.2·max H(B) (H ≤ 2) |
| R | [1, 1.86] | 1.86 ≥ 2·1.4251/1.5396 = 1.8513 (asserted: 2·(14251/10⁴) < 1.86·1.5396) |
| ρ_max | 1.4251 | Q k_σ ≤ 1.4251·H(B_σ) (both arms) (tmp/l23split.md:15-19) |
| other | arc of fifth azimuth (C,S) and slab a ≤ h·w ≤ b per arm; all other polar/azimuthal angles free; NO length hypothesis | |

Feasibility (COMMON §1): H(B_+) ≤ Q ≤ 1.4251 H(B_+), H(B_−) ≤ QR ≤ 1.4251 H(B_−) and, outer, Q ≥ 1.5, Q ≤ 2.4, 1 ≤ R ≤ 1.86. Infeasible boxes: Q_lo := max(low H over B_+ interval, low H over B_− interval / R_hi, Q-band lower) > Q-band upper, or R_lo·Q_lo > 1.4251·up H(B_−) (tmp/l23split.md:20, py:76). H lower bound over a B-interval: the min of H (8/(3√3) > 1.5396) if 1/√3 lies inside, else the smaller endpoint value; upper: max endpoint value (+ rounding).

## Functions
* H(B) = 2(1+B²)/(√(1+B²)+B).
* M_up (COMMON §2): M ≤ (u/Q + ν(1+R)/2)⁴ / (12 c s u ν²), u = 1 − ν(B_++B_−)/2 > 0. Use Q_lo, R_hi, min(cs) over the s-band (endpoints), max over the two ends of the u-interval.
* Supports (COMMON §4-5): root/first poles Q_hi(x+Z)/2; poles 2-4: A Z F_3((Bx+V)/(AZ)); poles 5/6 with azimuth arc and slab: relaxation L of COMMON §5 (formulas tmp/l23split.md:45-62), slab bound J(P) in the dual form with rational μ (py:41-43) or by clamping.
* T = x + ν s z. N_low via the inner-tetrahedra fan, COMMON §3.

## Inequality to certify on each box × cell
N_low > M_up STRICTLY (integers after outward rounding; ties NOT allowed, not even N_low = M_up). Rounding per COMMON §6.

## Subdivision / bookkeeping (archive)
Outer loops: Q-band (2) × s-band (7) × R-interval (list below); inner stack as in COMMON §7. Bands (s_lo,s_hi in thousandths; n = octahedron radius; width = azimuth zone width; Bstep = integer B-grid spacing in thousandths over [0,1000]; slabs = number of equal slab parts):

| s-band | n | width | B step | slabs | R-knots (thousandths) |
|---|---|---|---|---|---|
| [240,245] | 13 | 24 | 20 | 4 | R1 |
| [245,252] | 12 | 30 | 25 | 4 | R1 |
| [252,268] | 12 | 30 | 25 | 4 | R1 |
| [268,300] | 11 | 34 | 40 | 4 | R2 |
| [300,350] | 10 | 35 | 40 | 2 | R2 |
| [350,480] | 9 | 45 | 50 | 2 | R3 |
| [480,708] | 8 | 65 | 125 | 1 | 1000,1150,1320,1500,1680,1860 |

R1 = 1000,1010,1022,1036,1054,1078,1108,1148,1180,1220,1260,1310,1360,1410,1460,1510,1560,1600,1640,1680,1720,1760,1800,1830,1860; R2 = R1[:17:2] + R1[17:]; R3 = 1000,1060,1130,1210,1310,1420,1540,1680,1860 (tmp/l23split.py:127-137). ν is chosen per box from a table (≈ .47–.60) depending on the B-sum and R (py:34-38).

Independent replay (`l23wide`): cube mesh n = 5…7, Q split 1.76, s-bands [240,244],[244,251],[251,266],[266,292],[292,340],[340,440],[440,708], slab lists {−1,−.5,0,1} or {−1,0,1} or {−1,1}, ν ∈ {.47,.50,.53,.555,.585,.61}, same R range and 1.4251 test (tmp/l23wide.py:120-133).

## Expected outcome (check values)
First computation (octahedral, ν ≈ .46–.60, scale 10⁹): 947,764 boxes accepted with strict moment separation, 15,720 ruled out before the moment test, least ⌊10⁹ N_low/M_up⌋ = 1,000,000,004 (tmp/l23split.md:73; log last line `moment boxes 947764 infeasible 15720 least floor(1e9 N/M) 1000000004`).

| Q-band (x1000) | s-band (x1000) | boxes accepted | infeasible | least floor(1e9 N/M) |
|---|---|---:|---:|---:|
| [1500,1780] | [240,245] | 438876 | 5714 | 1000000020 |
| [1500,1780] | [245,252] | 253147 | 3514 | 1000000004 |
| [1500,1780] | [252,268] | 140020 | 2548 | 1000000300 |
| [1500,1780] | [268,300] | 56938 | 1972 | 1000000276 |
| [1500,1780] | [300,350] | 7150 | 574 | 1000008924 |
| [1500,1780] | [350,480] | 2065 | 98 | 1000011066 |
| [1500,1780] | [480,708] | 241 | 13 | 1000019114 |
| [1780,2400] | [240,245] | 20917 | 441 | 1000002435 |
| [1780,2400] | [245,252] | 14817 | 347 | 1000001389 |
| [1780,2400] | [252,268] | 9331 | 272 | 1000008845 |
| [1780,2400] | [268,300] | 3352 | 165 | 1000004128 |
| [1780,2400] | [300,350] | 635 | 44 | 1000015830 |
| [1780,2400] | [350,480] | 233 | 16 | 1000104976 |
| [1780,2400] | [480,708] | 42 | 2 | 1002593227 |
| total | | 947764 | 15720 | 1000000004 |


Independent replay (cube, scale 1,024,000,000): 991,838 accepted, 30,856 infeasible, least 1,024,000,054 (tmp/l23split.md:75; l23wide.log last line).

| Q-band (x1000) | s-band (x1000) | boxes accepted | infeasible | least floor(1.024e9 N/M) |
|---|---|---:|---:|---:|
| [1500,1760] | [240,244] | 497293 | 10651 | 1024000108 |
| [1500,1760] | [244,251] | 244333 | 8221 | 1024000054 |
| [1500,1760] | [251,266] | 123565 | 6028 | 1024000491 |
| [1500,1760] | [266,292] | 36747 | 2365 | 1024002839 |
| [1500,1760] | [292,340] | 10605 | 948 | 1024002301 |
| [1500,1760] | [340,440] | 3100 | 256 | 1024049731 |
| [1500,1760] | [440,708] | 745 | 52 | 1024291736 |
| [1760,2400] | [240,244] | 32291 | 877 | 1024000631 |
| [1760,2400] | [244,251] | 22653 | 667 | 1024002162 |
| [1760,2400] | [251,266] | 14081 | 463 | 1024009487 |
| [1760,2400] | [266,292] | 4151 | 195 | 1024047959 |
| [1760,2400] | [292,340] | 1680 | 92 | 1024062442 |
| [1760,2400] | [340,440] | 457 | 31 | 1024058091 |
| [1760,2400] | [440,708] | 137 | 10 | 1024461170 |
| total | | 991838 | 30856 | 1024000054 |


Reading of the logs: per (rl,rh) line columns are `s_lo s_hi n width rl rh count leaves miss ratio seconds`; `count` = moment tests run, `leaves` = accepted, `miss` must be 0.

## Citations
tmp/l23split.md:3-7 (claim), :13-20 (domain, Q/R ranges), :22-27 (M), :29-62 (azimuth, slab, support relaxation), :64-66 (coverage), :68-75 (drivers, counts); tmp/l23fan.md:20-30, 32-67, 69-77, 79-88; tmp/l23split.py:34-81 (M, infeasibility), :122-150 (domain asserts, bands); src:article/synarms.tex:119-120.

## Ambiguities / not determinable from the text
1. The Q ≤ 2.4 upper bound is 1.2·max H (from c17baseline "≥ 1 arm with Q k ≤ 1.2 H"); the per-box use of that constraint is not made, only the global bound. Sound either way.
2. "Split Q at 1.78 in the first computation and 1.76 in the second" — the text says to use the upper bound of Q for the first-pole support; whether Q_hi = band top (2.4 for the upper band) is used even when a box forces smaller Q is not stated; the code uses the band top (sound, weaker).
3. R-interval boundaries: boxes are tested per [rl,rh] with rl in N (minus-arm radius) and rh in M; a box with R exactly at a knot belongs to both neighbours (closed cover).
4. The slab bound J: text gives both the clamp formula and the dual formula; both sound.
5. Mesh/azimuth zone construction (zone widths non-uniform, concentrated in C ∈ [−.8,.27]) is not given in the text; free for a new prover.
6. Whether B = 0 exactly is allowed (B_σ ∈ [0,1] is closed in the text; c22low gives d_2 > .1 so B_σ > 1/√99 ≈ .1005 in reality; covering [0,1] is harmless).
7. Inputs: ρ_max = 1.4251 relies on e17prefix (R10), r ≤ (1+B/A)/2 on comparisons; s ≤ .708 relies on l22right (R10).

## Negative controls (the prover must FAIL; status = expectation, unverified unless stated)
1. ν chosen so that u ≤ 0 on a box with B_++B_− = 2 (ν = 1.2): must reject (u>0 required).
2. Flip the ρ-radius multiplier for the − arm (use R_hi instead of R_lo) — unsound; with exact-arithmetic reference computation of N_low on a few boxes this changes N_low upward; the prover's own unit test should detect via an independent brute-force quadrature of the tetrahedra on a toy body.
3. Drop the shared azimuth/slab (treat ψ, C,S, h free per ray, i.e. only 2L(0) → L(Z) bounds): the broad domain B ∈ [0,1], R ≤ 1.86 should NOT close (this is the reason for the slab, tmp/l23fan.md:12 restricts B ∈ [1/2,4/5], R ≤ 1.20). Expected to fail at moderate s; not verified.
4. Widen ρ_max from 1.4251 to 2.0 (hypothesis no longer true): expected failure by minimal width / node budget; not verified.
5. Shrink the s-band lower end to .20: expected failure near the lower end (not verified).
6. Replace "> " by "≥" in the acceptance: must not change results except where equality occurs; a leaf with N_low = M_up must be rejected (strictness test with an artificially scaled M).
