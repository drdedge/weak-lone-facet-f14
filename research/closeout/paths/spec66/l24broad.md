# l24broad: two independent second cotangents up to 1.20, s ∈ [.24,.708]

Common machinery: `COMMON_3d_moment.md`. Archive: `tmp/l24broad.md` (4fade5620623), drivers `tmp/l24broad.py` (+ kernel of l23split), independent `tmp/l24second.py`; logs `tmp/l24broad.log`, `tmp/l24remainder.log`, `tmp/l24broad.txt` (band summary, 0cb5f42ec710), `tmp/l24allsec.log` (cd452aefef71), `tmp/l26primary.log` (8d143665f1dc, a fresh continuous re-run reproducing all 24 bands).

## Claim (one sentence)
No hypothetical body with .10 ≤ B_+, B_− ≤ 1.20 (independent) and s = ½|v_++v_−| ≥ .24 (s ≤ .708 by l22right) has volume centroid 0 (tmp/l24broad.md:3-7). The part B_± ≤ 1 is exactly `l23split`; l24broad adds the L-shaped region where at least one cotangent exceeds 1 (both orderings), tmp/l24broad.md:9.

## Where it is used
S66u (box runs); R10 table row "l24broad"; tmp/a27full.md:38 (Step 1, both cotangents ≤ 1.2); inside `l26region` (which adds [1.2,1.4]² and mixed rectangles). Lower cotangent .10 is automatic by c22low (d_2 > .10), tmp/l24broad.md:7.

## Parameter domain (closed)
| variable | range | notes |
|---|---|---|
| s | [.24, .708] | as l23split |
| (B_+,B_−) | [.1,1]×[1,1.2] ∪ [1,1.2]×[.1,1.2] (first run); [.1,1]×[1,1.2], [1,1.2]×[.1,1], [1,1.2]² (second run) | "+" = arm minimising A/r; BOTH orders occur because the + arm is not fixed by B |
| Q | [1.5, 2.2] | first run bands [1.5,1.81], [1.81,1.91], [1.91,2.2]; second run [1.5,1.81], [1.81,1.93], [1.93,2.2] |
| R | [1, 1.5] | |
| ρ_max | 5/4 | H(B_σ) ≤ Q k_σ ≤ (5/4) H(B_σ) (e23bound, R10); also ≥ one arm with Q k ≤ 1.2 H (c17baseline) |
| ranges asserted | on [.1,1.2]: min H > 1.5396, max H attained at an endpoint; (6/5)·max H < 2.2 and (5/4)·max H < 1.5·1.5396, so 1.5 ≤ Q ≤ 2.2, 1 ≤ R ≤ 1.5 | tmp/l24broad.py:132-135 |

Infeasible box test: Q_lo (strengthened by H(B_+), H(B_−)/R_hi, band lower) > band upper, or R_lo·Q_lo > 1.25·up H(B_−): "for a box with R ≥ R_0, a verified lower bound Q_0 and H(B_−) ≤ H_1, Q_0 R_0 > 1.25 H_1 rules the box out" (tmp/l24broad.md:18).

## Functions and test
Identical to l23split ("use the displacement slab proof verbatim after these domain changes", tmp/l24broad.md:20) with two changes: (i) A_i ≤ √(1+1.2²) < 1.57 replaces √2 in the harmless support clamp; (ii) the slope ν is chosen per box, down to ≈ .46 for large cotangents (same ν for both moments); u = 1 − ν(B_++B_−)/2 > 0, M_up by endpoint rule. Strict N_low > M_up. Fourth and earlier poles: no new restriction. Fifth azimuth and a sixth-displacement slab fixed per arm.

## Subdivision (archive)
Same stack scheme as COMMON §7. First run: B-grid spacing in thousandths over [100,1200]: step max(50,b) on [100,800], max(25,b) on [850,1000), b on [1000,1200], where b is the per-band entry below; up to 8 equal slabs per arm. Per-band specs (s_lo,s_hi,n,width,b,slabs) for Q-band 1.5: (240,242,15,18,10,8), (242,246,14,20,15,8), (246,252,13,22,20,7), (252,267,12,24,20,6), (267,300,12,26,25,5), (300,350,10,30,40,4), (350,480,9,42,50,2), (480,708,8,54,100,1); for 1.81: (240,242,15,18,10,8), (242,246,13,24,20,6), (246,252,12,25,25,6), (252,267,12,29,25,4), (267,300,11,32,40,4), (300,350,10,36,50,2), (350,480,9,42,50,2), (480,708,8,54,100,1); band 1.91 reduces n ≤ 12, slabs ≤ 4, width ≥ 24 (tmp/l24broad.py:111-155). R-knots: 1000,1004,1009,1015,1022,1031,1042,1055,1070,1090,1110,1140,1180,1210,1250,1300,1350,1400,1450,1500 (coarser every 2nd/3rd/4th in wide-s bands). Second run: cube mesh n = 5-6, up to nine unequal slabs per arm, B-grid spacing 13…100, three rectangles handled separately (tmp/l24second.py:85-111).

## Expected outcome (check values)
First computation (scale 10⁹; 24 bands): 5,753,519 boxes with strict moment separation, 15,576 excluded directly, least ⌊10⁹N_low/M_up⌋ = 1,000,000,025 (tmp/l24broad.md:29; l26primary.log last line `bands 24 moment boxes 5753519 infeasible 15576 least floor(1e9 N/M) 1000000025`). Band summary (tmp/l24broad.txt, columns Q-lower, s-lower, least floor, moment boxes, infeasible):

| Q lower (x1000) | s lower (x1000) | least floor(1e9 N/M) | moment boxes | infeasible |
|---|---|---:|---:|---:|
| 1500 | 240 | 1000000042 | 2161558 | 3049 |
| 1500 | 242 | 1000000040 | 1507154 | 3010 |
| 1500 | 246 | 1000000025 | 963388 | 3094 |
| 1500 | 252 | 1000000025 | 569122 | 1798 |
| 1500 | 267 | 1000000598 | 187383 | 1039 |
| 1500 | 300 | 1000000665 | 21139 | 282 |
| 1500 | 350 | 1000001636 | 5401 | 80 |
| 1500 | 480 | 1000177967 | 255 | 12 |
| 1810 | 240 | 1000000362 | 104139 | 491 |
| 1810 | 242 | 1000000062 | 74358 | 488 |
| 1810 | 246 | 1000000423 | 72858 | 645 |
| 1810 | 252 | 1000000537 | 26284 | 233 |
| 1810 | 267 | 1000009077 | 9831 | 113 |
| 1810 | 300 | 1000001766 | 2120 | 62 |
| 1810 | 350 | 1000100597 | 460 | 20 |
| 1810 | 480 | 1004770922 | 39 | 4 |
| 1910 | 240 | 1000004831 | 16509 | 319 |
| 1910 | 242 | 1000000189 | 12884 | 301 |
| 1910 | 246 | 1000008228 | 10821 | 281 |
| 1910 | 252 | 1000002078 | 5043 | 144 |
| 1910 | 267 | 1000008137 | 2120 | 61 |
| 1910 | 300 | 1000451110 | 503 | 32 |
| 1910 | 350 | 1001937401 | 131 | 13 |
| 1910 | 480 | 1002419901 | 19 | 5 |
| total (24 bands) | | | 5753519 | 15576 |


Independent computation (scale 1,024,000,000): 22 bands, 3,786,908 boxes, 12,270 directly infeasible, least 1,024,000,002 (tmp/l24broad.md:31; l24allsec.log):

| Q lower (x1000) | s lower (x1000) | least floor(1.024e9 N/M) | moment boxes | infeasible |
|---|---|---:|---:|---:|
| 1500 | 240 | 1024000013 | 1697061 | 3498 |
| 1500 | 243 | 1024000009 | 973162 | 2699 |
| 1500 | 247 | 1024000055 | 606066 | 1951 |
| 1500 | 253 | 1024000002 | 276735 | 1284 |
| 1500 | 266 | 1024000034 | 78776 | 772 |
| 1500 | 292 | 1024000220 | 17858 | 321 |
| 1500 | 340 | 1024017838 | 2990 | 61 |
| 1500 | 440 | 1025300141 | 632 | 15 |
| 1810 | 240 | 1024000013 | 64486 | 292 |
| 1810 | 245 | 1024004811 | 30443 | 199 |
| 1810 | 252 | 1024001365 | 17524 | 188 |
| 1810 | 266 | 1024008988 | 5916 | 130 |
| 1810 | 292 | 1024004650 | 1886 | 64 |
| 1810 | 340 | 1024352394 | 439 | 23 |
| 1810 | 440 | 1024278474 | 136 | 11 |
| 1930 | 240 | 1024001377 | 5266 | 227 |
| 1930 | 245 | 1024013449 | 2906 | 171 |
| 1930 | 252 | 1024003354 | 2501 | 167 |
| 1930 | 266 | 1024053414 | 1294 | 103 |
| 1930 | 292 | 1024051605 | 614 | 55 |
| 1930 | 340 | 1024307475 | 189 | 22 |
| 1930 | 440 | 1027125666 | 28 | 17 |
| total (22 bands) | | | 3786908 | 12270 |


(The archive's `l24broad.log` contains three completed bands and a superseded partial fourth band; `l24remainder.log` has the completed replacement and the remaining 20 bands; the "revised program" uses the finer length grid on the replacement band: tmp/l24broad.md:29. Counts in the md refer to the union.)

## Citations
tmp/l24broad.md:3-20 (claim, domain), :22-31 (reproduction, counts); tmp/l24broad.py:15-109, :111-156; tmp/l24second.py:85-120; tmp/l23split.md (slab proof); tmp/e23bound.md:8-12 (5/4); tmp/c22low.md:6-9.

## Ambiguities
1. "Cover the remaining cotangent domain by [.1,1]×[1,1.2] and [1,1.2]×[.1,1.2]" overlaps on [1,1]×… only along edges (closed cover, fine); B_+ = B_− = 1 appears in both rectangles.
2. Dependency on e23bound (ρ_max = 5/4) for B > 1: A-labelled input of lf66c R10.3 (mode 2 still sampled only).
3. First-run Q-bands (1.81, 1.91) vs second (1.81, 1.93) — only organisational; the new prover may choose its own as long as they cover [1.5,2.2].
4. The text says s-bands are listed in thousandths ("1000 Q_mill + s_mill" band index) but the 24 completed band keys in l24broad.txt use s-lower values 240, 242, 246, 252, 267, 300, 350, 480 (Q-lower 1500/1810/1910).
5. R knots are not given in the text (only in the driver); free.

## Negative controls
As in l23split: (1) ν with u ≤ 0; (2) R_hi instead of R_lo for the − arm radius multiplier; (3) enlarge ρ_max to 1.6 or R up to 1.9 (the claim for such larger ranges is not asserted by the archive; expected failure, unverified); (4) cap the cotangent at 1.4 instead of 1.2 with the l24broad machinery (no fourth-component slab): expected failure, which is why l26region introduces the fourth-pole slab (tmp/l26region.md:22-28).
