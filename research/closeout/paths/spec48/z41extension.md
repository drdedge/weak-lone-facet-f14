# z41extension: .316 ≤ s ≤ .5 for 2/3 ≤ u_3^L < .74 (L_3 with S_2)

Status: SPECIFICATION (label P). Archive TARGETS only. Sources: `z41final.md` (overlap rule, extension rows), `z41extension.py`, `z41extension.log`, `z41guard.py` (extended to cotangent 1.101), kernels `z41K5.py`/`z41O5.py`, driver `z41ko.py`; arms:2021-2031 (Returning to L_3, box [.894,1.101]×[0,1.334]). Machinery: `COMMON_tilted3d48.md`; `z41ko.md` for modes/bands.

## 1. Claim
If u_2^L ≥ 2/3, 2/3 ≤ u_3^L ≤ .74 and the short pole is S_2 (h42bridge reduces to this: `h42bridge.md`), then selecting the pole L_3 gives s < .316. Because u_3^L ∈ [2/3,.74], the cotangent of L_3 is B_3^L ∈ (.894,1.101) (arccot of cos: u/√(1−u²) at u = 2/3 gives 2/√5 = .8944 > .894; at u = .74 gives 1.1001 < 1.101) and a_3^L > .80 (`h42radius.md`). For s ≥ .5 the large-azimuth theorem already includes the domain (`z41AJ.md`/`z41MN.md` cover L_3/S_2 with u_3^L ≥ ...: the z41wide L_3 box covers u ∈ [−1,.8]). The new table tiles .316 ≤ s ≤ .5.

## 2. Domain
Cotangent boxes (thousandths): L_3 B ∈ [.894, 1.101], S_2 B ∈ [0, 1.334]; both orderings of the two arms by A/r (codes 41: L_3 first, domain (894,1101,0,1334); and 14: S_2 first, domain (0,1334,894,1101)). a_min = .80 (L_3), .78 (S_2); Q ∈ [1.28,2.565], R ∈ [1,2.35]; all other parameters, support formulas and moment tests as `COMMON_tilted3d48.md` with the "last" kernels (K5/O5: Q-bisection up to 4 levels and extra B,R subdivision up to 8 levels on a fixed pair of angle/last-displacement cells). B-knots for the grid: cuts at integer thousandths in the box, step n, plus the top end (no point of the box is left uncut).
Segment ladder per ordering and kernel, with the minimum refinement depth to start from: [406,500] depth ≥ 0; [352,406] depth ≥ 1; [330,352] depth ≥ 1; [316,330] depth ≥ 2 (depth up to 4); segments abut: each upper end equals the previous lower end, starting at 500 and ending at 316 (the bound claimed).

## 3. Expected output (archive TARGETS; "pass kind mode l h depth moment leaves, infeasible, re-tested, ratio floor")
K, mode 14 (S_2 first): [406,500] d0: 114, 11, 0, 1000648928; [352,406] d1: 425, 18, 0, 1000004679; [330,352] d1: 757, 28, 0, 1000184452; [316,330] d2: 3471, 37, 0, 1000044648.
K, mode 41: [406,500] d0: 5468, 815, 2002, 1000014585; [352,406] d1: 10798, 2325, 6594, 1000010483; [330,352] d1: 15589, 2631, 10172, 1000002452; [316,330] d2: 41988, 3104, 23519, 1000000817.
O, mode 14: [406,500] d0: 73, 12, 0, 1024056177; [352,406] d1: 349, 16, 0, 1024508758; [330,352] d1: 605, 16, 0, 1024008917; [316,330] d2: 1063, 18, 0, 1024048756.
O, mode 41: [406,500] d0: 10408, 2015, 1312, 1024002628; [352,406] d1: 34921, 5479, 9097, 1024028705; [330,352] d1: 48001, 7228, 16235, 1024000911; [316,330] d2: 81444, 10077, 31240, 1024007261.
Totals (z41final.md): K 8 segments, 78,610 moment / 8,969 infeasible / 42,287 re-tested, min ratio 1000000817/10⁹; O 8 segments, 176,864 / 24,861 / 57,884, min 1024000911/1024000000. (Counts are of the archive's mesh; the tiling is the requirement.)
Guard (z41guard log lines "mode lo hi ok"): the cotangent end 1101 for code 4 (L_3) and 895 for codes 3, 5 are certified by rational enclosures of H_i at all thousandths (COMMON_tilted3d48 §6).

## 4. Negative controls
Labels (v1): (a) regression guard, (b) regression guard, (c) must-FAIL coverage check (a ledger logic test). (a) Shrink the lower end from 316 to 300 for the S_2/L_3 ordering: expect failure at the lowest segment. (b) Replace the domain by the full L_3 range [−.5,.895] ∪ ...: the domain table is the point (`z41ko.md`). (c) Test only one ordering (41 without 14): coverage check fails.

## 5. Ambiguities
0. (v1) Acceptance is ratio > 1 strictly for both kernels; the O score unit 1,024,000,000 is not a threshold (see z41ko §4). Bands, modes, depth escalation and the local return are as COMMON_tilted3d48 §5.
1. The depths per segment are heuristics ("depth ≥ 1/2" is only the starting depth in the archive loop).
2. Whether the archive extension replaces or supplements the s ∈ [.316,.5] rows of z41ko for the L_3/S_2 pair: it supplements (additional tiling with the larger cotangent window, same ledger target 316).
3. The ledger target for the L_3/S_2 pair in the main ladder is .310, while this extension only proves .316 for the overlap domain; the final theorem uses .310 for u_3^L < 2/3 and .316 for 2/3 ≤ u_3^L < .74.
