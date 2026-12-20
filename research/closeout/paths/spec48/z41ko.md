# z41ko: the 4+8 azimuth theorem for .282 ≤ s ≤ .5 (octahedral kernel K and cube kernel O)

Status: SPECIFICATION (label P). Archive TARGETS only. Sources: `z41final.md` (table and ledger), `z41middle.md` §§"余切、长度和尺度" to "统一三分之二阈值下的长四加强" (the K/O definition), drivers `z41ko.py`, `z41kofine.py`, `z41collect.py`, `z41close` log, logs `z41ko.log`, `z41kofinek.log`, `z41kofineo.log`; kernels `z41K.py`/`z41O.py` (+ `z41K4/K5`, `z41O4/O5`, C kernels `z41K.c`..), `z41guard.py`; arms:1990-2020 (azimuth theorem "s ≥ .316/.300/.316/.282"). Machinery: `COMMON_tilted3d48.md` (all), `COMMON_meridian48.md` §4 (for the local return); the s ≥ .5 part is `z41MN.md`/`z41AJ.md`.

## 1. Claim
In the 4+8 setting with the selection rule (long: first u_i < 2/3 from i = 2: L_2, L_3 or L_4; short: first u_i < .8: S_2 or S_3), s = ½|v_L + v_S| satisfies s < the following bound (z41final.md; strict upper bounds):
| long \ short | S_2 | S_3 |
|---|---|---|
| L_2 | .316 | .300 |
| L_3 | .310 | .282 |
| L_4 | .282 | .282 |
In particular s² < .099856 < .10. (Overlap rule: if u_2^L ≥ 2/3, 2/3 ≤ u_3^L ≤ .74 and the short pole is S_2 then L_3 gives s < .316 as well: `z41extension.md`.) The proof is by a ladder of bands (thousandths of s) from .500 downward; for each of the six configurations and BOTH orderings of the two arms by A/r (12 ordered mode codes), every band down to the table value must be certified.

## 2. Domain and modes
Pole parameters (cot range B, normalised radius a_min): `COMMON_tilted3d48.md` §1 (S_3: B ∈ [−.100,1.334], .78; S_2: [0,1.334], .78; L_4: [−.5,.895], .80; L_3: [−.5,.895], .80; L_2: [.10,.895], .78). Ordered mode codes (digits = the code m of the "+" arm then the "−" arm, + = smaller A/r): 51, 50, 41, 40, 31, 30 (long first: L_2S_2, L_2S_3, L_3S_2, L_3S_3, L_4S_2, L_4S_3) and their swaps 15, 5, 14, 4, 13, 3 (short first). Per band [l,h] ⊂ [.282,.500] and mode, the 3-D box set is the Q ∈ [1.28,2.565], R ∈ [1,2.35] box family with B-cells, R-cells, arc/slab cells (COMMON_tilted3d48 §§1–5), certified by the tilted moment test (positive/negative moments, N_low > M_up STRICT, the archive score floor(D·N_low/M_up) with D = 10⁹ (K) or 1,024,000,000 (O) is only a reporting unit) or by the local return to the meridian test (COMMON_tilted3d48 §4).
Primary bands: K: [360,391], [391,436], [436,500]; O: [360,395], [395,440], [440,500]; fine refinements (z41kofine): [320,360], [300,320], [282,300]; closing: [316,320] for mode 51 at depth 4 (z41close). The coverage ledger requires, for every mode m ∈ {51,50,41,40,31,30} and its swap, contiguous bands from 500 downward and the lowest lower end ≤ ledger target: 51: 316, 50: 300, 41: 310, 40: 282, 31: 282, 30: 282 (in thousandths of s).
Refinement depth d ∈ 0..4 (n, w, b, r, g) schedules: see COMMON_tilted3d48 §5 (K: (7,85,90,74,2),(8,65,60,45,2),(9,50,45,33,3),(10,47,30,23,3),(11,35,25,18,4); O: (4,60,90,70,2),(5,45,53,43,2),(5,38,44,36,3),(6,33,34,25,3),(7,26,23,17,4)); base depth archive-used: 1 (2 for modes 51,41,50,40 in [360,..]) etc.; any valid cover is acceptable, depth and meshes are heuristics.

## 3. Strengthening of L_4 (.282 ≤ s)
With the uniform 2/3 threshold the fourth long pole needs the long four modes (31, 30 and swaps 13, 3) with the L_4 constants (κ 1.335, a_min .80, B ∈ [−.5,.895], predecessor floor 2/3; z41middle.md §"统一三分之二阈值下的长四加强"): they must reach s = .282, so that s² < .079524 < .08 (the starting point of `h42M`..`h42R`, z ≤ .08).

## 4. Expected output (archive TARGETS)
Run log line "pass kind mode l h depth moment_leaves infeasible projected ratio_floor time", for example (K) "pass K 51 360 391 4 60442 5980 30318 1000004322", "pass K 51 436 500 1 2840 521 170 1000014320", "pass K 41 360 391 2 24994 5122 5235 1000003122", "pass K 31 360 391 1 11345 3353 5 1000003728"; closing runs: "K 51 [316,320] depth 4: 306328, 9083, 212023, 1000000076" and "O 51 [316,320] depth 4: 306961, 22073, 166859, 1024000363". Totals over the first (primary) ledger, z41middle table: K 222,860 moment leaves / 37,739 infeasible / 45,655 meridian re-tested / min ratio 1.000003122; O 279,440 / 75,255 / 15,286 / 1.024001501. With the L_4 strengthening: K 410,693 / 72,601 / 84,045 / 1.000000058; O 552,044 / 127,588 / 71,884 / 1.024000055. Final ledger (z41final.md), standard domain: K 72 passing segments, 2,911,435 moment / 293,389 infeasible / 1,021,554 re-tested, min ratio 1.000000040; O 71 segments, 3,408,041 / 538,932 / 830,498, min 1.024000002; (extension rows: `z41extension.md`). The total number of accepted pass lines of the whole ledger is 159 (including extension).
Because s is parametrised through the closed band edge and the ratio floor is an integer floor of a quotient strictly above 1 (or above 1.024), a ratio of exactly 1 is NOT acceptable even if the floor printed is 1000000000: the certificate demands N_low > M_up exactly.
v1 CORRECTION: the v0 statement that O is accepted only when the ratio exceeds 1.024 is WRONG. D = 1,024,000,000 is a scale unit; both kernels accept iff N_low > M_up strictly (the driver asserts score ≥ D after that). A printed O minimum 1024000002 means ratio 1.000000002, and "1.024…" in the targets above should be read as printed score/D′ with D′ = 10⁹, i.e. divide by 1.024 to compare ratios (O min score 1,024,000,002/1,024,000,000 = 1.000000002).

## 5. Negative controls (v1, labelled)
Must FAIL: (M1) a cell with N_low = M_up exactly (tie) is rejected. (M2) a cell with p ≤ 0 or u ≤ 0 is rejected. (M3) coverage check: omit one of the two arm orderings (51 without 15) — the ledger check must fail (the coverage logic, not the moment test). (M4) lower ledger end above target (e.g. mode 40 stopping at 300 instead of 282) must be reported as incomplete.
Regression guards (not math-forced; strength-dependent): (R1) remove the first-pole/early-pole correction (ball factor 1) — L_3/L_4 bands expected to fail; (R2) extend mode 31 to s = .25 — expected to fail; (R3) require ratio > 1.03 — thin cells would need refinement.

## 6. Ambiguities (prover decides; see also COMMON_tilted3d48 §7)
1. (Resolved in v1) The ν/ε recipes, arc/slab lists, R/B grids and depth schedules are recorded in COMMON_tilted3d48 §§2, 5. They are deterministic archive heuristics, not forced: any cover meeting the validity conditions of COMMON_tilted3d48 §2 is acceptable; the band ladder and ledger targets are the only fixed parts.
2. Kernel variants K2/K3, O2/O3 and the "last" versions (K4/K5, O4/O5) differ in refinement abilities (extra B-bisections, Q-bisections, last-displacement slabs); the proof needs only that every accepted cell is certified by a sound test.
3. The ladder's top is s = .5 (closed by z41MN/z41AJ for large s; the bands are the exact closed sets [l,h] and tile contiguously).
4. Replay: the archive's 159 pass rows are re-run with the (K,O) kernel variants matched to the row; the prover's own cover need not coincide.
5. Counts per mode from the logs are not totals of a canonical cover; totals quoted above come from the z41middle/z41final tables.
