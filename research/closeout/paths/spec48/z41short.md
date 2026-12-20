# z41short: angular limit of the third short pole (u_3^S < .8)

Status: SPECIFICATION v1 (label P). Archive TARGETS only. Sources: `z41short.md`, kernels `z41E.py` (angle) and `z41F.py` (circle), logs `z41E.log`, `z41F.log`; arms:1882-1905. Read with `z41prefix.md` (shared mechanism, lists, heading function, depth rules).

## 1. Claim
In the 4+8 tree the third pole of the short arm satisfies u_3^S < .8. Negation: u_3^S ≥ .8, i.e. angle b ≤ arccos(.8) (cos b = 4/5, sin b = 3/5).

## 2. Mechanism (v1: recovered from z41E/z41F)
* Support of the short arm toward a direction at angle ψ from the first short pole: max( G_3(cosψ), G_3(cos b)·G_2(cos(ψ − b)) ), where G_j are the usual functions (G_3(cos b) = G_3(.8) ≤ 1.17·.8; G_2(w) = (1+w)/2). The second term applies when S_3 sits at angle b ≤ arccos .8 from S_2.
* Angle kernel E: b = .644 (q = 6440 in 1e-4 units), assertions π·D > |t| + (5/3)q, cos(.644) < .8, and it calls the z41prefix machinery as solve(8, 7000, 0, 0) with j = 3 (p = 0: no radius hypothesis on arm B; the bound is the support above).
* Circle kernel F: exact cos b = 4/5, sin b = 3/5 (rational), assertion 10X ≥ −E, i.e. cosψ ≤ 1/10 on every ray.
* Range of ψ (resolved): ψ ≥ π − 1.56 = 1.5816 in the angle kernel (ray list of z41prefix §3), and ψ ≥ arccos(.1) = 1.4706 in the circle kernel. The note's "ψ ≥ 1.4" is only a lower bound used to guarantee b ≤ 3ψ/5; it is implied by both.
* Tilts, rays, heading function, depths, strict tests: exactly `z41prefix.md` §§2-6.

## 3. Expected sizes (archive TARGETS)
Integral leaves: angle kernel E 7,140 (min N/M 8.00009718); circle kernel F 9,294 (min N − 8M .0013836). The log header of F reads "high 8 i …".

## 4. Negative controls (labelled)
Must FAIL: (M1) a tie leaf N_low = 8·M_up. 
Regression guards (not math-forced): (R1) hypothesis u_3^S ≥ .7 (b ≤ .7954): at least one leaf expected to fail; (R2) ψ lower bound 1.2 instead of 1.4706: expected failure; (R3) assert violations: with cosψ bound 1/5 the cos ψ ≤ 1/10 assertion must trigger.

## 5. Open items
1. Heading depth schedule is heuristic (see z41prefix §6). 2. Circle kernel F is the recommended implementation (rational constants).
