# h42bridge: u_2^L ≥ 2/3 ⇒ u_3^L < .74, and u_3^L ≥ 2/3 ⇒ u_2^S < .8 (reduction to L_4 with S_2)

Status: SPECIFICATION (label P). Archive TARGETS only. Sources: `h42bridge.md` (note), `h42chord.md`, `h42radius.md`, `z41middle.md` final section; computer parts: `h42Q`, `h42R` (see `h42Q.md`, `h42R.md`); arms:1914-1943. Machinery `COMMON_chord48.md`, `COMMON_meridian48.md`.

## 1. Claim (arms:1926-1943)
Under the 4+8 hypotheses with long support ≥ 1/3 toward −e: if u_2^L ≥ 2/3 then u_3^L < .74, and if moreover u_3^L ≥ 2/3 then u_2^S < .8. Consequently the long chain needs only: pole L_2 when u_2^L < 2/3, or L_3 when u_2^L ≥ 2/3 (with u_3^L < 2/3 or 2/3 ≤ u_3^L < .74, the latter only with S_2). Changing the selected pole changes the azimuth, so the existing L_4–S_2 azimuth bounds do not transfer to L_3–S_2 (the L_3/S_2 case is the azimuth cover of `z41ko.md`/`z41extension.md`).

## 2. Proof structure
1. If u_2^L, u_3^L ≥ 2/3 and u_2^S ≥ .8 then `h42M`/`h42N` (L_4 with S_3, z ≤ .08) together with the large-azimuth results (`z41ko.md`) give a contradiction. (Logical, no new computation.)
2. The remaining hypothesis to exclude is u_2^L ≥ 2/3, u_3^L ≥ .74, u_2^S < .8. By `h42radius.md` the long pivot may still be taken as L_4 with box b ∈ [−.197,.666667], a ∈ [.80,1]; short S_2 with [0,.8]×[.78,1] (`z41AJ.md`). By the final section of z41middle.md only the azimuth range z ∈ [0,.08] must be treated.
3. The chord test is `COMMON_chord48.md` with β = 1, ε = .25, time end 2.28; the two end checks at t = 0, 1.36, 2.28 are redone; the root row satisfies x ≤ .25(1.82) < 1. Negative side: L_4 reverse tests use fourth- and fifth-order supports; S_2 uses second-order supports for S_2, S_3 and third-order including S_4; both the long and the short true last rows each give a weighted-secant lower bound (`COMMON_chord48.md` §2.1) on the same time grid — the two bounds are the two sides of the feasible chord, so N ≥ N_L + N_S.
4. L_4 predecessor angle at most α = arccos(.74); for b ≤ .554 < cos(4α/3), r ≤ G_3(.74)cos(θ − α) ≤ .912438(.74 b + .672607 √(1−b²)). Positive side tangent triple (B,D,C) = (1.100195, 1.629419, .625987).
5. S_2 first-pole (predecessor) row: `h42Q.md` §2.
6. Replays: primary `h42Q` (38 time segments, tables as h42M) and independent `h42R` (30 time segments, cubic relation for the short side). Per band the S and L budgets sum strictly positive. The aggregate inequality N − 8M > 0 contradicts N ≤ 8M.
7. A non-computational remark: the contradiction for u_2^L, u_3^L ≥ 2/3 with u_2^S ≥ .8 and for the 2/3 ≤ u_3^L < .74 branch are logical consequences of items 1–6.

## 3. Check values (archive TARGETS)
Q (10⁻⁶): see `h42Q.md` §3 (margins 6, 322, 209, 1781). R (10⁻⁸): see `h42R.md` §2 (margins 6463, 10737, 16999, 8926). Thresholds Q: 35.80, 36.23, 36.66, 37.09; R: 36.00, 36.50, 37.00, 37.50.

## 4. Negative controls (v1)
As h42Q/h42R (labelled there). Must FAIL: the cap b ≤ .554 is only valid below cos(4α/3) with α = arccos(.74) (exact rational check gives cos(4α/3) > .554 by .0000003 only, so a prover must keep the margin: use the bracket z = .969916524..525 recorded in the certificate); a cap used at b = .56 must be refused. Regression guard: predecessor cap with b ≤ .666667.

## 5. Ambiguities
1. Precise reading of "两条真实末行分别取下界后再相加" — two real last rows each give a weighted-secant lower bound (long and short) which add (N ≥ N_L + N_S); `COMMON_chord48.md` §2.1.
2. The branch u_3^L ∈ [2/3,.74) for S_2 being handled elsewhere (the azimuth cover of L_3 with S_2, z41extension) is stated in the note but not independently checked here.
3. The note says "does not replay the high-azimuth and prefix-radius reductions": only the z ≤ .08 small-azimuth domain is covered by h42Q/h42R.
