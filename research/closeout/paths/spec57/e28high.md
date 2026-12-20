# e28high: prefix theorem u_{A2} > .10, u_{B2} > .08, ratios > .78 (5+7 tree)

Common: `COMMON_meridian57.md` (G bounds, supports, axial, plane test, corrections 6.1-6.3, cover rule), `COMMON_sections3d57.md` (fans and the plain two-plane test; the volume and inclined tests are NOT used here). Sibling: `e28pos.md` (positive chart; not used by this theorem). Archive (v1 reading, text only): `tmp/e28high.md` (statement, case division :113-134, tables), `tmp/e28low.md`; drivers `e28low.py`, `e28short.py`, `e28high.py`, `e28four.py`, `e28long.py`, `e28lngcircle.py`, `e28replay.py`; kernels `e28high.c`, `e28four.c` (circle fan N = 30) and the square-fan variants `e28square.*`, `e28highsquare.*`, `e28foursquare.c`, `e28shortsquare.c` (independent run). Everything below is re-derived in our own words; archive numbers are TARGETS.

## Claim
A = the long arm (7 poles), B = the short arm (5 poles). With the first-crossing hypotheses and radius floors of `e28angle` (a_{B} > .77, a_{A} > .67) the 5+7 tree may assume:
* u_{A2} > .10 and u_{B2} > .08;
* a_{A2} > .78 and a_{B2} > .78 (a = r / G_j(u), the radius normalised by the pivot's own G, COMMON_meridian57 §2);
* if u_{A2} ≥ .8 (resp. u_{B2} ≥ .8) then a_{A3} > .78 (resp. a_{B3} > .78);
* if u_{A2} ≥ .8 and u_{A3} ≥ .8 then a_{A4} > .78.
The statement is a conjunction of covers; the case division of `tmp/e28high.md:113-134` assembles them (below). Pole labels: A2, A3, A4 are the second, third, fourth long poles; B2, B3 the second and third short poles. Suffix orders (COMMON_meridian57 §1): A2 = 6, A3 = 5, A4 = 4, B2 = 4, B3 = 3. (The archive kernel gives A4 the internal id "7" only to select the G_4 normalisation; its suffix order is 4.)

## Where used
Opening ranges of every later 5+7 spec (`c28four`, `l26*`): cosine floors .10/.08 and ratio floor .78 come from here.

## Case division (tmp/e28high.md:113-134; the cover obligations)
1. u_{A2} < .8 and u_{B2} < .8: the four-box low chart (below), a cover of base region minus {u_A > .10, u_B > .08, a_A > .78, a_B > .78}.
2. u_{A2} < .8, u_{B2} ≥ .8: pair boxes (A2, B3): three failures A2-cosine, A2-ratio, B3-ratio.
3. u_{A2} ≥ .8, A3 reached with u_{A3} < .8: if B2 < .8: pair boxes (A3, B2): B2-cosine ("u"), B2-ratio ("short"), A3-ratio ("long"); if B2 ≥ .8: pair boxes (A3, B3): A3-ratio and B3-ratio.
4. u_{A2} ≥ .8 and u_{A3} ≥ .8: the first-crossing runs (below) give the A-side angles; then the low A4 ratio: the analytic cut 3·.78·G_4(.8)·G_4(−.8) ≈ .96214 < 1 (G_4(u)·G_4(−u) decreases on [0,1]; use exact outward arithmetic) removes the case in which both poles that would carry the support are at the weak ratio; the remaining A4 failure is covered by pair boxes (A4, B3) and (A4, B2).
The cover obligations for a prover are exactly the boxes tabulated below; the case division is only the logical glue.

## Box layout (internal; use this order)
Box = [cosA, ratioA, cosB, ratioB, γ] with A the pivot of arm A (order da), B the pivot of arm B (order db); γ = cosine of the angle between the two transverse (⊥ e) directions, always [−1, 1] unless stated; ratioX = actual radius divided by the pivot's own normalisation (radius r = ratio · N_j(cos) with N_j as in the kernel notes). All coordinates are in units 10⁻⁴ or finer (the archive stores cosines ×10⁶ and uses step 100 = 10⁻⁴; the square-fan runs use step 50).

Pivot normalisation N (the "radius upper envelope" ρ(cos)): odd-order pivots (A3, B3 and the A4 case): N = G_3-style cubic envelope per COMMON_meridian57 §2 with the early-ball factor κ (below); even-order second pivots: N = (1 + c)/2 (G_2); A4: N = (1 + √((1+c)/2))²/4 (G_4 closed form), κ fixed 1.17, order-4 tangent table. Floor value of the normalised radius per kernel call: the ratio coordinate lower bound.

Early-ball factor κ (COMMON_meridian57 §1): the kernel multiplies the supports by κ = 0.5 + 0.5/cut = 1.125 when da = 5 or db = 3 (that is, when a third pivot follows a second pole of cosine ≥ cut = .8), and 1 otherwise; A4 uses 1.17.

## Run configuration (free within soundness; archive values)
cut = .8 (cosine at which the previous pole forces the third-pivot radius cap); weights (cosA, ratioA, cosB, ratioB, γ) = (4, 5, 4, 5, 2); step 100 (10⁻⁴); node limits: low chart 6·10⁶, pair boxes 3·10⁶ (e28four: 5·10⁵). Square-fan run: D = 24 square fan, κ = 1.125 (third) / 1.17 (fourth), step 50 (not 100), weights (cos 4, ratio 5, γ 2); its internal box order is [cosA, cosB, ratioA, ratioB, γ] while its external domain list is [cosA, ratioA, cosB, ratioB, γ]: convert once at the entry.

## Tests per box, in order (strict; any success excludes; rounding outward)
1. Empty-radius test (tmp/e28high.c, definition step): if the radius range implied by the ratio floor exceeds the pivot's envelope upper bound, the box is empty; EXCLUDE. (The kernel also excludes when r_lo > r_hi after caps.)
2. Cap tests (third and fourth pivots A3, B3, A4): if the pivot's cosine upper bound is below cut and the radius lower bound exceeds c_hi·cut + s_hi·sn (c_hi = cosine upper bound, s_hi = sine upper bound of the pivot, sn = √(1 − cut²) rounded up; all in the pivot's actual-radius scale), the predecessor cap of COMMON_meridian57 §4 shows the box is empty: EXCLUDE. (The square variant also applies a G_3 radius cut: if the cosine upper bound is below .8 and r·L > b·.8 + v·.6, with b the cosine and v the sine upper bounds, EXCLUDE.)
3. Axial test on arm A only: 3·r_hi·G_{da}(−u_lo) < 1 on the A pivot (COMMON_meridian57 §3; not the union variant). Three optional bits in the archive's `opt` argument (all sound, all optional): bit 1 excludes a box in which r_hi < u_lo for A; bit 2 does the same for B; bit 4 reverses the recursion order (left before right).
4. Pivot-plane test (COMMON_meridian57 §5), called twice: compare(A, B, γ) then compare(B, A, γ). Circle fan N = 30 (rays u = 30..−45), tilts {.25, .19, .31, .12, .37, .06, .44, .53, .65, .03} (the kernel's list in hundredths; free), floor ρ = 1/max(H, 1/8) for unit rays. Corrections: first-pole `gain` (6.1, even-order second pivots) and predecessor `second_gain` (6.2, odd-order pivots, circle form with B = 1.333333), and own-meridian slope cut (6.3) for the fourth pivot. Square fan: D = 24, floor D/8, 6.2 in its linear form with B = 1.333.
5. EXCLUDE iff N_low > 8·M_up, strictly.

Split rule: among coordinates with weighted width > step choose the widest (weights above); split at the midpoint; recurse on the right half first, then the left (unless opt bit 4). FAIL if no coordinate can be split or the node count exceeds the limit. Nodes + 1 = 2·leaves. Leaves are counted as "other" (axial/cap/empty) or "moment".

## Run list with exact boxes (cut .8, step 100 unless noted)
Coordinates [cosA lo,hi | ratioA lo,hi | cosB lo,hi | ratioB lo,hi | γ lo,hi].

**Four-box low chart** (`e28low.py`; da = 6, db = 4, κ = 1, limit 6·10⁶, base box [−.334,.8 | .67,1 | −.02,.8 | .77,1 | −1,1]; floors −.334 (hypothesis of a long pole with e·q ≤ −1/3), −.02 (from e28angle test 2), .67/.77 (e28angle)). The four boxes (EVERY other coordinate at base):
* box 0: cosA ∈ [−.334, .10];
* box 1: cosA ∈ [.10, .8], cosB ∈ [−.02, .08];
* box 2: ratioA ∈ [.67, .78] (other coordinates at base; the archive does NOT add extra lower bounds here);
* box 3: ratioB ∈ [.77, .78] (other coordinates at base).
(Correction to v0: the earlier "extra lower bounds" for boxes 2-3 are not in the driver.)

**Pair boxes** (`e28short.py`: da = 6, db = 3, limit 3·10⁶):
* A2,B3 cos: [−.334,.1 | .67,1 | −1,1 | .77,1 | −1,1];
* A2,B3 ratio: [−.334,.8 | .67,.78 | −1,1 | .77,1 | −1,1];
* A2,B3 B-ratio: [.1,.8 | .78,1 | −1,1 | .77,.78 | −1,1].
(`e28high.py`: da = 5, db = 4, limit 3·10⁶):
* A3,B2 "u": [−1,.8 | .67,1 | −.02,.08 | .77,1 | −1,1];
* A3,B2 "short": [−1,.8 | .67,1 | −.02,1 | .77,.78 | −1,1];
* A3,B2 "long": [−1,.8 | .67,.78 | .08,.8 | .77,1 | −1,1].
(`e28four.py`: limit 5·10⁵):
* A3,B3 (da = 5, db = 3) "both3": [−1,.8 | .67,.78 | −1,1 | .77,1 | −1,1];
* A3,B3 "both3S": [−1,.8 | .78,1 | −1,1 | .77,.78 | −1,1];
* A4,B3 (da = 7, db = 3): [−1,.8 | .67,.78 | −1,1 | .77,1 | −1,1];
* A4,B2 (da = 7, db = 4): [−1,.8 | .67,.78 | .08,.8 | .78,1 | −1,1].

**First-crossing runs** (`e28long.py` angle calculation and `e28lngcircle.py` circle calculation; these are the `e28angle` machinery with crossing index i = 4, 5): cos α = .7995 with an extra assertion cos α < .8; test A (B2 cosine < .08): θ_0 with cos θ_0 = .0807 in the angle calculation (θ_0 = 1.49) and .08 in the circle calculation, early B support max{G_3, .78·G_6} and ((1.08)/2)·G_4((−.08·X + |Y|)/E); test B (B2 ratio ≤ .78). Scalar assertions as `e28angle` (S1)-(S4) with these values.

**Square-fan variants** (`e28square.py`, `e28highsquare.py`): the same boxes with D = 24 square fan, step 50 and the internal order noted above; the four low-chart boxes are built cumulatively (each later box carries the earlier restrictions: i.e. box i fixes ratio .78 / cos .10 / cos .08 as in the driver, `e28square.py` boxes i = 0..3), and the pair boxes of `e28highsquare.py` are [−1,.8 | .67,1 | −.02,.08 | .77,1 | −1,1], [−1,.8 | .67,1 | .08,1 | .77,.78 | −1,1], [−1,.8 | .67,.78 | .08,.8 | .78,1 | −1,1]. These differ slightly from the circle boxes (e.g. B-cos lower .08 in the second); each is a valid cover piece of its own case, any consistent set is acceptable.

## Archive TARGETS (circle calc | square calc; nodes / non-moment leaves / moment leaves / min margin; min margin in the kernel's units)
Four-box low chart (nodes / axial leaves / moment leaves): 147615/26/73782 | 153601/48/76753; 1352617/0/676309 | 1300323/0/650162; 581965/4/290979 | 527825/0/263913; 421103/0/210552 | 572447/0/286224.
Pair boxes: A2B3 cos 8163/131/3951/1400 | 8819/134/4276/1812; A2B3 ratio 16519/251/8009/505 | 18115/238/8820/322; A2B3 B-ratio 470101/146/234905/1 | 576829/154/288261/3; A3B2 u 15345/86/7587/713 | 17603/92/8710/257; A3B2 short 33205/270/16333/314 | 40951/285/20191/175; A3B2 long 365735/36/182832/3 | 390877/38/195401/10; remaining A3B3, A4B3, A4B2 rows (circle) 19289/327/9318/76, 27275/400/13238/462, 12975/455/6033/41, 86037/288/42731/8 and (square) 21677/357/10482/388, 31475/446/15292/45, 14611/522/6784/2649, 93009/326/46179/1. Largest 577k nodes.
First-crossing runs (leaves; least N/M): short cosine 105 (circle 93) / 163 (angle 169) leaves, least ratio 8.00877153 (circle 210182·10⁻⁷ above 8); short ratio 78 (circle 51) / 119 (angle 88), 8.19964807 (circle 229076·10⁻⁷). (Reading of columns: archive tables list the circle calc first for the pair rows; see the md for exact column order.)
Numbers depend on fan, tilts and step: reproduce the pass/fail outcome and the order of magnitude, not the counts.

## Ambiguities
Resolved from the archive text (v1): (1) layout of the kernel arrays: internal [cosA, ratioA, cosB, ratioB, γ] (circle) and [cosA, cosB, ratioA, ratioB, γ] (square); (2) the four-box chart has no extra lower bounds in boxes 2-3; (3) the .93 default of `e28high.py` for the low chart is irrelevant (cut only influences the cap tests, which are vacuous at .93 for these boxes); the pair boxes use cut .8; (4) A4 is order 4 with κ 1.17.
Open: (5) the md tables give counts per run but the correspondence between table rows and `e28four.py` boxes is by order only (:113-134); (6) whether the e28square four-box chart differs materially from the circle one: only by the cumulative carry-over; both are sound covers; (7) cos α = .7995 vs the .8 cut: the first-crossing runs require the strict assertion cos α < .8 on their own domain; (8) the stopping rule differences make node counts non-reproducible.

## Negative controls (expected FAIL or flagged; structural)
(1) ratio threshold .78 → .85 in any box: FAIL; (2) cut .8 → .9 with κ = 1.125: unsound, the κ assertion must reject; (3) remove the axial test: more splits, not failure; (4) restrict γ to [−1,0]: faster PASS (sanity only); (5) a_B cap .77 → .79 on the B3 box: FAIL; (6) low chart with cosA floor −.334 → −.50: an unsupported region, FAIL; (7) use a plain bound without the strict comparison on a boundary box (N_low = 8·M_up): must be treated as non-excluded.
