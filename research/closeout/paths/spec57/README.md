# spec57: clean-room specifications for the six S57k computer-search theorems (5+7 tree, T7509)

Code-free mathematical specs derived by reading the third-party archive as text only (no code copied, nothing executed). Format follows `../spec66/`. Archive counts and margins are TARGETS, not results of ours; no spec here has been verified by computation.

**Status: v1 (20 Dec).** Reviewed against the archive's drivers and kernels (read as text only). Every theorem file now lists exact boxes, tests in order, split rule, TARGETS, ambiguities (resolved/open) and negative controls. Still not independently verified by computation. The v1 author ran out of context partway and did not re-read every file after the final writes, so read each file against its own ambiguity list. Treat every ambiguity marked OPEN as open; do not fill it by guessing.

| name | claim | domain dim | expected size (archive) | main ambiguity |
|---|---|---|---|---|
| `e28angle` | r/G > .77 (S2,S3), > .67 (L2–L4); u_2^S > −.0199 | 2 per crossing index (10 covers) | 132–237 radius leaves, 213–2538 moment leaves per test | table counts maybe summed over i (open); α thresholds resolved |
| `e28high` | d_2^L > .10, d_2^S > .08, a > .78 | 5 | up to 577k nodes (14 boxes) | match of table rows to driver boxes |
| `c28four` (+ extra) | d_3^L < .86; < .7926 if u_2^S ≥ .7926; extra .75 | 5 | 0.6–4.1M nodes per run | kernel details of the second-calculation drivers |
| `l26azwide` | s < .5 (S2 with L2/L3) | 5 | 5.8k–722k nodes | L3 θ₂ ≤ arctan(5/4) proof lives elsewhere |
| `l26eps57` | s ∉ [.28,.5] (S2) | band × cells (moment) | 1,083,320 + 1,045,895 boxes | `l26seven.c`/`l26audit57.c` unread |
| `l26short` | d_3^S < .85, s < .28 (S3) | 5 / moment | 369,482 + 337,620 boxes | `l26rev*`/audit sources unread |

Shared files: `COMMON_meridian57.md` (G bounds, supports, axial, plane test, corrections, cover rule), `COMMON_sections3d57.md` (volume, inclined), `COMMON_moment57.md` (scaled 3-D moment test). Conventions as spec66: strict comparisons (contact = UNSTABLE), outward rounding, closed boxes, binary tree with nodes + 1 = 2·leaves, failure on unsplittable or node limit. Sources: `proof-data.zip` (`tmp/...`), `proof-extra.zip`, `Lone_Facet_sources.zip`.

Generic negative controls: weaken a threshold past its truth ⇒ FAIL; widen a domain by one step ⇒ FAIL; replace outward by inward rounding ⇒ flag; disable the axial/moment test ⇒ failure or blow-up; each file lists specifics.

Added in v1: `e28pos.md` (supporting positive chart; not part of the six closures). Not covered: the section lemma's source tex (absent from the zips; use `../../centring_ineq`); `l26seven.c`, `l26audit57.c`, `l26auditshort.*`, `l26revcaps/revless` read only through their md/python drivers.

## CHANGES from v0
* COMMON_meridian57: v1 review notes (formulas re-checked, no formula slips; L4 order is 4 not 7; G_4 closed form; κ table; strictness rules).
* COMMON_sections3d57: plain-test floor is D/8 (not 1/8) for square fans; fan per kernel (D = 24 e28/l22right, D = 21 c28 first, N = 24/26 circles); c28 extra G_3 early term; vacuous ratio cap; volume mesh constants; square-kernel step 50, box order, weights, 2001-point tables.
* COMMON_moment57: scale bookkeeping (1e9 vs 1.024e9 is one strict test), weights p, q, L_1 relaxation.
* e28angle: driver calls, thresholds per calculation, assertions, ray supports, split rules, per-i note; ambiguities resolved/open split; extra controls.
* e28high: claim un-garbled; A4 order 4; G_4 formula fixed; four-box chart boxes exactly as driver (no extra lower bounds); all pair boxes and first-crossing runs with exact coordinates; kernel tests, caps, opt bits, split rule; case division written out.
* e28pos: new.
* c28four: first/second calculation and pivot gloss corrected; per-run constants, box layout, partitions, ordered tests, prune/captrim/extra specified (bin grids, cap formula), per-partition TARGETS.
* l26azwide: s↔γ resolved; box layouts, orders, cap, independent run details.
* l26eps57: band-tuple columns and arcs/slabs corrected (slabs i = 0..j); scale resolved; ν/ε rules; discard rule; independent-run notes.
* l26short: κ resolved; kernel structure; middle-alignment driver details; analytic −.089 derivation.
* README: this section; status v1; SHA256SUMS regenerated.
