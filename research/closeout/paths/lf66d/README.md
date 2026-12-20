# lf66d — T7719 (6+6 live tree) follow-up checks: e23bound mode 2, c22low, e25third, c26/c27four upper end, l22right, c17*

Working on lf66c (`../lf66c/README.md`), whose files are unchanged. Conventions: boundary contact counts as
UNSTABLE (links ≥ 1, ties excluded); every exclusion comparison in the kernel is strict (`N > 8M`,
`>` on every radius or line test), and every hypothesis box is closed (rationals, endpoints included,
bisection of closed boxes). Exact integer arithmetic at S = 2⁴⁰ with outward rounding, as in lf66c.
A PASS line means every leaf was excluded, and the driver asserted nodes + 1 = 2·leaves.

The archive was handled only as data: members were read straight out of the zips with `zipfile`. Nothing
from it was executed, imported or compiled. Citations use `member:line` plus a SHA-256 prefix of the member.

## Verdicts

| # | item | verdict | evidence (logs) | inputs E (not re-derived here) |
|---|---|---|---|---|
| 1 | e23bound mode 2 (both 2r/(1+u) > 4/5), with the c22low first-pole correction | **P + E** | `e23m2` PASS 2,612,967 nodes, min gap 1.6e-6; correction C1 proved; samplers `ctl_fpcheck*` | e23bound.md:17-24: ρ > .701754 (e17prefix), .1 < u (c22low, item 2), u < .999 (c17high), other arm ρ > 5/6 (c17baseline, P in lf66c), γ ≤ 0 (l22right, item 5) |
| 2 | c22low (u₂ > 1/10 on each arm) | **P + E** | `c22m0` PASS 5,597,845 nodes, min gap 5.7e-10; `c22m3` PASS 13,495 | c17both (u₂ > 0), c17angles (one arm > .1), c18proof (γ ≤ .7), e17prefix (ρ ≥ .701754) |
| 3 | e25third (cot θ₂ ≥ 1.2 ⇒ r₃ > .8 G₃(u₃)) | **P + E** | `e25m2` PASS 3,350,359, min gap 1.0e-6; `e25m3` PASS 23,331; correction C2 proved | e17prefix, c22low (item 2), e23bound (item 1) |
| 4 | c26four / c27four upper end (u₂ ≥ .7926 ⇒ u₃ < .7926) | **not closed here** (γ ≤ −3/4 open; moved to GCP Rust cov4b) | c26up: γ-slices g1–g7 PASS, g0 = [−1, −3/4] stopped at 6.6M nodes, cov4 has a hole there (GCP: γ ≈ −0.9743); c27up: g0c, g1–g7 PASS, g0a stopped at 2.4M nodes, g0b (cov4b) stopped at 0.1M nodes | e17prefix, c22low, e23bound, e25third (c27up's ranges) |
| 5 | l22right (v₂ᴬ·v₂ᴮ < 0) | **P + E** | `l22_22` PASS 15,295; `l22_33` PASS 166,591; `l22_32` PASS 1,412,379, min gap 6.6e-7 | c17high (nonzero transverse parts), e17prefix |
| 6 | e17prefix, c18proof, a17joint, l22quarter | **A** (statements read) | — | e17prefix needs the e17proof global argument |
| 6 | c17angles, c17both, c17high | **A here** (not run) | covers `cov6.py` written; logs `ang*`, `both*`, `high*` are SKIPPED markers: closed by another machine's exact prover ( abbd86de, not reviewed here) | — |


P = proved here (statement re-derived, every ingredient proved, exact cover passes).
P + E = proved here *given* the listed earlier results (E), which are not re-derived here.
GAP = an exact failing case. UNCLEAR = could not be decided. A = statement read only; not addressed.

**Certificate impact:** none found. No failing case of any archive statement was found. The two
holes (c27up near γ ≈ −0.9, and the one GCP found in c26up_g0 near γ ≈ −0.9743) are holes of our
cov4 kernel; the archive's c27four certificate uses the fifth-direction refinement that cov4 lacks.
Item 4 therefore stays open here (it is not a GAP).

## Controls (finished)

Float samplers of every new triangle or bound; good variants must give 0 violations, bad variants must
fail. Probes: 2,000 random closed boxes of side 2⁻²⁰ of the box, each with a node budget of 10, so an
OPEN box is a pointwise failure. Extended-hypothesis covers: width limit 10⁻³, budget 600k, so a FAIL
before the budget is a narrow-box failure.

| log | what | result |
|---|---|---|
| ctl_fpcheck / _bad_eta0 / _bad_ynum | C1 first-pole triangle | 0 / 280 / 214 violations |
| ctl_fp2check / _bad_ynum / _bad_x00 | C5 own-meridian first pole | 0 / 107 / 17,840 |
| ctl_pdcheck_B1.2 / _B2.5 / _bad_nodB / _bad_ynum | C2 predecessor triangle | 0 / 0 / 467 / 498 |
| ctl_inclcheck / _2nd / _bad_ynum / _bad_x0 | C3 inclined triangles | 0 / 0 / 582 / 5,172 |
| ctl_fifthcheck_k1 / k2 / k3 / k3_m96 / k1_m4 | C6 support bound | 0 violations each |
| ctl_fifthcheck_k1_bad_a0 / k1_bad_noG / k3_bad_noG | C6 bad variants | 41 / 3,177 / 1,885 |
| ctl_fifthgain / _m4_96 / _bad_x3 | C6 owner linearisation vs exact recomputation | 0 / 0 / 104 of 224 |
| ctl_e23m2_probe_in / _rho90 | e23m2 probes, true box / ρ ∈ [.8,.9] | 0 / 165 open of 2,000 |
| ctl_e23m2_narrow | e23m2, ρ ∈ [.8,.84] local box, width limit 10⁻⁴ | FAIL at a narrow box near ρ ≈ .838 |
| ctl_c22m0_probe_in / _u50; ctl_c22m3_probe_u50 | c22low probes; u ∈ [.1,.5] | 0 / 63 / 1 open |
| ctl_e25m2_probe_in / _rho90; ctl_e25m3_probe_rho90 | e25third probes | 0 / 13 / 0 open (e25m3 control weak) |
| ctl_c26up_W50 | c26up with W = 1/2 | FAIL at a 10⁻³ box (uA ≈ −.297, γ ≈ −.882), 117,101 nodes |
| ctl_c27up_W50 | c27up with W = 1/2 | FAIL at a 10⁻³ box (uA ≈ −.260, γ ≈ −.750), 361,341 nodes |
| ctl_l22_22_b-50 | l22_22 with b = −1/2 | FAIL at a narrow box, 106,988 nodes |
| ctl_l22_32_b-50 | l22_32 with b = −1/2 | stopped (session close-out) |
| ctl_ang2_L30, ctl_ang3_rho90, ctl_high10_Ja95 | cov6 controls | SKIPPED (cov6 not used for credit) |
| chk_e23m2_sample_absw / _relw / _nocorr | 100-box e23m2 sample | all closed; 3,670 / 36,256 / 35,502 nodes |
| chk_cov4b_off_c27up_g3; chk_cov4b_c27up_g1/g3/g7 | cov4b regression | identical to cov4 when off; PASS 15,279 / 769 / 555 |

## Replay

Every log's first line is its exact replay command, `cd /tmp && python3 -IB $D/<script> <args>` with
`D` this folder, and its last line is `rc=` (`rc=0` normal exit; `rc=143` + `rc=STOPPED` for the stopped
slice; `rc=SKIPPED` marker logs were not run). Run one CPU-heavy job per core with
`OMP_NUM_THREADS=OPENBLAS_NUM_THREADS=MKL_NUM_THREADS=1`. The drivers only read their own folder.

Examples: `cd /tmp && python3 -IB $D/cov2.py e23m2 --max 30000000`; `python3 -IB $D/cov2.py c22m0`;
`python3 -IB $D/cov3.py e25m2`; `python3 -IB $D/cov4.py c27up --set 4 -1/4 0`; `python3 -IB $D/cov5.py
l22_32`; `python3 -IB $D/cov4b.py c27up --set 4 -49/50 -4/5 --fifth 4 96 --alphas 0,5,10,15,20,28,35,42,55`;
`python3 -IB $D/fifthcheck.py 4000 1 --k 1`; `python3 -IB $D/diag_point.py c27up 0.3716 0.7606 0.6048
0.9975 -0.9`. `sha256sum -c SHA256SUMS` checks the files.

## What moved elsewhere

* c26up_g0 (γ ∈ [−1, −3/4]), c27up_g0a ([−1, −49/50]) and c27up_g0b ([−49/50, −4/5], cov4b) were
  stopped here (logs end `rc=STOPPED: moved to local18 …`) and moved to GCP's Rust implementation of
  cov4b (not reviewed here). GCP reports a genuine cov4 hole in c26up_g0 near γ ≈ −0.9743 (cov4 fails
  there in 2 nodes), so cov4 cannot close c26up_g0, like the c27up hole near γ ≈ −0.9 described
  below. Item 4 needs those slices closed with cov4b (or equivalent) to become P + E.
* `local18/` (an 18-core split of those slices) is superseded and will not be run. It was not
  written by this agent and is not covered by SHA256SUMS here.
* The 12 c17 covers (cov6) were not run here: logs `ang*`, `both*`, `high*` are SKIPPED markers
  (covered by  abbd86de, whose audit is outside this folder).
* At the session close-out, `ctl_l22_32_b-50` was stopped (`rc=STOPPED: session close-out …`).


## Covers

All runs use `tpk.py` (or `tpk5.py` on top of it for cov4b), absolute-width splitting, the
exclusions listed in each driver's header, and the default width limit 10⁻⁷. Gaps are in units of
the scaled N − 8M (positive integers in the kernel; printed / S).

| log | driver, box | result | nodes | min gap | archive (square / circular) |
|---|---|---|---:|---:|---|
| e23m2 | cov2 e23m2 | PASS | 2,612,967 | 1.6e-6 | 3,455,451 / 4,798,753 (e23bound.md:78-83) |
| c22m0 | cov2 c22m0 | PASS | 5,597,845 | 5.7e-10 | 2,172,003 / 2,209,077 (c22low.md:172-177) |
| c22m3 | cov2 c22m3 | PASS | 13,495 | 6.3e-4 | 18,465 / 22,169 |
| e25m2 | cov3 e25m2 | PASS | 3,350,359 | 1.0e-6 | 4,017,899 / 4,419,607 (e25third.md:143-148) |
| e25m3 | cov3 e25m3 | PASS | 23,331 | 7.0e-4 | 38,019 / 32,809 |
| c26up_g1 … g7 | cov4 c26up, γ ∈ [−3/4, 1] in seven slices of 1/4 | PASS each | 11,349; 4,743; 3,835; 3,387; 2,979; 2,753; 2,621 | ≥ 4.4e-6 | 654,335 / 530,999 for all γ (c26four.md:209-212) |
| c26up_g0 | cov4 c26up, γ ∈ [−1, −3/4] | stopped (6.6M nodes, no failure); cov4 hole near γ ≈ −0.9743 found by GCP | | | |
| c27up_g1 … g7 | cov4 c27up, γ ∈ [−3/4, 1] | PASS each | 15,429; 1,557; 769; 553; 495; 533; 555 | ≥ 2.8e-4 | 16,530,303 / 20,974,891 for all γ (c27four.md:240-243) |
| c27up_g0c | cov4 c27up, γ ∈ [−4/5, −3/4] | PASS | 60,573 | 4.3e-4 | |
| c27up_g0a | cov4 c27up, γ ∈ [−1, −49/50] | stopped (2.4M nodes, no failure) | | | |
| c27up_g0b | cov4b c27up, γ ∈ [−49/50, −4/5], `--fifth 4 96 --alphas 0,5,10,15,20,28,35,42,55` | stopped (0.1M nodes, no failure) | | | |
| l22_22 | cov5 l22_22 | PASS | 15,295 | 9.5e-4 | l22right.md:142-149 |
| l22_33 | cov5 l22_33 | PASS | 166,591 | 1.5e-6 | |
| l22_32 | cov5 l22_32 | PASS | 1,412,379 | 6.6e-7 | |

The slices of one cover are closed boxes that share their γ endpoints exactly, so together they
cover the whole closed box. `c27up_g0` (all of [−1, −3/4] with cov4) was stopped deliberately and
its log ends `rc=STOPPED`: the diagnostics below show that cov4 cannot close it.

### The c27up hole and cov4b

`diag_scan.py` / `diag_point.py` run the exact `test` of a driver on boxes of side 2·10⁻⁹ around
points. With cov4, c27up has a genuine pointwise hole (no test excludes the point) for about
γ ∈ [−0.965, −0.86], u_A ∈ [.32, .42], r_A ∈ [.76, .81], u_B ∈ [.56, .65], ρ_B ∈ [.99, 1]; e.g.
`python3 -IB diag_point.py c27up 0.3716 0.7606 0.6048 0.9975 -0.9` → None (and at γ = −0.95 → plane_A,
at −0.85 → volume). No margin tends to 0 at γ = −1 (sampled best-test margins ≥ 0.17 for c26up and
≥ 0.44 for c27up there). This is a weakness of our tests, not evidence against the theorem: c27four
handles exactly this case with the fifth-direction support bound (c27four.md:105-178, sha ce9663fb0284).
`cov4b.py` adds it (`tpk5.py`, proof C6) plus more inclined slopes (any α ≥ 0 is valid in C3). With
`--fifth 4 96 --alphas 0,5,10,15,20,28,35,42,55` the scans of the hole band report 0 open points of
1,200 per γ at 13 values of γ in [−0.97, −0.85] (cov4: up to 135 of 600). The stronger second-pivot
triangle of c27four.md:61-103 is implemented (`--tri2`, C7) but not needed and not used.
Regression: `chk_cov4b_off_c27up_g3` (fifth off) reproduces cov4's g3 run exactly (769 nodes, same
leaves and gap); with the g0b settings cov4b PASSes g1, g3, g7 (`chk_cov4b_*`).


## Files

| file | what |
|---|---|
| `tpk.py` | copy of `../lf66c/tpk.py` plus additions (below); the lf66c functions are unchanged in behaviour |
| `cov2.py` | e23bound mode 2 (`e23m2`) and c22low (`c22m0` second-pivot modes, `c22m3` third-pivot modes) |
| `cov3.py` | e25third (`e25m2`: other arm second pivot; `e25m3`: other arm third pivot) |
| `cov4.py` | c26four / c27four upper end (`c26up`, `c27up`) |
| `cov5.py` | l22right (`l22_22`, `l22_32`, `l22_33`: pivot depths of the two arms) |
| `cov6.py` | c17angles (`ang2`–`ang5`), c17both (`both6`–`both9`), c17high (`high10`–`high13`) |
| `fpcheck.py`, `pdcheck.py`, `inclcheck.py` | float samplers that test the C1/C5, C2 and C3 triangles against random bodies satisfying the hypotheses (with `--bad` variants that must fail) |
| `logs/*.log` | one log per run; the first line is the replay command, the last line is `rc=` |
| `SHA256SUMS` | of every file above |

Common driver options: `--max N` node budget; `--minw W` refuse to split below absolute width W (the box is
then reported as OPEN and the run FAILs); `--set i lo hi` replace coordinate i of the hypothesis box (used
by the controls only); `--sample K SEED --depth D` cover K random sub-boxes of side 2^−D (probe mode);
`--nocorr` drop the new corrections; `--relw` lf66c's relative-width splitting.

## Kernel additions (`tpk.py`)

* `FP`, `make_fp`, `fp_prep`, `fp_gain`: the c22low first-pole triangle (C1), own and opposite side.
* `FP2`: the c17angles own-meridian first-pole triangle for any sign of u (C5).
* `PD`, `pd_prep`: the e25third predecessor triangle for a third or later pivot (C2).
* `plane_test(..., fp_own, fp_oth, rot)`: the lf66c meridian test with the triangles of C1/C2/C5
  subtracted from M; `rot` = rotated plane (C4), corrections off.
* `incl_prep`, `incl_gain`, `incl_test`: the inclined section of c26four/l22right with predecessor
  triangles (C3).
* `rad_bound_up`, `second_B`: the azimuth-limiter radius bound (C4) and the second-pivot B of C3.
* `cover(..., absolute=True)`: split the coordinate of largest *absolute* width × weight (the archive's
  rule). lf66c split by width relative to the initial box. Both are valid (the split order does not
  affect soundness), but the relative rule over-splits narrow coordinates: on the e23m2 seed-2 100-box
  sample it used 36,256 nodes against 3,670. A first full e23m2 run with relative splitting was stopped
  after 6.9M nodes (3 h, no failure, projected > 25M) and is not part of this delivery. All lf66d runs use
  absolute splitting.

`diff ../lf66c/tpk.py tpk.py` shows only additions and guarded branches: with `fp_own = fp_oth = rot =
None` and `absolute=False`, `plane_test` and `cover` are line for line the lf66c code. `tpk5.py`
(cov4b only) adds the fifth-direction bound (C6) and the unused C7 triangle; `diag_*.py` are diagnostics.

## Proofs of the new kernel ingredients

Notation as in `../lf66c/README.md` §Kernel. The body is K = {X : q·X ≤ 1 for the root e and all
poles q}; a comparison step is q_i·q_{i−1} ≥ |q_i|², q₀ = e. In a central plane with coordinates
x e + y D (D a transverse unit vector), the meridian test bounds M = 12∫F₊² over the section by the
triangle 𝒯₀ = {x ≤ 1, y ≤ H(x), F ≥ 0}, F = x + t y, H(x) = (1/r − ux)/w the own pivot's line
(M(𝒯₀) = (1+T)(h+1/t)(1+th)² exactly: vertices (1, −1/t), (1, h), (−T, T/t), F-values 0, 1+th, 0;
12∫ over a triangle of an affine F² is 2·area·(A²+B²+C²+AB+AC+BC)/… = (area/6)·12·(…)), minus the
opposite cut 𝒞 = {x ≤ 1, F ≥ 0, y < −H'(x)} (H' the other pivot's line in the flipped coordinate,
used when γ < 0; `../lf66c` §Kernel). Every correction below removes from 𝒯₀ \ 𝒞 a further
triangle Δ that (i) lies in 𝒯₀ \ 𝒞, (ii) lies outside K except for its boundary, and (iii) has
F ≥ 0 on it. Then 12∫_{section} F₊² ≤ M(𝒯₀) − M(𝒞-part) − Σ 12∫_Δ F², and a lower bound of each
12∫_Δ F² = (1 − x₀)(H(1) − Y)(A² + B² + C² + AB + AC + BC) (vertices (x₀, H(x₀)), (1, H(1)),
(1, Y); area ½(1 − x₀)(H(1) − Y); A, B, C the vertex values of F) may be subtracted. At most one
triangle is removed on each side y > 0 / y < 0, so the removed sets have disjoint interiors.

### C1. First-pole correction (c22low.md:15-100), `tpk.FP`, `fp_prep`, `fp_gain`

Second pole q₂ = r n, n = u e + w v, w = √(1−u²); first pole q₁ = P e + Q (Q ⊥ e); D transverse unit,
g = v·D > 0. Hypotheses: 0 ≤ u < r, g w > δ = √(1 − (2r − u)²) (2r − u ∈ (0, 1]).

(a) q₁·e ≥ |q₁|² gives |Q|² ≤ P(1 − P), so 0 ≤ P ≤ 1; P = 1 forces Q = 0, q₁ = e, q₁·n = u < r,
contradicting q₁·q₂ ≥ r², i.e. q₁·n ≥ r. So P < 1; put ξ = Q/(1−P), s = P/(1−P) ≥ |ξ|².
Dividing uP + w v·Q ≥ r by 1 − P: u s + w v·ξ ≥ r(1 + s), so (r − u)|ξ|² ≤ (r − u)s ≤ w v·ξ − r.
Completing the square: |ξ − w v/(2(r−u))|² ≤ (w² − 4r(r − u))/(4(r−u)²) = δ²/(4(r−u)²), since
w² − 4r(r−u) = 1 − u² − 4r² + 4ru = 1 − (2r − u)² = δ². Hence ξ·D ≥ (g w − δ)/(2(r − u)) > 0, so Q·D > 0
and the first-pole constraint P x + (Q·D) y ≤ 1 is an upper line H₁ in the plane, with
H₁(1) = (1 − P)/(Q·D) = 1/(ξ·D) ≤ Y* = 2(r − u)/(g w − δ). Using g²w² − δ² = 4r(r−u) − (1−g²)w²,
Y* = (g w + δ)/(2r − (1 − g²)w²/(2(r − u))) (second expression; both are used, the smaller wins).

(b) Put H₂(x) = (1/r − u x)/(g w) (the pivot's line in this plane) and Z = x e + H₂(x) D, so n·Z = 1/r.
p = 2q₁ − e has |p|² = 4|q₁|² − 4q₁·e + 1 ≤ 1 and p·n = 2q₁·n − u ≥ 2r − u > 0. Write Z = n/r + Z⊥,
|Z⊥|² = |Z|² − 1/r². Then p·Z ≥ c/r − √(1 − c²)|Z⊥| with c = p·n; this is increasing in c ≥ 0, so
p·Z ≥ (2r − u)/r − δ|Z⊥|, and 2q₁·Z = p·Z + x ≥ x + 2 − u/r − δ|Z⊥|. Hence q₁·Z ≥ 1 (Z on or above
H₁, i.e. H₁(x) ≤ H₂(x), since Q·D > 0) as soon as x − u/r ≥ δ|Z⊥|. The identity
w²(|Z|² − 1/r²) = (x − u/r)² + (g⁻² − 1)(1/r − u x)² (expand: both sides minus (1/r − ux)²/g² equal
w²(x² − 1/r²)) turns this, for x ≥ u/r and 1/r − ux ≥ 0, into (w² − δ²)(x − u/r)² ≥
δ²(1 − g²)g⁻²(1/r − ux)², i.e. x − u/r ≥ η(1/r − ux), η = δ√(1−g²)/(g√(w² − δ²)), i.e.
x ≥ x* = (u + η)/(r(1 + uη)) (≥ u/r). For x ≤ 1, 1/r − ux ≥ 1/r − u > 0 (r ≤ (1+u)/2 < 1/u).

(c) Choose x₀ ∈ [x*, 1) and Y ∈ [Y*, H₂(1)). H₁ is affine, H₁(x₀) ≤ H₂(x₀) and H₁(1) ≤ Y, so H₁ lies
below the chord from (x₀, H₂(x₀)) to (1, Y): the triangle Δ with vertices (x₀, H₂(x₀)), (1, H₂(1)),
(1, Y) lies in {q₁·X ≥ 1} (convexity), i.e. outside K except for its boundary: (ii).

(d) *Own side* (D = a, the own pivot's transverse direction, g = 1, η = 0, x* = u/r; F = x + t y):
Δ ⊂ {y ≥ 0} since Y > 0 and H₂ > 0 on [0, 1]; Δ ⊂ 𝒯₀ (x ≤ 1, below the own line, F > 0); the cut 𝒞
lies in y < 0. *Opposite side* (D = −a, the other arm's second pivot and its first pole,
g = b·D = −γ > 0, local coordinate y' = −y, local form x − t y'): H₂ is the other pivot's line, so
Δ lies below it, i.e. in the complement of 𝒞; Δ ⊂ {y' ≥ 0} = {y ≤ 0} ⊂ {y ≤ H(x)} (H > 0 on
[0, 1]); x ≤ 1; and F ≥ 0 on Δ needs the vertex values A = x₀ − tH₂(x₀), B = 1 − tH₂(1), C = 1 − tY
≥ 0: x − tH₂(x) is increasing (u ≥ 0) and C > B, so it suffices that A ≥ 0, i.e.
x₀ ≥ t/(r(g w + t u)). This gives (i) and (iii); the two triangles lie on opposite sides of y = 0.

(e) Rounding (`fp_prep`): every quantity is bounded over the closed box separately, in the direction
that keeps each step valid: r − u ∈ [ρ₀/2 − u₁(1 − ρ₀/2), ρ₁/2 − u₀(1 − ρ₁/2)] and
2r − u ≥ ρ₀ − u₁(1 − ρ₀) (r = ρ(1+u)/2, coupled bounds, monotone since 0 ≤ ρ ≤ 1, u ≥ 0); δ upper
from (2r−u) lower; g w lower; Y* upper from (r−u) upper, (gw − δ) lower (first expression), or
numerator upper / denominator lower (second); η upper from δ upper, g lower and
√(4r(r−u)) lower; x* upper at (u₁, η_hi) over r_lo ((u+η)/(1+uη) increases in u and η when η < 1;
η_hi ≥ 1 suppresses the correction); H₂ lower/upper with outward rounding; A, B, C lower bounds
(clipped at 0 on the opposite side, valid because the true values are ≥ 0 by (d)). The correction
is suppressed (returns 0) whenever a hypothesis cannot be certified on the whole box
(u₀ < 0, (r − u)_lo ≤ 0, (2r−u)_lo ≤ 0, g_lo ≤ 0, (gw)_lo ≤ δ_hi, x₀ ≥ 1, Y ≥ H₂(1)_lo).

### C2. Predecessor correction for a third (or later) pivot (e25third.md:17-50, formula (2)), `tpk.PD`

Pivot q = r n, n = u e + w v (any sign of u, w > 0), predecessor p = a e + σ D + z (z ⊥ e, D),
with a ≥ B√(σ² + |z|²) (cot of the predecessor's polar angle ≥ B > 0); D transverse unit,
g = v·D > 0, h = w g, d = w√(1 − g²), V₃(x) = (1/r − ux)/h. Also 0 < a ≤ 1 (|p| ≤ 1).

(a) q·p ≥ |q|² gives r ≤ n·p = u a + w v·(σD + z) ≤ a u + h σ + d|z| (write v = gD + √(1−g²)v⊥).
(b) If x₀ ∈ [0, 1) and r x₀ ≥ u + d/B, then r > u + d/B, and σ > 0: otherwise
r ≤ a u + d|z| ≤ a(u + d/B) (|z| ≤ a/B) ≤ max(u + d/B, 0) < r. So V₂(x) = (1 − a x)/σ is an upper line.
(c) For x ≥ (u + d/B)/r: r(1 − a x) ≤ hσ + a(u + d/B − r x) ≤ hσ − Bσ(r x − u − d/B) (a ≥ Bσ),
so V₂(x) ≤ (h + B u + d)/r − B x =: ℓ(x).
(d) Y ≥ max(ℓ(1), 0); d₀ ≤ V₃(1) − Y, d₀ > 0; the difference V₃ − ℓ is affine with slope
B − u/h ≤ L, so V₃(x₀) − ℓ(x₀) ≥ d₀ − L(1 − x₀) ≥ 0 if x₀ ≥ 1 − d₀/L (L > 0; nothing needed if L ≤ 0).
So with x₀ ≥ max(0, (u + d/B)/r, 1 − d₀/L), x₀ < 1: V₂(x₀) ≤ V₃(x₀), V₂(1) ≤ Y < V₃(1), and as in
C1(c) the triangle (x₀, V₃(x₀)), (1, V₃(1)), (1, Y) lies in {p·X ≥ 1}.
(e) Sides: own side g = 1 (d = 0); opposite side D = −a, g = −γ, and A = x₀ − tV₃(x₀) ≥ 0 needs
h + t u > 0 (then x − tV₃(x) is increasing) and x₀ ≥ t/(r(h + t u)). Y ≥ 0 (clipped) keeps the own
triangle in y ≥ 0 and the opposite one in y ≤ 0, so the disjointness argument of C1(d) applies
verbatim (V₃ > 0 on [0, 1] because 1/r − u x > 0 there whenever the baseline M is defined).

### C3. Inclined section with predecessor triangles (c26four.md:38-109; l22right.md:108-129)

Orthonormal e, D, E; pivots a = c'D + s'E, b' = −c'D + s'E (c' = √((1−γ)/2) > 0, s' = √((1+γ)/2));
section Z = X(e + αE) + Y D, α ≥ 0, F = X. *M:* the root gives X ≤ 1; pivot A gives
Y ≤ H_A(X) = (1/r − dX)/(wc') − αs'X/c', pivot B gives Y ≥ −H_B(X); the width is at most
((1−X)J + XK)₊/c', J = 1/(rw) + 1/(Rz), K = (1/r − d)/w + (1/R − f)/z − 2αs', and
12∫₀¹X²((1−X)J + XK₊)/c' = (J + 3K₊)/c'. *N:* rays P = −x(e + αE) + yD, |P|² = (1+α²)x² + y²,
n_A·P = −x(d + αws') + ywc', n_B·P = −x(f + αzs') − yzc'; the fan sum with F = X. Both sides use
the same plane coordinates (X, Y), so the area factor cancels.
*Triangle on A's side* (predecessor p = P e + Q, P ≥ B|Q|, |Q| ≤ A; 0 ≤ u < r, r > u + A s'w,
B w > u). Q·D > 0: otherwise p·n ≤ P u + w s' Q·E ≤ u + A s' w < r. For any Z in the plane,
Z − n/r = (X − u/r)e + (hD + αXE − (w/r)v) gives p·Z ≥ p·n/r + P(X − u/r) − |Q|·N,
N = |hD + αXE − (w/r)v|; since p·n ≥ r and P ≥ B|Q|, N ≤ B(X − u/r) implies p·Z ≥ 1.
At X = 1: N² = (h − wc'/r)² + (α − ws'/r)², so every h ≥ Y = (c'w − √(B²(r−u)² − (αr − s'w)²))/r
in the admissible interval has p·Z ≥ 1, and the predecessor line at X = 1 is ≤ Y (larger Y allowed).
At h = H_A(X), Δ = rX − u: the components of r(hD + αXE) − wv along v and along −s'D + c'E are
−uΔ/w and (E₀Δ − D₀)/c' (E₀ = α + s'u/w, D₀ = s'w − αu; direct substitution of H_A), so
r²N² = u²Δ²/w² + (E₀Δ − D₀)²/c², and N ≤ B(X − u/r) ⇔ |D₀ − E₀Δ| ≤ FΔ, F = c'√(B² − u²/w²),
which holds for Δ ≥ max(0, D₀/(F + E₀), −D₀/(F − E₀)) when F > E₀ (E₀ ≥ 0). With x₀ = (u + Δ*)/r < 1,
0 ≤ Y < H_A(1) and H_B(1) ≥ 0, the triangle (x₀, H_A(x₀)), (1, H_A(1)), (1, Y) lies in the strip
(above −H_B ≤ 0 ≤ Y), in X ∈ [0, 1], outside K; F = X has vertex values x₀, 1, 1, so it removes
(1 − x₀)(H_A(1) − Y)(x₀² + 2x₀ + 3). B's triangle is the mirror image (D → −D) in Y ≤ 0.
Data: for a third/fourth pivot whose predecessor has cosine ≥ W: B ≤ W/√(1−W²), A ≥ √(1−W²)
(|Q| = r_prev sin θ_prev ≤ √(1−W²)); for a second pivot (predecessor q₁ in the ball [0, e]):
A = 1/2 and B = √(P₀/(1−P₀)), P₀ = (1 + u z − w√(1−z²))/2 ≤ P, z = 2r − u (d = 2q₁ − e has |d| ≤ 1,
d·n ≥ z; minimise u(d·n) + w(d·n⊥) over a = d·n ≥ z, |d| ≤ 1: increasing in a for u ≥ 0), and
|Q|² ≤ P(1 − P) ⇒ P ≥ B|Q|.

### C4. Rotated planes and the azimuth limiter (l22right.md:37-63, 97-106)

Rotated plane X e + Y D, D = C a + √(1−C²) a⊥, a⊥ ⊥ e, a, oriented so b'·a⊥ ≥ 0. Then n_A·(xe + yD) =
d x + (wC) y and n_B·(xe + yD) = f x + z κ y, κ = γC + √(1−γ²)√(1−C²) ∈ [κ_lo, κ_hi] (each term bounded
separately). This is the meridian test with own transverse coefficient wC (M formula with w → wC)
and other coefficient z κ, including the opposite cut when κ < 0; no first-pole correction.
`plane_test(..., rot=(Cn, Cd))` passes C·y (rounded up) to the own arc and w_lo·C to the M formula.
*Azimuth limiter:* if the second transverse directions satisfy v₂ᴬ·v₂ᴮ ≥ 0 and the pivot dot
product γ ≤ h < 0, the pivots' transverse directions are ≥ arccos h apart, the second ones ≤ π/2
apart, so their own-arm turns sum to δ ≥ arccos h − π/2 (cos δ = √(1 − h²)). A third pivot whose
transverse dot product with its own second direction is ≤ C ≥ 0 has
r ≤ r₂ cos∠(n₃, n₂) ≤ max_{W ≤ t ≤ 1} (1+t)/2 · (t d + √(1−t²) C √(1−d²))₊ (second pole of cosine
t ≥ W and radius ≤ (1+t)/2). For one third pivot C = cos δ; for two, C = 1 always, and for each split
λ ∈ {1/2, 1/4, 3/4} one of δ_A ≥ λδ, δ_B ≥ (1−λ)δ holds, so the box is excluded if both radius bounds
(C = cos λδ, cos(1−λ)δ, upper bounds by half-angle formulas and cos 3x = 4c³ − 3c) exclude.
`rad_bound_up` bounds the maximum over 32 pieces of t (factor at the top end, u t at the end
maximising it, the radical at the bottom end).

### C5. Own-meridian first-pole correction for any sign of u (c17angles.md:20-99), `tpk.FP2`

Own meridian Z = X e + Y a (a the own pivot's transverse direction), second pole q₂ = r n,
n = u e + w a, w > 0, any sign of u, r > max(u, 0). First pole q₁ = P e + S′a + (⊥ part).
(a) |q₁|² ≤ q₁·e gives (2P − 1)² + 4S′² ≤ 1, so 0 ≤ P ≤ 1; q₁·q₂ ≥ r² gives uP + wS′ ≥ r.
Since r − uP ≥ r − max(u, 0) > 0, S′ ≥ (r − uP)/w > 0 and, for X ≤ 1 (so 1 − PX ≥ 0), the
first-pole line is H₁(X) = (1 − PX)/S′ ≤ w(1 − PX)/(r − uP).
(b) d/dP [(1 − PX)/(r − uP)] = (u − rX)/(r − uP)² ≤ 0 for X ≥ u/r, so for any 0 ≤ p ≤ P with
r − pu > 0: H₁(X) ≤ ℓ(X) := w(1 − pX)/(r − pu) on [u/r, 1].
(c) Lower bound for P: d = 2q₁ − e has |d| ≤ 1 and d·n ≥ 2r − u = z > 0. Write d = α n + β m + (rest),
m the unit vector in span(e, n) ⊥ n with e = u n − w m; then α ≥ z, α² + β² ≤ 1 and
d·e = uα − wβ ≥ uα − w√(1 − α²). Termwise, with α ∈ [z, 1]: uα ≥ u z if u ≥ 0 and uα ≥ u if u < 0;
−w√(1 − α²) ≥ −w√(1 − z²). So P = (1 + d·e)/2 ≥ P₀ = (1 + (u z or u) − w√(1 − z²))/2, and p =
max(P₀, 0) ≤ P (P ≥ 0 by (a)). (The termwise bound is what the code uses: `uz = c0·z_lo` if u ≥ 0 on
the box, else `uz = c0`; it does not need the minimiser.)
(d) ℓ(u/r) = w/r = H₂(u/r) with H₂(X) = (1/r − uX)/w the own pivot's line. Both are affine, so if
ℓ(1) ≤ Y < H₂(1) then ℓ ≤ H₂ on [u/r, 1], and for x₀ = max(0, u/r) (rounded up, x₀ < 1) the
triangle (x₀, H₂(x₀)), (1, H₂(1)), (1, Y) lies in {q₁·X ≥ 1} as in C1(c). Y = w(1 − p)/(r − pu) ≥ 0,
so the triangle lies in y ≥ 0, x ∈ [0, 1], below the own line: (i)–(iii) as in C1(d), own side only.
(e) Rounding: z_lo = ρ₀ − u₁(1 − ρ₀) (z = ρ − u(1 − ρ) with r = ρ(1 + u)/2 is decreasing in u and
increasing in ρ); w upper in Y's numerator, r − pu lower in its denominator (−pu ≥ −p·max(u₁, 0));
H₂(1) lower. The correction is suppressed unless w_lo > 0, r_lo > u₁, z_lo > 0, (r − pu)_lo > 0,
x₀ < 1 and Y < H₂(1)_lo.

### C6. Fifth-direction support bound with per-ray owners (c27four.md:105-178), `tpk5`

Pivot q_j = r_j n_j of index j on one arm, k = 5 − j ≥ 1 (used: j = 4, k = 1 for the marked
fourth pivot; j = 2, k = 3 for the other arm's second pivot). δ₅ = ∠(n_j, n₅), a = cos(δ₅/k).
(a) *Lengths.* Each step q_{i+1}·q_i ≥ |q_{i+1}|² > 0 gives |q_{i+1}| ≤ |q_i| cos t_i with turn
t_i = ∠(q_i, q_{i+1}) ∈ [0, π/2). Σ t_i ≥ δ₅ (spherical triangle inequality), and log cos is concave
and decreasing on [0, π/2), so ∏ cos t_i ≤ cos^k(δ₅/k): |q₅| ≤ r_j a^k. For k = 1, δ₅ < π/2 so
a ∈ [0, 1]; for k = 3, δ₅/3 ≤ π/3 so a ∈ [1/2, 1]; T_k is increasing on these ranges and C = cos δ₅
= T_k(a). (c27four.md:107-123.)
(b) *Supports.* For a unit V with z = n_j·V = cos θ: the poles q_j, …, q₄ satisfy q_i·V ≤ r_j G_k(z)
(the equal-turn estimate used for the basic bound; k = 1: q₄·V = r₄ z). q₆ lies in the ball with
diameter [0, q₅] (q₆·q₅ ≥ |q₆|²), which also contains q₅; its support is |q₅|(1 + cos∠(n₅, V))/2, and
∠(n₅, V) ≥ |θ − δ₅|. So max_{i ≥ j} q_i·V ≤ r_j max(G_k(z), a^k(1 + cos(θ − δ₅))/2) =: r_j f_δ(z).
(c) *Intervals.* For a ∈ [a₀, a₁] (δ₅ ∈ [δ_lo, δ_hi], C₀ = T_k(a₀) = cos δ_hi, C₁ = T_k(a₁)):
f(z) ≤ g(z) := max(G_k(z), a₁^k(1 + m(z))/2), m(z) = max_{δ ∈ [δ_lo, δ_hi]} cos(θ − δ), i.e. m = 1 for
z ∈ [C₀, C₁], m = C₀z + √(1−C₀²)√(1−z²) for z < C₀ (decreasing in C for C ≥ z, so a lower C₀ is
safe), and for z > C₁ the second term is ≤ a₁^k = G_k(C₁) ≤ G_k(z), so g = G_k(z).
*Monotonicity in z:* g is increasing (second term increasing up to C₁, then G_k dominates and is
increasing; c27four.md:139-141), so an upper bound of z may be inserted.
*Perspective:* for a ray P with n_j·P ≤ x and |P| ≤ E, the bound |P| g(n_j·P/|P|) ≤ E g(x/E):
E·G_k(x/E) is increasing in E (nonnegative tangent intercepts; also used by the basic bound), and
E(1 + C x/E + √(1−C²)√(1 − x²/E²)) = E + Cx + √(1−C²)√(E² − x²) is increasing in E
(c27four.md:142-146). The rounding is outward throughout (`Fifth.unit_bound`, `ref_sup`).
(d) *Gain without a product over the two arms* (c27four.md:148-178). On each fan ray i of the
inclined section the basic radial lower bound is λ_i = 1/max(early, s_A, s_B) (lam cap as in tpk).
The owner of ray i is the arm with the larger basic suffix bound (any choice is valid). For an
a-interval I of the owner, λ'_i(I) = 1/max(early, min(s_own, refined_own(I)), s_other) is a valid
radial lower bound whenever the owner's a lies in I (the other arm's support is still ≤ s_other).
The fan sum is N(λ) = Σ d_i λ_iλ_{i+1}(λ_i²X_i² + λ_iλ_{i+1}X_iX_{i+1} + λ_{i+1}²X_{i+1}²), a polynomial
with nonnegative coefficients, so for λ' ≥ λ: N(λ') ≥ N(λ) + Σ_i (λ'_i − λ_i) ∂_iN(λ), and
(λ'_i − λ_i)∂_iN = Σ_{pairs ∋ i} d (λ'_i − λ_i) λ_o (3m_i² + 2m_im_o + m_o²) with m = λX ≥ 0
(c27four.md:161-172). This sum splits by owner, so for the true a_A ∈ I_A, a_B ∈ I_B:
N ≥ N(λ) + min_{I_A} G_A(I_A) + min_{I_B} G_B(I_B) — the two minima are taken separately and
added (c27four.md:173-178). Each term is rounded down. The test is still the strict N > 8M with
the unchanged M of C3.
Checks: `fifthcheck.py` (random chains; k = 1, 2, 3: 0 violations; bad variants a₀^k for k = 1 and
"drop G_k" for k = 1, 3 fail), `fifthgain.py` (the linearised owner gains never exceed the exact
recomputation over all interval pairs; gains ×3 fails).

### C7 (implemented, not used in any reported run): stronger second-pivot triangle (c27four.md:61-103)

`tpk5.incl_prep2`, switched on only by `cov4b.py --tri2`. The scans showed that C6 with more
inclined slopes closes the hole without it, so per plan it was not certified or used.
*Search shortcuts (do not affect soundness):* the gains are attempted only if 8M − N < N/16
(`SKIP_FRAC`; skipping a test can only leave a box open), and the interval loop of the second arm
stops as soon as min_A + (running min_B) is below 8M − N + 1 (the running minimum can only
decrease, so the attempt would fail anyway).

## Ties and closed boxes

* Hypothesis boxes are closed rational boxes; contrary hypotheses are written with the claimed strict
  inequality negated (≤ / ≥), so the boundary of each claim is inside the box that is excluded:
  e23bound ρ = 2r/(1+u) ≤ 4/5 (claim > 4/5); c22low u₂ ≤ 1/10 (claim > 1/10); e25third
  r₃/G₃(u₃) ≤ 4/5; c26/c27 upper end u₃ ≥ W; l22right v₂ᴬ·v₂ᴮ ≥ 0; c17angles u₂ ≤ .1 or ρ ≤ .833334;
  c17both u₂ ≤ 0; c17high u₂ ≥ .999 on both arms.
* Input ranges that come from earlier results enter as closed boxes containing the earlier strict
  range (for example ρ ≥ .701754 from e17prefix, γ ≤ .7 from c18proof, γ ≤ 0 from l22right in e23m2).
  This only enlarges what is excluded.
* Every exclusion is a strict integer comparison of certified bounds: the moment test needs a lower
  bound of N − 8M that is > 0; the prefix, turn, radius and limiter rules need a certified strict
  violation (for example `57 q₁ < 20(1 + v₀)` excludes only if every point of the box has 57R < 20(1+v));
  the axial rule needs `3·sup < 1` strictly for every pivot. A zero gap is not an exclusion.
* Boundary contact counts as unstable: the moment lemma N ≤ 8M is used with ties allowed (N = 8M is not
  excluded), and a body that touches a face in a single point is treated like any other body.
* A cover fails if a box needs a split below the width limit (`--minw`, default 10⁻⁷ absolute) or the
  node budget runs out. Every PASS log asserts nodes + 1 = 2·leaves.
* The corrections C1–C5 are suppressed (contribute 0) whenever one of their hypotheses cannot be
  certified on the whole closed box. A suppressed correction never makes a test weaker than lf66c's.

## Weighting note

lf66c's `cover` splits the side of largest width relative to the initial box. That is valid but
over-splits narrow coordinates (ρ ranges of width .1): on the e23m2 seed-2 sample it used 36,256 nodes
against 3,670 with the archive's absolute-width rule. All lf66d runs use the absolute rule
(`absolute=True`; `--relw` restores lf66c's). A first full e23m2 run with relative splitting was
stopped after 6.9M nodes and 3 h without a failure; it and two runs killed by a machine restart
(c26up at 5.7M nodes, c27up at 3.0M, both without a failure) are not part of this delivery.
`chk_e23m2_sample_*` record the sample comparison.


## Remaining

* Item 4: close c26up_g0 and c27up_g0a/g0b (moved to GCP Rust cov4b). Everything else of item 4 is
  closed here: c26up_g1–g7, c27up_g0c, g1–g7.
* Item 6: e17prefix (needs the e17proof global argument), c18proof, a17joint and l22quarter stay A; the
  c17 covers were not run here.
* The inputs E of items 1–3 and 5 are the dependencies listed in the verdict table.
