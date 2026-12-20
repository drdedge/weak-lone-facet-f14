# MAPPING66: the archive's 6+6 records on the sandwich's bodies (T3a for 6+6)

**Result.** We have four 6+6 bodies. The two inside the hypotheses (B′_ε 6+6 I and II, strict trees)
lie in the records' first range. On both, the archive's records pass every check:
- m ≥ M and the b-bound n ≤ N, on each arm separately (exact);
- n_σ and l_σ of each arm's **own** entry (its grid point, pole-6 chord and pole-5 bit), summed over
  the two arms, against the body's exact N_σ and the exact trial value L_σ of the archive's own
  plan. This test is decisive. The smallest margins are +0.82% (B′_ε I) and +0.27% (B′_ε II).
  See "Decisive test" below; the necessary-only test of `map66.py` is kept above it.

The two kkt57 6+6 bodies are centred but have links below 1, so they are outside the hypotheses.
On them the records fail, as they must: the centred bodies have Φ_perf > 0, while the archive's
records claim Φ < 0. The failure is in m and n on both arms, the two components that use the
link hypothesis, and in the own entries' n_σ and l_σ (−2.9% and −4.0%). Tampered copies of the
records fail as expected; the decisive test resolves a tamper of 1% in n or l. **No INVALID record
was found on an in-hypothesis body.** Labels as in README: **E** exact, **N** floats, **A** taken from the
archive or the text.

Scripts: `map66.py` and `own66.py` (ours). Logs: `logs/map66/`, `logs/own66/`. They reuse, unchanged, our own record rebuild
(`../lf66/rec66.py`, `../lf66/sixw.py`, `../lfread/proto66.py`; 741/741 records bit for bit in
item 61) and the sandwich's bodies and true quantities (`../sandwich/sandwich.py`,
`../twosided/twosided_eval.py`). The archive is read as data only.

## Why a mapping was needed

`../sandwich/check_records.py` expects one record per *body*: whole-body (m, b, n±, l±) on a cell
in the sandwich's frame parameters. The archive stores 6+6 records per *arm* and per node
(s-band, b, κ), as a list of entries rather than one record. Before the two can be compared, five
conventions have to be matched. Each one is checked against the archive's text
(Lone_Facet_sources.zip, `article/synarms.tex`, read as data) or against our rebuild of its code.

## The mapping

**[M1] Frame and ends.** The frames are the same:
- root e with |e| = 1 and intercept 1;
- Y = (v_L + v_S)/2 and D = (v_L − v_S)/|v_L − v_S| at the two pivots;
- J = e + βY with β = .36, and K = D (τ = 0);
- s = |Y| = √z (synarms.tex:39-43; `sandwich.build_frame`).

The chord runs along K. A pole q belongs to the end ε = sign(q·K) (synarms.tex:51-58), which is
`twosided_eval.Rows.end`. End 1 (+D) is arm L and end 2 is arm S. Arm S's own frame flips D. The
sides σ are the out-of-plane assignment (the sign of the W = J × K slope), not the ends
(synarms.tex:57-60).

**[M2] Arm parameters.** Both use b = cot θ₂ = d/√(1 − d²). The κ conventions differ:
- the sandwich's k₂ = C₂(d)/r = (1 + d)/(2r) = g/(H(b) r), with g = √(1 + b²) and H = 2g²/(g + b);
- the archive's κ = g/(r P(b)) (synarms.tex:123-125), with P = `proto66.scale`, affine between the
  b-nodes, and P < H ≤ P + .001878 (item 61, R1).

So κ = k₂ · H/P, which is up to 0.12% larger. On B′_ε 6+6 I, k₂ = 1.006894 and κ = 1.008036.

**Correction to `../sandwich/README.md` §1:** it reads κ as 1 + b²/(rP). The text has
√(1 + b²)/(rP), and that is what the records use.

**[M3] Cells.**
- Records sit at nodes: 13 s-bands from 0 to .24, b = .10 to 1 in steps of .05, and κ ∈ {1, 1.018, 1.255}.
- A band's record holds on the whole band.
- Between nodes, the record is the bilinear interpolation in (b, κ) of the four corner records,
  entry by entry. The rows interpolate, so by concavity of the row minimum these values are what
  the archive asserts at the body (synarms.tex:92-98, Lemma records; **A**).

We rebuilt the six corner records used here: s-band [0, .05], b ∈ {.55, .60, .65}, κ ∈ {1, 1.018}.
Each one matches the stored n, Pareto count and sc (asserted).

**[M4] The four columns of an entry.** An entry (mask, j, grid id) carries the arm's (n, l) on its
own "+" sign and on its "−" sign (`rec66.py:215-219`):
- **Tip side.** The arm's sixth pole (its tip) is assigned to its own "−" sign.
- **j.** This is the *other* arm's tip bit on this arm's "+" sign.
- **Trial.** On each sign the trial is the sum of the two tip bits, a + b. The (a − b)(7, 4)
  transfers cancel when the two arms' records are added (synarms.tex:126-131).
- **Body orientation.** An arm's "−" is the body side that holds its tip under the physical
  assignment. A tip assigned to both sides allows both orientations.

**[M5] Whole body.** The Theorem 6.1 record of the body is the sum of the two arm records:
m = m_L + m_S, b = n_L + n_S, and n_σ, l_σ summed in body orientation. The scores are compared
before the addition, by convexity in the normalised records (synarms.tex:121-122, 134-136; **A**).

A valid record needs:
- m ≥ M and b ≤ N;
- n_σ ≤ N_σ under the physical assignment;
- l_σ ≤ L_σ(trial) ≤ M q_σ^{3/2} (Lemma 6.2).

Per arm, row validity also gives:
- m_arm ≥ M_arm = 12∫₀¹ x² h_i(x) dx;
- n_arm ≤ 12∫₀^2.13 t² h_i(−t) dt;

with h_i the signed ordinate of end i. Each of these is stronger than the corresponding sum.
Every candidate shear λ is tried.

## The test (`map66.py`)

| Check | Kind | Label |
|---|---|---|
| per arm: interpolated m ≥ M_arm, interpolated b-bound n ≤ N_arm[0, 2.13] | decisive | E, for the float-rounded body in its float frame; the interpolation convention is A |
| sums: m_L + m_S ≥ M, n_L + n_S ≤ N | decisive | E |
| n_σ, l_σ: is there a pair of entries (arm L, arm S) whose sum is ≤ (N₊, M q₊^{3/2}, N₋, M q₋^{3/2})? Run with the physical orientation and j, and also with any j | necessary only | N: q_σ and the physical assignment come from the sandwich's 4000-ray polygon (float) |

The n_σ and l_σ test is only necessary for two reasons:
- each entry's rows hold only for bodies whose fourth, fifth and sixth poles fall in that entry's
  grid cell, and pole 5's bit is set by its own position. We let every grid id and both pole-5 bits
  compete, instead of locating the body's own.
- Lemma 6.2's cap replaces the exact trial value.

It can show a record INVALID. It cannot prove one valid.

## Results

| Body | In hypotheses | Cell (s, b, κ) | m_arm − M_arm | N_arm − n_arm | Σm − M | N − Σn | n_σ, l_σ pair test (physical) | archive's per-arm bound at the body | Φ_perf | Verdict |
|---|---|---|---|---|---|---|---|---|---|---|
| B′_ε 6+6 I | yes | [0, .05], [.60, .65], [1, 1.018] | +0.0354 (both arms) | +1.094 (both) | +0.0709 | +2.189 | 772 feasible pairs, slack +1.07% | −8.03e-3 | −0.268 | **consistent** |
| B′_ε 6+6 II | yes | L [.60, .65], S [.55, .60] | +0.0346 / +0.0363 | +0.926 / +1.142 | +0.0708 | +2.069 | 1,693 pairs, slack +1.70% | −8.91e-3 / −7.39e-3 | −0.308 | **consistent** |
| kkt57 6+6 I | no (links −0.26%) | as B′_ε I | −0.0190 (both) | −0.123 (both) | −0.0379 | −0.121 | 0 pairs, slack −2.58% | −3.38e-3 | +0.053 | INVALID, as required |
| kkt57 6+6 II | no (links −0.30%) | as B′_ε II | −0.0269 / −0.0259 | −0.415 / −0.249 | −0.0528 | −0.541 | 0 pairs, slack −2.39% | −3.19e-3 / −2.45e-3 | +0.060 | INVALID, as required |

Slack is the best pair's smallest relative margin over the four targets. Letting j range freely
changes no result in the physical orientation. In the non-physical orientations, both kkt57 bodies
stay INVALID in all four. B′_ε I is infeasible in two of the three, and B′_ε II in one
(`logs/map66/map66.log`). So the orientation rule [M4] matters, and the physical one passes.

**Why kkt57 must fail.** kkt57 is centred, so any record valid on it scores ≥ Φ_perf > 0 (sandwich,
monotonicity and Lemma 6.2). The archive's interpolated record there scores < 0. So the records
cannot be valid on kkt57, and our test must report a failure. It does, in m (the positive budget)
and in n (row validity). Both of these use the link hypothesis, which kkt57 breaks by about 0.3%.
This positive control shows that the mapping has teeth.

## Controls (tampered records, `logs/map66/map66_ctl_*`)

| Tamper | B′_ε I | B′_ε II | Shows |
|---|---|---|---|
| m × 0.99 | m check FAILS (−4.5e-3); pair test unaffected | FAILS on both arms | the m check is live |
| n × 1.05 (n columns and b-bound) | b-bound FAILS; pair INVALID (−3.9%) | the same (−3.2%) | the n checks are live |
| l × 1.03 | still consistent (+0.66%) | consistent (+0.81%) | the l cap has about 4% of room |
| l × 1.06 | pair INVALID (−2.2%) | INVALID (−2.0%) | the l check is live, with about 5% resolution |
| l × 1.10 | INVALID (−6.0%) | INVALID (−5.9%) | |

## Decisive test (`own66.py`)

The two gaps above are closed. Each arm's own entry is located from the body, as the archive's text
prescribes (proof-data.zip `tmp/a24domain.md` §3 and `tmp/a23domain.md`, read as data):

**[M6] Grid point.** x₄ = −cot θ₄ and y = −cot θ₅ of the arm's poles 4 and 5 (polar angles from e).
The entry is the multilinear interpolation over the (X, Y) node grid of `proto66` (x clamped to
[−.45, 1.55], the archive's fourth-pole clamp). If y < 0 or y > 1.2, the front or rear tail rows are
used instead of the y-grid. These weights multiply the (b, κ) corner weights of [M3], as the text
says ("the weights of the b, k interpolation are multiplied").

**[M7] Pole-6 row.** The 17 ordinary rows are chords of the pole's height bounds at 18 times. If the
pole's true slope d₆ is at least the first chord's slope, the first chord is a valid lower bound;
if at most the last chord's, the last chord is. Otherwise every pair of adjacent chords whose
slopes bracket d₆ is mixed to slope d₆, through their common point. Every such choice is
sanctioned, and each is tried. If pole 6 is not on the arm's end, all 17 chords are allowed
(a virtual choice). The reference-atom rule (pole 6 as the end's reference row) is not
implemented; the script stops if it is needed. It was not needed.

**[M8] Pole-5 bit and plan.** Above y = .52, pole 5 cannot be the reference, and its bit is its
physical side: mask bit 1 set when pole 5 is on the arm's "+" sign. Orientation and j are as in
[M4]. The trial plan on a sign is the number of tips assigned to it, as the archive's columns use
(plan j on "+", 2 − j on "−").

Values are mixed at the level of the entries' (n, l), not of their rows. By concavity of the row
minimum the mix is at most the value at the mixed row, so it is the weaker claim. It is still
enough for the archive's argument: Theorem 6.1's score is convex in the record, so the mixed
entry's score is at most the record's sc.

**Exact trial value.** L_σ = L₁ + L₂ of the archive's plan on the body's exact rows: the cells of
`../lf66/sixw.py` with rank weights enclosed to 2⁻¹⁰⁰, the jump and top edges, and
`twosided_eval.int_t_min` and `edge_integral` on the exact row minimum. The enclosure is narrower
than 10⁻⁹. Cross-check: the archive's own node quadrature (`rec66.Quad` on `sixw.packed`) applied to
the same true rows comes out 0.03 to 0.07 below L_σ on every sign, as a lower-bound rule must.

| Check | Kind | Label |
|---|---|---|
| own entry: Σ n_σ ≤ N_σ and Σ l_σ ≤ L_σ(trial) on both signs, physical assignment | decisive | E for N_σ, L_σ and the entries; the shear λ and the assignment are N; [M6]–[M8] are A |

### Results

The cells are those of the table above. In every case pole 5 and pole 6 lie on their own arm's
end, pole 5 is above .52 and on the arm's "+" sign (bit 1), j = 1, and the plan is 1 on both signs.
Each body has exactly one sanctioned own pair.

| Body | Arm L: x₄, y, pole-6 rows | Arm S | targets (N₊, L₊, N₋, L₋) | own record (n₊, l₊, n₋, l₋) | margins | record score | true score | Verdict |
|---|---|---|---|---|---|---|---|---|
| B′_ε 6+6 I | .27410, .80189, chords 5–6 | the same | 67.1350, 64.3945, 67.1350, 64.3945 | 66.5845, 63.8276, 66.5845, 63.8276 | +0.82%, +0.88% | −0.0123 | −0.123 | **VALID** |
| B′_ε 6+6 II | .26222, .78594, chords 4–5 | .27801, .80860, chords 5–6 | 66.9772, 64.2065, 68.6945, 65.0027 | 66.7932, 63.8283, 66.4940, 63.9093 | +0.27%, +0.59%, +3.20%, +1.68% | −0.0166 | −0.148 | **VALID** |
| kkt57 6+6 I | as B′_ε I | as B′_ε I | 63.3122, 60.7054, 63.3122, 60.7054 | 65.1575, 62.4910, 65.1575, 62.4910 | −2.92%, −2.94% | −0.0082 | +0.193 | INVALID, as required |
| kkt57 6+6 II | as B′_ε II | as B′_ε II | 62.6599, 60.0380, 64.2314, 60.6644 | 65.1722, 62.3093, 64.9016, 62.4103 | −4.01%, −3.78%, −1.04%, −2.88% | −0.0131 | +0.218 | INVALID, as required |

"True score" is Theorem 6.1 with the body's exact M, N, N_σ and the archive's trial values L_σ. A
valid record must score at least this. On B′_ε it does (−0.012 ≥ −0.123). On the centred kkt57
bodies the true score is positive, so no record claiming a negative score can be valid there, and
the test duly finds the failure in every component. Both shear candidates give the same values.

### Controls (`logs/own66/own66_ctl_*`)

| Tamper | B′_ε I | B′_ε II |
|---|---|---|
| m × 0.99 | INVALID (m) | INVALID (m) |
| n × 1.005 | VALID (+0.32%) | INVALID (−0.22%) |
| n × 1.01 | INVALID (−0.17%) | INVALID (−0.72%) |
| n × 1.05 | INVALID (−4.1%; b also fails) | INVALID (−4.7%) |
| l × 1.005 | VALID (+0.38%) | VALID (+0.09%) |
| l × 1.01 | INVALID (−0.11%) | INVALID (−0.41%) |
| l × 1.03, 1.06, 1.10 | INVALID (−2.1%, −5.1%, −9.0%) | INVALID (−2.4%, −5.4%, −9.4%) |

Both kkt57 bodies are INVALID in every control. The flip points match the margins in the results
table, so each column of the test is live, with a resolution well under 1%.

## What this settles, and what it does not

- For 6+6 it answers item 50's question at B′_ε. The records that the archive uses at B′_ε's pivot
  data score −8·10⁻³ at the body (whole-body own entry −0.012). On B′_ε they are valid in every
  component: m, b, and the own entries' n_σ and l_σ against the exact N_σ and trial L_σ. Item 50
  had two explanations for the gap to the stated rules' +1.9: records that carry almost every
  row, or invalid records. On these bodies it is the first.
- The margins are thin: +0.27% on B′_ε II's n₊. That is about the size of the archive's own
  interpolation losses, which is what a tight certificate looks like, but it means a small error
  in [M6]–[M8] could change the verdict. The m and b checks have 0.9% and 3.8% of room.
- Only one cell region is tested: s ∈ [0, .05], b ∈ [.55, .65], κ ∈ [1, 1.018], with x₄ ≈ .27 and
  y ≈ .80. Our only strict-tree 6+6 bodies lie there. The tail rows, the x clamp, the pole-6
  reference atoms and the y ≤ .52 two-sided rule are not exercised.
- Floats enter only through the float-rounded bodies, the shear λ with its physical assignment,
  and the grid weights. Validity on two bodies is evidence for the 6+6 records, not a proof of the
  6+6 arm; the arm still rests on the archive's coverage argument (checked in item 63).
- More strict-tree 6+6 bodies across the other cells, and the a26 and a27 ranges, would widen the
  test.

## Run

From a temporary directory, with a Python that has numpy (here CPython 3.15.1 with numpy 2.5.5 in
a scratch venv outside the repository), Z = the verified proof-data.zip, P = research/closeout/paths:

```
python -IB -u P/lfcheck/map66.py Z P [--scale-m X | --scale-n X | --scale-l X] [--out FILE]
python -IB -u P/lfcheck/own66.py Z P [--scale-m X | --scale-n X | --scale-l X] [--out FILE]
```

`map66.py` takes about 100 s for the four bodies, including the six corner rebuilds; `own66.py`
about 20 s. Each control takes the same time.
