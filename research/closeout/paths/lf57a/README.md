# lf57a: proof check of the three analytic inputs under lf57/lf57v (5+7, T7509)

This folder proof-checks the three inputs that `../lf57v/README.md:20-24` lists as still taken on trust (A).

Sources are K. Jiang, *The Lone Facet Theorem* (Zenodo 10.5281/zenodo.25196536):
- `Lone_Facet_sources.zip` (SHA-256 fe3381ae…);
- `proof-data.zip` (1896f8d1…).

Both were read as data only, with `zipfile`. No archive program was imported, compiled or run. `h39replay.py` was read as text, and our checker was written from the mathematics re-derived in PROOF.md §3.4, not from that program. Citations take the form `member:line [first 16 hex of SHA-256]`.

Labels:
- **E**: replayed exactly by our own code;
- **P**: proof-checked;
- **A**: taken as stated.

The full proofs are in **PROOF.md**.

## Verdicts

| # | Input | Verdict | Label | Evidence |
|---|---|---|---|---|
| 1 | **Lemma 4.6** (principles.tex:1609-1686 [d755717067d706e5], "Intermediate directions"), eqs. (4.18) turn1, (4.19) turn2 and (4.20) turn-dual, and its specialisation a:slopeformula (arms.tex:1186-1240 [4ad5da2d023ddf38]) | **P** | P (identities E) | Every step re-derived (PROOF §2). The exact Q(ρ) identities all pass: 7,318 leading minors, 7,318 stationarity checks, 4,232 E(X) checks and 34 slope-formula constant sets. 3,000 random weak chains with ~45 % ties: no violation. **The lemma is sharp:** 300 bent equal-turn chains attain equality with W ≠ 0. Controls: H × 1.01 fails 100/100; dropping the H⁻¹ term fails 90/200; θ > π/j fails 400/400. |
| 2 | **Angular envelope** (article/setup.tex:99-116 [c797c91c282ba9ec], Lemma 2.3) and the diameter-ball step bound | **P** | P (+E for the depth values) | Proof re-derived (PROOF §1). It holds with weak comparisons and with padding by ties. It is sharp (equal-turn chains, \|margin\| ≤ 5e-41). Depth values 1/8, 1/4, (11+5√5)/64 < 1733/5000: E. Diameter ball identity: E. 3,000 random weak chains: no violation. Controls: C_d instead of C_{d+1} fails 300/300; a tangent below cos(π/j) fails 300/300. |
| 3 | **5+7 domain reductions** (B₂ ≥ .8, b-ranges, k-ranges, z-range, turn counts j): l26cover.md [7ecd589bf4eae334], h39domain.md [a67699b06e2822dd], h40lower.md [37655920d8e97999] and what they cite | split, see the next table | — | — |

Item 3 by part:

| Part | Claim | Verdict | Label |
|---|---|---|---|
| 3a | Case split d₂^S ≤/≥ .8 and B₂^L ≤/≥ .8 (l26cover.md:7-16). This makes "B₂^L ≥ .8" a valid hypothesis wherever L3 records use it (V8 mode 4, V11, h39/h40). | **P** | P |
| 3b | Thresholds (cos ↔ cot) and containment of every reduced domain in the lf57 grids (A2, B2, A3+T3, BANDS, Z2, K) | **P** | E (`domain57.py` X1, X9) |
| 3c | Turn counts: L2 j ≤ 6, L3 ≤ 5, S2 ≤ 4, S3 ≤ 3 | **P** | P (X2) |
| 3d | h39domain.md: B₂^L ≥ 4/5 ⇒ a₃^L > .78, i.e. k_L3 < 50/39 | **P** (conditional on the A inputs in 3h) | P + E: our own exact replay of `h39cert.txt`, 253 boxes, combined gap ≥ .26713965 |
| 3e | h40lower.md: B₂^L ≥ 4/5 ⇒ B₃^L > −.14 | **P** (conditional on 3d and 3h) | P + E: analytic floor 1.06978 > 1.06940; exact replay of `h39angle.txt`, 182 boxes, gap ≥ 1.16328236 |
| 3f | l26eps57.md:15-19: d₃^L > −.40 ⇒ B₃^L > −.44 | **P** | P + E (X4) |
| 3g | l26short.md:15-17: d₃^S > −.089 ⇒ B₃^S > −.09 | **P** (given the radius theorem, A) | P + E (X5) |
| 3h | Computer-search theorems (listed below) | **not checked** | **A** |

The computer-search theorems in 3h are:
- e28angle (r > .77G short, r > .67G long);
- e28high (d₂^L > .10, d₂^S > .08, a > .78);
- c28four + c28extra (d₃^L < .86);
- l26azwide, l26eps57 and l26short (s < .28; d₃^S < .85).

**No GAP was found, and no fix is needed.** No lf57 record or certificate changes.

There are two wording notes. Neither affects validity.
1. Equation numbering. In principles.pdf, (4.18) is turn1, (4.19) is turn2 and (4.20) is turn-dual. arms.tex:67-73 confirms this. The pair "(4.19)–(4.20)" cited in lf57v is turn2 + turn-dual, which is exactly the pair a:slopeformula uses.
2. The long L2 range. arms.tex:1287 states [.10, .80], while l26cover.md:13 states the enclosing [.08, .8]. The lf57 grid starts at .100, which needs e28high's d₂^L > .10 (B > .100504). It should cite e28high rather than l26cover.

**Ties.**
- All three inputs use only weak comparisons q·p ≥ |q|², with padding by repeated vectors. A tie is allowed throughout, which matches "boundary contact counts as unstable".
- Every reduction is an impossibility proved with a strict margin on closed boxes. So it remains valid at the boundary, including at B₂ = .8 and d₂ = .8, where both cases apply.
- Nothing needs a strict comparison q·p > |q|².
- The general-position perturbation (setup.tex:37-71) is not used.
- See PROOF §3.7.

## 1. Lemma 4.6 and a:slopeformula (PROOF §2)

**Statement.**
- Hypotheses: a weak comparison chain q_0 … q_{j−1} with j ≥ 2; q_{j−1}·Y > 0; cut points 0 = t_0 < … < t_p = j; 0 < θ < π/j.
- Conclusions:
  - H is positive definite, and its leading minors are h^r sin(t_{r+1}θ)/Π sin(m_νθ);
  - (4.18) p(T^{1/p} − 1) ≤ d_j(n_0·n_p − c_j) − ½⟨W, HW⟩;
  - (4.19) T⁻¹ ≥ 1 − d_j(n_0·n_p − c_j) + ½⟨W, HW⟩;
  - (4.20) ½⟨W, HW⟩ ≥ Σz_i·X_i − ½Σ(H⁻¹)_{il} z_i·z_l whenever z_i ⊥ n_i.

**Proof check.** All 11 steps hold: [W] ten times and [R] once.
- The [R] step is the m_i = 1 segment. There C_1 is not concave, but the tangent is an identity because the scalar product is positive. The text says this at principles.tex:1605-1607.
- The concavity of C_m (product formula, paired roots) was re-derived.
- The minors, the stationarity of X and E(X) = d_j(n_0·n_p − c_j) (via Euler's identity) were re-derived, and checked exactly in Q(ρ), ρ² = 1 + h².
- (4.20) follows by completing the square.

**Use in lf57.** a:slopeformula is p = 2 with t_1 = j − 2.
- P_0 = H_11 and R_0 = X_1, together with the constants P_0α_1, P_0β_1, d_jc_j and d_j: all exact.
- The hypothesis θ < π/j follows from jh < 6 and B_j > 0. lf57v's `ang.py` asserts both (:455, :458), along with |M_0| = 1 (:463), B_m > 0 for the conditional form (:485) and B(v) > 0 (`Bpos`).
- The orthogonality premise V ⊥ predecessor needs the predecessor to lie in the same orientation (arms.tex:1229-1234). That is part of the meaning of a table cell, which lf57 §3a lists as A. It is not re-checked here.

## 2. Angular envelope (PROOF §1)

**Statement.** If q_j·q_{j−1} ≥ |q_j|² (1 ≤ j ≤ d, d ≥ 1), and v, q_0 ≠ 0, then

  (v·q_d)₊ ≤ |v||q_0|C_{d+1}(v·q_0/(|v||q_0|)).

**Proof check.** Five steps, all [W]:
1. The left side is nonpositive, or every vector is nonzero.
2. Each length ratio is ≤ cos of its turn, and each turn lies in [0, π/2).
3. Multiplying, the left side is at most the product of the cosines.
4. The turns sum to at least ∠(q_0, v) (spherical triangle inequality).
5. Jensen on log cos.

**Uses in lf57:**
- a:envelope: r_i ≤ C_i(d_i), so k ≥ 1, and the support bound from a pivot;
- the radius factors r = C_2 = (1 + b/g)/2 and r = C_3 = u³ (V7);
- the guard rows (V9);
- the negative side of h39/h40.

The diameter ball (q → p ⇔ |q − p/2| ≤ |p|/2) gives:
- the first-pole bound (|Y| − t)/2;
- the enlarged balls 1.125, 1.17 and 1.301 (X7).

## 3. Domain reductions (PROOF §3)

What the records consume, and where it comes from (PROOF §3.1):

| Parameter | lf57 grid | Needed | Source and status |
|---|---|---|---|
| B₂^L (case ≤ .8) | [.100, .800] | B > .100504 | e28high (A) → converted exactly (E) |
| B₃^L (case B₂^L ≥ .8) | [−.140, 1.700] | B > −.14, B < 1.6853 | h40lower (P+E); c28four (A) |
| B₂^S (case d₂^S ≤ .8) | [.080, 1.334] | B > .080257, B ≤ 4/3 | e28high (A); case (P) |
| B₃^S (case d₂^S ≥ .8) | [−.090, 1.620] | (−.0894, 1.6136) | l26short: lower P+E, upper A |
| z = s² | [0, .08] | s < .28 | l26azwide/l26eps57/l26short (A) |
| k | [1.000, 1.285] | 1 ≤ k < 50/39 | envelope (P); e28high (A); h39domain (P+E) |
| j | L2 ≤ 6, L3 ≤ 5, S2 ≤ 4, S3 ≤ 3 | — | P |

**h39domain.md, re-derived (PROOF §3.4).**
- Section criterion: N ≤ 8M from the centroid. This is L12c in the ledger (P).
- Negative side:
  - the first poles lie in the diameter ball;
  - the second poles satisfy d₂ ≥ 4/√41;
  - from the pivot on, the envelope bound with the Chebyshev tangent;
  - interpolation in z (affine), in b (gm ≤ lin + |Δg||Δh|/4, and H'' ≤ 6) and in k (linear for a fixed chain);
  - reverse rows at −1.9.
- Positive side:
  - pivot row on [0, ρ], and the predecessor line on [ρ, 1];
  - for a short second pivot, the first pole through R = 2q_1 − e;
  - for a third pivot, the predecessor through the disk argument and Cauchy.
- We derived H_3'' = 4/(3g³u⁵) by hand. H_2'' = 6(g − b)²/g.
- `h39check.py` replays both certificate files with our own exact code:

| File | Branch (j) | Boxes | Least N − 8M (ours) | Archive |
|---|---|---|---|---|
| h39cert.txt [92ae2762c2abc71a] | long third (5) | 76 | −1.97857887 | −1.97858606 |
| | short second (4) | 134 | 2.24571852 | 2.24571805 |
| | short third (3) | 43 | 7.13609879 | 7.13609186 |
| | **combined** | 253 | **≥ .26713965 > 0** | .26713199 |
| h39angle.txt [fe1dbaaf2d7224d6] | long third (5) | 21 | 5.53341471 | 5.53341471 |
| | short second (4) | 118 | −4.37013236 | −4.37013312 |
| | short third (3) | 43 | 2.10315630 | 2.10314937 |
| | **combined** | 182 | **≥ 1.16328236 > 0** | 1.16328159 |

- In every branch the boxes are inside the domain, have disjoint interiors, and add up to the domain volume.
- The least negative-side row slack is 3.9e-7 (34,408 tests) for cert and 4.3e-7 (23,296 tests) for angle.
- The prefix checks give first-pole support ≤ .775 and second-pole support ≤ .98357, both < 1.
- The h40lower floor is ≥ 1.06978138 > 1.06940.
- Our values sit slightly above the archive's lower bounds, because we use finer square roots.
- Negative controls (`logs/h39_neg.log`) are run on both files: the tightest value raised above our own minimum, the tightest box's ordinates +1 % (clipped to the cap), one box dropped, and β = .62. All 8 fail.

**The rest of the glue, exact (`domain57.py`, 32 checks, all pass).**
- X3: the h40lower floor.
- X4: l26eps57's −.40, with bound ≤ .330404 < 1/3.
- X5: l26short's −.089, with ratio ≤ .769313 < .77.
- X6: e28high's fourth-pivot cut, ≤ .962145 < 1.
- X7: the enlarged balls.
- X8: the c28four/c28extra constants.
- X9: the k and z ranges.

The `--neg` run moves 12 thresholds past their true values, for example −.40 → −.38 (bound .342 > 1/3), −.089 → −.08 (ratio .776 > .77) and .78 → .82 (product 1.011 > 1). All 12 fail. In `--neg` mode the check labels still print the original thresholds.

## 4. What remains

The 5+7 inputs still on trust (A) are the six computer-search theorems behind the domain. Each is an exclusion by a section or moment test over adaptive box trees. As far as we read, the archive keeps only digests, counts and least margins for them, not per-box certificates. A replay would therefore have to rebuild the search with our own exact code, not check a stored certificate.

| Theorem | What lf57 needs from it | Size, per its own md | Estimate (clean room, exact) |
|---|---|---|---|
| e28angle (radius theorem) | r/G > .77 (S2, S3), > .67 (L2–L4): k ≤ 1.493 and the −.089 step | 3 tests × 2 methods; 132–237 radius leaves and 213–2,538 moment leaves each | 1–2 days, < 1 CPU-h |
| e28high (prefix theorem) | d₂^L > .10, d₂^S > .08, a > .78 (k < 50/39) | 10 pivot/failure boxes, up to 577k nodes (A2,B3 B3-ratio) | 3–4 days, 5–20 CPU-h |
| c28four + c28extra | d₃^L < .86 (B₃^L < 1.70) | c28extra alone 4.1M + 3.8M nodes, least gap 1 millionth | 3–5 days, 20–60 CPU-h (needs a compiled exact kernel) |
| l26azwide | s < .5 | small (2 methods) | 1 day |
| l26eps57 | s ∉ [.28, .5] for the S2 choice; d₃^L > −.40 (done here) | 1,083,320 + 1,045,895 moment boxes | 4–6 days, 20–50 CPU-h |
| l26short | d₃^S < .85, s < .28 for the S3 choice | 369,482 + 337,620 boxes | 3–4 days, 10–30 CPU-h |

Also outside this folder:
- the meaning of the lf57 table cells (lf57 §3a);
- the "some long pole has e·q ≤ −1/3" hypothesis (marks, ledger J14, P).

## Replay

Run from `/tmp`, on one core, with threads = 1.
- `P` is this folder, as an absolute path.
- `ZIP` is the path of proof-data.zip.
- `V` is a Python with mpmath (for `turncost.py` and `envelope.py`; `h39check.py` and `domain57.py` need only the standard library).

Each log ends in `rc=`.

```
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1; cd /tmp
python3 -IB $P/h39check.py $ZIP cert  > $P/logs/h39cert.log  2>&1; echo rc=$? >> $P/logs/h39cert.log    # ~4 s
python3 -IB $P/h39check.py $ZIP angle > $P/logs/h39angle.log 2>&1; echo rc=$? >> $P/logs/h39angle.log   # ~3 s
L=$P/logs/h39_neg.log; : > $L; for m in "cert val" "cert ord" "cert drop" "cert beta" "angle val" "angle ord" "angle drop" "angle beta"; do \
  set -- $m; echo "== h39check.py ZIP $1 --neg $2" >> $L; python3 -IB $P/h39check.py $ZIP $1 --neg $2 >> $L 2>&1; echo rc=$? >> $L; done
$V -BEs -I $P/turncost.py 3000 11 > $P/logs/turncost.log     2>&1; echo rc=$? >> $P/logs/turncost.log     # ~25 s
$V -BEs -I $P/turncost.py --neg   > $P/logs/turncost_neg.log 2>&1; echo rc=$? >> $P/logs/turncost_neg.log
$V -BEs -I $P/envelope.py 3000 5  > $P/logs/envelope.log     2>&1; echo rc=$? >> $P/logs/envelope.log     # ~5 s
$V -BEs -I $P/envelope.py --neg   > $P/logs/envelope_neg.log 2>&1; echo rc=$? >> $P/logs/envelope_neg.log
python3 -IB $P/domain57.py        > $P/logs/domain57.log     2>&1; echo rc=$? >> $P/logs/domain57.log
python3 -IB $P/domain57.py --neg  > $P/logs/domain57_neg.log 2>&1; echo rc=$? >> $P/logs/domain57_neg.log
cd $P && sha256sum -c SHA256SUMS
```

Expected results:
- the main runs end `rc=PASS` / `rc=0`;
- every `h39_neg.log` block ends `rc=FAIL` / `rc=1`;
- the `--neg` runs of the other three scripts end `rc=PASS (… rejected)`.

## Files

- `h39check.py`: our exact verifier of h39cert.txt and h39angle.txt (PROOF §3.4–3.5).
- `turncost.py`: Lemma 4.6. Exact identities in Q(ρ), random and equality chains, controls.
- `envelope.py`: the angular envelope. Exact depth values, the diameter-ball identity, random and equality chains, C_m concavity, the tangent, controls.
- `domain57.py`: exact glue of the domain reductions (X1–X9) and its controls.
- `PROOF.md`: full statements and proofs.
- `logs/`: one log per replay command.
- `SHA256SUMS`: hashes of every file here.
