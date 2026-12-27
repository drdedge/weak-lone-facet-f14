# Audit of nonstrict13: Lemmas Z, W and A

> **About this note.** A working review, kept as the record of a check. Commit names refer to the development history,
> not to this repository, and the readers under `research/f13_final` are not part of this release. Where the note calls
> something open or taken as stated, the current status is the one in `../publish_ready/CLAIMS_LEDGER.md`.
> `FIX_zero_rows.md` and `walltime_exact.py` are not in this release. `../thm61/PROOF.md`, Theorem 9.1, states Lemma Z with its proof.

Audited: the notes and scripts of `../nonstrict13`, in the version of 18 December 2026: its README, `FIX_zero_rows.md`,
`STRICT_core.md` P8, `walltime_exact.py` and its log. All of it was read as text. None of its code was run or
imported. The preprint (Zenodo 10.5281/zenodo.25196536) was read as untrusted text, pages 2–3,
10–14 and 16–19. Labels: **E** = exact computation replayed here; **P** = proof checked here by
hand; **A** = taken from the paper or from nonstrict13 without re-derivation.

## Verdicts

1. **Lemma Z (zero rows by a frame-only limit): the proof is correct (P).**
   - Every step was checked against the paper's own statement of Theorem 6.1 (p. 12), whose only
     frame hypothesis is b_j ≠ 0. No gap found.
   - It is the paper's §6.6 "Parallel facets" (p. 14) made explicit. Lemma Z adds cutoffs that
     differ by side, the unassigned-row form for zero rows, and a reflection clause.
   - It is conditional on two things it does not prove:
     - Theorem 6.1 itself, for frames without zero rows (**A**: our own re-proof left the p_σ bound,
       Lemma 6.3 and Section 6.6 as A);
     - the paper's certificate meeting (Z1)–(Z3) cell by cell, and having the mirrored records the
       reflection clause needs. Those are claims about the authors' programs (**A**), and
       nonstrict13 lists them as open (its Section 5, items 2–5).
2. **Lemma W (wall times forced by the angular envelope): correct (P), numbers replayed (E).**
   - The proof is one application of the paper's Lemma 2.3, which the paper states for weak
     comparisons q_j·q_{j−1} ≥ |q_j|² (p. 3).
   - An independent exact replay confirms every wall time in nonstrict13's table, and each one
     clears its cutoff strictly (`walltime_lflib.py`, below). It uses our own interval arithmetic
     and C_k bound (lflib), our own box split and our own choice of h.
   - Prefix poles (walls ≥ 5.65) and pivots (never zero rows) are confirmed in exact rationals
     with a closed-form bound (P, E).
   - The domains (pivot cotangent ranges, z ranges) and the cutoffs (2.32, 2.14λ, 2.25κ, the
     4+8 L_8 table) are the paper's (**A**). Lemma W is only as good as those.
3. **Lemma A (the activity bonus is never used on the live arms): parts (a) and (b) confirmed
   from the paper's text (P); part (c), the code trace, not repeated (A).**
   - (6.11) is stated only for f_i which are a minimum of affine functions of t and ℓ (p. 13).
   - §8.1 defines the mixed trial row as (1 − ℓ)I − vt, plus ℓΔ on an unassigned side, for
     0 ≤ Δ ≤ I − H_i* (p. 18): no ℓy term.
   - §6.6 says that a bonus from activity would need its own justification (p. 14). The
     paper itself does not claim that the bonus survives the frame limit.
   - The code trace was not repeated in this audit.
4. **Scope.** These lemmas only remove the zero-row (parallel-row) hypothesis from the paper's Theorem 6.1.
   What the lower bound rests on besides is listed in the claims ledger.

## Lemma Z: what was checked

Statement and proof: nonstrict13 `FIX_zero_rows.md` §2 (the README repeats it in short form).
Checked against the paper's Theorem 6.1 (p. 12), §6.2–6.3 (pp. 11–13) and §6.5–6.6 (p. 14).

| Step | Claim | Check |
|---|---|---|
| 1 | In frame K_n = K + ε_nE no row is zero; nonzero rows keep their ends; H_j^n → ∞ on zero rows | P. Needs only q_j·E ≠ 0 on zero rows. |
| 2 | Theorem 6.1 applies in frame n | P. The paper states it "in linear coordinates" for any centred polytope with b_j ≠ 0 (p. 11–12); no orthonormality is needed. |
| 2 | Limit references are nonzero rows and minimise H over them | P. Each end has a nonzero row because the section is bounded; the inequality H_{j_i}^n ≤ H_k^n passes to the limit. |
| 2 | The limit choice is covered by the certificate | P, given that the certificate enumerates every sign map of the non-reference rows (A for the programs). |
| 2 | Reflection E_3 → −E_3 | P. It flips every side label at once; a certificate that is symmetric in σ then supplies the record. Whether the records for the mirrored labelling exist is A (nonstrict13 open item 5). |
| 3 | The contracted trial (t, ℓ) → (ρt, ℓ) is a trial | P. dμ = 24tℓ dt dℓ scales by ρ², so ranks, the y_i, paths and fibre order are unchanged. |
| 3 | N_σ^n may include zero rows assigned to σ | P. §6.2 allows "any further rows". |
| 4a | M_n → M, N_n → N | P. Chords along K_n converge except at the two ends of the projection, and they are uniformly bounded. |
| 4b, 4c | Axis bounds | P. On [0, T) a zero row's axis row tends to +∞ when T ≤ t_j; the endpoint is a null set. The dominating function uses the reference rows. |
| 4d | Zero rows do not lower the trial minimum | P. Own side: ((1 − ℓ) + tu_j)H^n ≥ (1 − ρ)(1 − ℓ)H^n against a reference row ≤ C(1 − ℓ). Other side: (1 + tu_j)H^n − ℓH* ≥ (1 − ρ)H^n − C. At ℓ = 1 the domain forces t = 0. |
| 4e, 5 | ρ → 1, then the score limit | P. F decreases in both arguments; G(a) = (3/16)(2 − a)²₊(1 + 3/a² + 2/a³)² decreases on (0, 2]; the score is continuous for m, b, n_σ > 0. |

Remarks.
- nonstrict13 (STRICT_core rows 17 and 59, README step 5) presents P8 and Lemma Z as replacing
  `sec:parallel`, "in the paper needed only for the root at τ = 0". The paper's §6.6 is in fact
  stated for every original zero row, with the cutoffs (6.14), retention on both sides and the
  same ρ contraction. What Lemma Z adds is:
  - side-dependent cutoffs (needed for the 4+8 sign one and the 5+7 axis on the omitting sign);
  - the unassigned-row form (Z3);
  - the reflection clause.
  The credit and the wording should say so. This does not affect validity.
- The activity bonus stays excluded. Lemma Z, P8 and the paper's §6.6 all say that it does not
  pass to the limit.

## Lemma W: what was checked

- **Statement (P).** If q is m − 1 ≥ 1 weak steps after a pivot q_0 = r_0 n_0 and q·K = 0, then
  −q·J ≤ r_0|X_h| C_m(n_0·X_h/|X_h|) for every h, with X_h = −J + hK.
- **Proof (P).** q·X_h = −q·J because q·K = 0. Lemma 2.3 with v = X_h gives the bound. X_h ≠ 0.
- **Pivot length (P).** r_0 ≤ C_i(n_0·e) for a pivot at chain position i, by the angular proof of
  Lemma 2.3 along its own direction (the paper's k_i = C_i(d_i)/r_i ≥ 1, p. 18). Lengths are in
  units of k ≥ 1, so every cutoff that is constant or scales by a length knot ≤ k is met
  (nonstrict13's units argument, checked).
- **Frame (P, re-derived).** n = (b, ±c, s)/g with g = √(1 + b²), J = e + βs w, K = D − τJ.
  - X_h = −(1 + hτ)J + hD and |X_h|² = (1 + hτ)²(1 + β²z) + h², since J ⟂ D.
  - n·X_h = (−(1 + hτ)(b + βz) ± hc)/g.
  - This agrees with nonstrict13's `F_box`.
- **Envelope orders (P).** Pole j on a path with pivot at position i is j − i steps after it, so
  m = j − i + 1. That gives:

  | Arm | Pole, from pivot (order) |
  |---|---|
  | 6+6 | pole 6 from pivot 2 (5), from pivot 3 (4) |
  | 5+7 | L_7 (6/5), L_6 (5/4), S_5 (4/3) |
  | 4+8 | L_8 (7/6), L_7 (6/5), L_6 (5/4), S_4 (3/2) |

  Shallower poles are covered because C_k is nondecreasing in k. All orders match nonstrict13.
- **6+6 short arm.** nonstrict13 computes the long arm only and appeals to symmetry. Here both
  sides are computed directly and agree (E).

**Certificate (E): `walltime_lflib.py`, log `walltime_lflib.log`.**
- Every (b, z) box is bounded above exactly:
  - r ≤ C_i at the upper b;
  - |X_h| and the cosine by outward-rounded intervals;
  - C_m by lflib's integer Chebyshev bound.
- h is chosen per box by a float search, then fixed to a dyadic. Any h is valid.
- Boxes are halved, up to 4 times, until they clear their cutoff. All 25 cutoff intervals clear;
  exit 0 in a few seconds on 10 workers.

**Comparison values (E): `walltime_lflib.py 10 grid`, log `walltime_lflib_grid.log`.** Boxes of
width .0025 in b and zmax/20 in z, each refined (up to 3 halvings) until its exact bound is within
5e-4 of the least float value at its centre and corners.

| Arm, pole (pivot, order), b range | Cutoff | Wall ≥, ours | Wall ≥, nonstrict13 |
|---|---|---|---|
| 6+6 pole 6 (pivot 2, 5), L and S | 2.32 | 2.36493 | 2.35741 |
| 6+6 pole 6 (pivot 3, 4), L and S | 2.32 | 2.36658 | 2.36145 |
| 5+7 L_7 (L_2, 6) | 2.14 λ | 2.14739 | 2.14729 |
| 5+7 L_7 (L_3, 5), b ≤ .8 | 2.14 λ | 2.14786 | 2.14780 |
| 5+7 L_7 (L_3, 5), b ≥ .8 | 2.32 | 2.32965 | 2.32945 |
| 5+7 L_6 (L_2, 5) / (L_3, 4) | 2.32 | 2.46927 / 2.47022 | 2.45794 / 2.46322 |
| 5+7 S_5 (S_2, 4) / (S_3, 3) | 2.32 | 2.74979 / 2.80887 | 2.73806 / 2.79920 |
| 4+8 L_8 (L_2, 7), b ∈ [.10, .20] | 2.25 | 2.30708 | 2.30709 |
| [.20, .30] | 2.19 | 2.21407 | 2.21408 |
| [.30, .40] | 2.145 | 2.14622 | 2.14624 |
| [.40, .50] | 2.09 | 2.09844 | 2.09846 |
| [.50, .60] | 2.06 | 2.06636 | 2.06638 |
| [.60, .70] | 2.04 | 2.04631 | 2.04634 |
| [.70, .895] | 2.03 | 2.03125 | 2.03130 |
| 4+8 L_8 (L_3, 6) | 2.026 | 2.03186 | 2.03189 |
| 4+8 L_7 (L_2, 6) / (L_3, 5) | 2.25 κ | 2.26082 / 2.26268 | 2.26088 / 2.25646 |
| 4+8 L_6 (L_2, 5) / (L_3, 4) | 2.32 | 2.61859 / 2.62376 | 2.60544 / 2.61629 |
| 4+8 S_4 (S_2, 3) / (S_3, 2) | 2.32 | 3.47552 / 6.01755 | 3.46002 / 5.96939 |

- The two independent exact bounds agree to within 1e-4 on every thin case.
- Elsewhere ours is higher because the boxes are finer. Both are valid lower bounds.
- The two thinnest margins are confirmed: +0.00122 (4+8 L_8, b ∈ [.30, .40], against 2.145)
  and +0.00125 (b ∈ [.70, .895], against 2.03).
- Run time is 439 s on 10 workers.

**Prefix poles and pivots (P, E): `walltime_lflib.py extras`, log `walltime_extras.log`.**
- **Child of e.** −q·J ≤ (|J| − 1)/2.
- **Grandchild.** −q·J ≤ (|J|²/4 + β√z/2)/2, from −p·J + |p||J| ≤ |J| cos φ (1 − cos(φ + δ)) with
  tan δ = β√z. This closed form is ours; nonstrict13 maximised numerically. It is slightly weaker
  and still far above every cutoff:

  | Arm | Grandchild wall ≥ | nonstrict13 |
  |---|---|---|
  | 6+6 | 6.778 | 6.90 |
  | 5+7 | 5.847 | 6.00 |
  | 4+8 | 5.652 | 5.81 |

  The child walls are 537, 140 and 112.
- **Pivots.** g n·K = ±c − τ(b + βz) keeps its sign on the whole pivot domain:
  - long arm ≥ .9708 / .8368 / .7629;
  - short arm ≤ −.9708 / −.9529 / −.9365.

## Lemma A: what was checked

| Part | Claim | Check |
|---|---|---|
| (a) | A y-dependent row cannot enter the integration-by-parts form | P, from (6.11) (p. 13): it requires f_i to be a minimum of affine functions of t, ℓ alone. |
| (b) | The arms text uses only rows (1 − ℓ)I − vt + ℓΔ with Δ ≤ I − H_i* | P for the paper's own text, §8.1 (p. 18). nonstrict13 also cites `synarms.tex` and `arms.tex` lines, which are not in the paper PDF and were not read here (A). |
| (c) | The programs never add an ℓy term | A. This is nonstrict13's read-only trace of the authors' code; not repeated. |

Since the bonus term is nonnegative, a certificate that never adds it needs no activity
hypothesis. That is how Lemma Z can then be applied.

## Reproduce

Stdlib python3, with `../lonefacet_reproof/lflib.py`. Run from a temporary directory:

```
cd /tmp
python3 -IBS <repo>/research/closeout/paths/nonstrict13_audit/walltime_lflib.py 10
python3 -IBS <repo>/research/closeout/paths/nonstrict13_audit/walltime_lflib.py extras
python3 -IBS <repo>/research/closeout/paths/nonstrict13_audit/walltime_lflib.py 10 grid
```

The first two are the certificate (exit 0 iff every bound clears). The third gives comparison
values only.
