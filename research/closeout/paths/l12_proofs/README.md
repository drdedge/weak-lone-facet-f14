# Track B (`L12b`): Self-Contained Analytic Proofs & Exact Verification

This folder closes claims-ledger item **`L12b`** by supplying self-contained analytic proofs ([PROOFS.md](PROOFS.md)) and an exact zero-float Python verifier ([verify_l12_proofs.py](verify_l12_proofs.py), receipt [verify.log](verify.log)) for the **four** `analytic step` (`\towrite`) items in `export/papers/thirteen-faces/paper.tex` (`lines 349, 382, 460, 490`) belonging to the twelve-label lower bound (`13 <= F_min`), plus full expansions of the compressed lemmas flagged in `export/papers/REVIEW/REVIEW_A.md` §2 and a weak-comparison / boundary-tie soundness audit (`L12e` consistency). (`paper.tex:591` defines the conditional `F = 13` hypotheses `CEN`, `NONTHIN`, `RES` and lies outside `L12b`.)

## Audit Outcome: Errors, Bugs, and Subtle Notes

**No mathematical errors, missing hypotheses, or unsound rounding bugs were found** in `export/papers/thirteen-faces/verify/F/twelve-cleanroom/{verify_twelve.py,independent_audit.py}` or in the bundled `programme/` verifiers (`split38`, `audit38`, `low`, `smallnorm`, `central`, `general`, `dp-audit`, `rounding.py`, `guard_probe.py`).

Nine subtle mathematical and implementation details were audited and confirmed sound:

1. **DFS pruning order in `shared` vs `shared_gain` on nonconvex cap vectors** (`verify_twelve.py:448-459` vs `independent_audit.py:157-166`). The two implementations traverse the balanced slope decision tree in opposite orders without passing `max(ancestor_bound, child_bound)` down to children. On a nonconvex test vector (`N = 6`, checked in `verify_l12_proofs.py`), `shared` returned `294209457698901738` and `shared_gain` returned `261215414520768228`, while the ancestor-max tree minimum is `542188602887229936`. Both are valid, sound lower bounds (`0 <= gain_2 <= gain_1 <= exact_min`) because any `(alpha, beta)` entering a pruned branch already satisfies the ancestor's slope cut!
2. **Chebyshev comment indexing in `programme/rounding.py:25`.** The comment writes `U_{k-1}(w)` in standard Chebyshev indexing (`U_n^{std}(cos x) = sin((n+1)x)/sin x`), while the loop computes `U_k(w)` in the `U_0 = 0, U_1 = 1` indexing used in `PROOFS.md` §3.2. Because `T_k'(w) = k U_k(w)` and `|U_k(cos x)| <= k` in the `U_0 = 0, U_1 = 1` indexing, the code is exact (the Lipschitz bound `(k^2 b + k T) D^{k-1}` holds strictly).
3. **Two-terminal flooring deduction (sector vs ray).** Supermodularity loses at most `1` unit per *sector* (`2N` total), while both readers (`arc == 2` and `smallnorm`) deduct `len(rr) = 2N + 1` (one unit per *ray*), which is strictly more conservative by `1`.
4. **Legacy weighted slot expression** (`verify_twelve.py:231`). For sorted `a1 >= a2 >= a3 >= 0`, `(10 a1 + 10 a2 + 7 a3) - 9(a1 + a2 + a3) = a1 + a2 - 2 a3 >= 0`, so `min(a1 + a2 + a3, (10 a1 + 10 a2 + 7 a3) // 9) == a1 + a2 + a3`. The proof rests purely on the direct 3-slot inequality.
5. **Withdrawn unguarded `i = 3` radius rule.** Both readers enforce Claim 5.1's exact guard `b <= 3/4 or b(4b - 3)^2 <= c^2` (`verify_twelve.py:244`, `independent_audit.py:277`). Mutation control `M1` in `verify_l12_proofs.py` exhibits the exact counterexample to the withdrawn unguarded rule: `(c = 1/20, b = 9/10, m = 3/5)` fails the guard, falsely rejects `b = 9/10`, yet `a_2 = (12/25, 16/25)` of norm `p = 4/5` satisfies `e . a_2 = p(2p - 1) = 12/25` and `a_2 . u > 411/625 > 3/5 = m`.
6. **Boundary `g = 5000` in `T2743` (`proof47.py:41`, `audit47.py:100`).** Covered strictly in the closed cover of `[4096, 2P]` by taking a sequence `g_r ↓ 5000` inside a single closed leaf with upper endpoint `u > 5000`, which certifies the weaker threshold `0.72` (while `range2` covers `n <= 0.72`).
7. **Conditioned penultimate angle `j * rho` (`split38/verify.py:100-119`, `audit38/audit.py:106-124`).** Defined as the spherical angle `angle(u, a_7) in [0, pi]` (not the sum of edge turns), so the reverse triangle inequality `angle(a_7, -W) >= |gamma - j * rho|` holds on `j * rho > gamma` as well; alignment `lo * d <= T * c <= hi * d` sets `dot = T * d` explicitly.
8. **Rounding cushions in `general/verify.py:172,208` and `verify_twelve.py:222`.** In `general/verify.py`, negative dot overestimate is `< 3.53 < 16` (and `< 6` with reflected trig errors) and positive `Z` overestimate is `< 14.6 < 24`; in `verify_twelve.py:222`, `Z <= T^2` guarantees `(B_j - B/T) z_i <= 1/T`, covered by `+3` alongside `A_j` truncation and `isqrt`.
9. **Bundled vs research reader diff.** `export/papers/thirteen-faces/verify/F/twelve-cleanroom/{verify_twelve.py,independent_audit.py}` differ from `research/monostable-9-through-13/twelve-cleanroom/` solely by removal of control row 17 (leaving 16 controls); all analytic and finite-check code is identical.

## Verdict Table & Exact Scope of `verify_l12_proofs.py`

Labels: **P** = proved in full inline (hand derivation, zero repo-path-as-proof citations); **P modulo reader correspondence** = analytic lemmas proved in full, while finite-case specifications (`§§5–6`, `§3.4` `5+6` walk reader loops) depend on prose matching the verified cleanroom/programme code; **E** = exact zero-float rational/integer computation verified directly by `verify_l12_proofs.py`.

What `verify_l12_proofs.py` checks **directly** (`PASS [1]..[10]`):
- Analytic identities of `§§1–4`: layer-cake integrals, concrete centered `2D`/`3D` simplices and centered `3D` bipyramid saturating factor `8`, slot moments/cube/minus-plus-minus, Chebyshev `U_k`/`T_k` polynomials and **`257` evenly-spaced tangent bins per degree `k = 2..16`** across both readers, exact tridiagonal `M^{-1}` + Casorati + energy tables `i = 2..11`, rational angle chart / acute-splitting / sorted walk / `5+6` shear & error budgets, sector closed form / mixed partials / supermodularity / fan det / `shared` vs `shared_gain` + exact boundary tie on `v12["shared"]`.
- Tables, guards, and constants: `cuts`, `matches`/`admits`, `cannot_mark`/`possible`, Claim 5.1 (non-vacuous), moving-root `old_caps` & `55`/`64` caps, `T2551`/`T2743`/`T2923` baselines, fans, upper-root bin divisibility, `ranges.py` slice budgets, multiple-angle sines, and terminal tree shapes (`2551, 2743, 2923`).
- Enumeration, dispatch, and stream counts: both independent enumerations (`4,766` at `n = 12`, `12,486` at `n = 13`), full `4,766`-tree mutually exclusive dispatch (`3908/565/264/21/5/3`), and pre-order binary stream structure & leaf counts from raw files (`spines.json`, `extra.json`, `forks.json`, `lower.json`, `split38/stream-{2..5}-1.json`, patched `smallnorm/range{1,2,5}.json`, and `central/proof6.txt` via `central/fringe.py`).
- `12/12` genuine mathematical, reader, and data mutation controls (`M1..M12`).

What is **not re-executed** inside `verify_l12_proofs.py` (cross-checked against recorded receipts in `programme/logs/{primary,audit,rounding}.txt`):
- Full leaf-by-leaf box replays over all `4,766` trees (`export/papers/thirteen-faces/run.py --full`), exhaustive `8,192`-bin tangent sweep (`programme/rounding.py`), `T2551` short search (`4,605` leaves), `T2923` `upper.py` (`4,415` leaves) & `20`-slice ring (`21,112` leaves), and `10`-slice DP runs (minimum margins `7,584,894,407` and `118,534,423,046`).

### A. `paper.tex` `\towrite` items

| `paper.tex` line | Topic | `PROOFS.md` section | `verify_l12_proofs.py` check | Verdict |
|---:|---|---|---|---|
| 349 | Sorted walk simultaneous domination, tangents to `F_k` (`B = w^{k-1}/U_k`, `A = B U_{k-1}`), tridiagonal energy | §3.1–3.5 (Lem. 3.1–3.6) | `PASS [3]`, `PASS [4]`, `PASS [5]`, `M6`, `M12` | **P + E** (`5+6` reader walk: **P modulo reader correspondence**) |
| 382 | Signed sector comparison, exact four-corner accounting, mixed derivative `20 s(1-s) H^2/((1-s)x+sy)^6`, flooring deduction | §4.1–4.4 (Lem. 4.1–4.3) | `PASS [6]`, `M7/M8`, `M9` | **P + E** |
| 460 | Profile cover, two-variable spine boxes, tridiagonal energy, ancestor & side-branch scores, `i = 3` guard, moving root, two-anchor forks (`T1555, T4001, T4479`) | §5.1–5.5 (Claim 5.1) | `PASS [4]`, `PASS [7]`, `PASS [9]`, `M1`, `M5` | **P modulo reader correspondence + E** (analytic lemmas **P**) |
| 490 | Terminal trees `T2551` (`3+8`), `T2743` (`4+7`), `T2923` (`5+6`): crossings, switched plane, bands, angular walk, Bellman recurrence | §6.1–6.3 (Prop. 6.1, Lem. 6.2, Prop. 6.3–6.4) | `PASS [5]`, `PASS [8]`, `PASS [9]`, `M10`, `M11` | **P modulo reader correspondence + E** (analytic lemmas **P**) |
| 591 | Definitions of conditional `F = 13` hypotheses `CEN`, `NONTHIN`, `RES` | Noted out of scope (header) | — | **Out of `L12b` scope** (conditional `F = 13`) |

### B. `STATUS.md` rows

| `STATUS.md` row | Coverage in Track B | Verdict |
|---|---|---|
| Theorem 1: `13 <= F_min <= 14` | Analytic core in §1–§6 (`L12b`); finite `4,766` replay is `run.py --full`; upper witness is `verify/witness.py` | **P modulo reader correspondence + E** (analytic core closed) |
| Lemma (weak blockers), Lemma (padding) | §1 (Lem. 1.1–1.2); explicit no-truncation proof covering all `4 <= F < 12` | **P** |
| Lemma (contraction), Lemma (fibre integrals), Proposition (slots), Lemma (section, factor 8) | §2.1–2.4 (Lem. 2.1–2.2, Prop. 2.3, Lem. 2.4), fully self-contained; checked by `PASS [1]`, `PASS [2]`, `M2–M4` | **P + E** |
| Lemma (chain bound), Lemma (sector cost) + sorted-walk & tridiagonal-energy `analytic step` | §3.1–3.5, §4.1–4.4; checked by `PASS [3]–[6]` | **P + E** (`5+6` reader walk: **P modulo reader correspondence**) |
| Finite calculation: `4,766` rooted trees excluded | Enumeration completeness in §5.1; `4,766`/`12,486` counts, dispatch `Counter`, stream leaf counts, and absence of root leaves checked in `PASS [8]–[9]` (full box replay external via `run.py --full`) | **P modulo reader correspondence + E** (spec, counts & IDs) |
| Case arguments for the three terminal trees and first-stage tests (`analytic step`) | §5.2–5.5, §6.1–6.3; constants, slice joins, guards, and stream counts checked in `PASS [7]–[9]` | **P modulo reader correspondence + E** |
| Corollary `V >= 9`; mono-monostatic `F >= 13` | Follows immediately from `F_min >= 13` (outside analytic `analytic step` scope) | Already **P** |
| Near-miss values, conditional Lean prop, `F_min = 14`, 13-facet existence | Outside `L12b` (numerical / conditional `F = 13` / open) | Out of `L12b` scope |

### C. `REVIEW_A.md` §2 compressed proofs

| `REVIEW_A.md` §2 item | `PROOFS.md` section | `verify_l12_proofs.py` check | Verdict |
|---|---|---|---|
| Contraction `-K/3 ⊆ K` | §2.1 (Lem. 2.1, general `d` giving `-K/3` and `-B/2`) | `PASS [1]`, `M2` | **P + E** |
| Slots (`zeta_i in [0,1]`, `sum zeta_i <= 3`, `sum zeta_i a_i = -a_j`): "minus, plus, minus", fibre-integration convexity, `R'(0+)` | §2.2–2.3 (Lem. 2.2, Prop. 2.3; DCT proof of `-R'(0+) = 2 zeta_i`) | `PASS [2]`, `M3` | **P + E** |
| Central section, factor `8` (auxiliary planar body `R`, centring, homothety) | §2.4 (Lem. 2.4, citing Ball 1988 as classical background) | `PASS [1]`, `M4` | **P + E** |
| Radial/angular bounds, sorted walk | §3.1–3.5 (Lem. 3.1–3.6) | `PASS [3]–[5]`, `M6`, `M12` | **P + E** |
| Sector tests, four-corner comparison | §4.1–4.4 (Lem. 4.1–4.3) | `PASS [6]`, `M7/M8`, `M9` | **P + E** |
| Finite calculation specification (`4,766` trees, `T2551`, `T2743`, `T2923`) | §5.1–5.5, §6.1–6.3 (replacing all "supplement A/B/C" notes inline) | `PASS [7]–[9]`, `M1`, `M5`, `M10`, `M11` | **P modulo reader correspondence + E** |
| Weak comparisons / boundary ties (`L12e`) | §7 full audit table | `PASS [6]`, `M7/M8` | **P + E** |

## Reproduction

Run the exact verifier standalone from `/tmp` (Python 3.12+ stdlib only, zero floats, exits nonzero on failure or unexpected arguments):

```sh
python3 -IBS research/closeout/paths/l12_proofs/verify_l12_proofs.py
```

Verify file integrity:

```sh
cd research/closeout/paths/l12_proofs && sha256sum -c SHA256SUMS
```

*(Recorded run: `PASS [1]..[10]`, 12/12 negative/mutation controls caught, output saved verbatim in [verify.log](verify.log).)*
