# f14lean: the F_min = 14 reduction chain in Lean 4

Lean 4.36.0. The core uses Std. The real-number wrapper requires Mathlib.

## The top theorem

```lean
structure Setting (facets : Body → Nat) (Mono : Body → Prop) (n : Nat)
    (Adm : (Fin (n+2) → V3 R) → (Fin (n+2) → Fin (n+2)) → Prop) : Prop where
  up  : ∃ K, Mono K ∧ facets K = n + 3                                  -- UP
  low : ∀ K, Mono K → n + 2 ≤ facets K                                  -- L12
  br  : ∀ K, Mono K → facets K = n + 2 → ∃ b p, Adm b p ∧ LinksGeOne b p -- BR + CEN

theorem fmin_eq_14 (hlub : Complete R) {facets : Body → Nat} {Mono : Body → Prop}
    (Adm : (Fin 13 → V3 R) → (Fin 13 → Fin 13) → Prop) (S : Setting facets Mono 11 Adm)
    (hNT : ∀ b p, Adm b p → Nonthin (15129 : R) b (ch b) (pa b p))
    (hRES : ∀ b p, Adm b p → LinksGeOne b p → Flattenable b p) :
    FMin facets Mono 14
```

with `LinksGeOne b p := ∀ i, |b_i|² ≤ b_i·b_{p(i)}`, `Flattenable b p := ∃ M, StrictIn M ∧ ¬ PSD M`
and `FMin facets Mono m := (∃ K, Mono K ∧ facets K = m) ∧ ∀ K, Mono K → m ≤ facets K`.
Over ℝ: `fmin_eq_14_real` (no `hlub`). Variants: `fmin_eq_14_of_thin` (TH instead of NONTHIN)
and `fmin_eq_14_of_L4` (L4ALL; no TH, no completeness).

| hypothesis | node | status |
|---|---|---|
| `hRES` | RES, in the bridge frame | **open, the only one** |
| `hNT` | NT = NONTHIN, `c2 = 123²` | **inherited, credited**; NONTHIN → `Nonthin` is an informal bridge, judged routine (REVIEW §1.1; written out in the `Nonthin` docstring) |
| `S.low` | L12 | **inherited, credited** |
| `S.br` | BR + CEN | CEN **inherited, credited**; BR an **informal bridge**, judged routine (REVIEW B3) |
| `S.up` | UP | rational certificate **kernel-checked** (`UP.Witness14.cert`); the step certificate → body is the informal `CertBridge` (`F14/UpBridge.lean`) |
| `hTH` (`fmin_eq_14_of_thin` only) | TH | closed by `hNT` via `thin_of_nonthin` |
| `hL4` (`fmin_eq_14_of_L4` only) | L4ALL | open, stronger than RES |
| `Adm`, `Mono`, `facets` | centring, boundedness, genuine facets, trees; bodies, stability | **opaque**, not defined in Lean. `hRES` needs no GL-invariance of `Adm`; `hNT`'s bridge does |
| `hlub` | completeness of R | discharged over ℝ (`complete_real`); false over ℚ, so the Std top theorems are empty there and the ℝ wrappers are the real statements |

## Route variants (`F14/Variant.lean`)

Merged from `../consistency/Variant.lean` (import changed from `F14` to `F14.Top`; otherwise
verbatim). Same `Setting`; X13 supplied directly instead of through NONTHIN + RES.

```lean
theorem fmin_eq_14_of_x13 (Adm) (S : Setting facets Mono 11 Adm)
    (hX13 : ∀ b p, Adm b p → LinksGeOne b p → ¬ HasWitness b p) : FMin facets Mono 14
theorem fmin_eq_14_of_no13 (hup : ∃ K, Mono K ∧ facets K = 14)
    (hlow : ∀ K, Mono K → 13 ≤ facets K) (h13 : ∀ K, Mono K → facets K ≠ 13) : FMin facets Mono 14
theorem fmin_eq_14_either (hlub : Complete R) (Adm) (S : Setting facets Mono 11 Adm)
    (h : (hNT ∧ hRES) ∨ hX13) : FMin facets Mono 14
```

`hX13` is the preprint route's 13-facet hypothesis under boundary contact unstable (audit record
item 45); it is **open** in the same sense as `hRES`, resting on the preprint for the three live
arms. `fmin_eq_14_of_no13` needs neither `Adm` nor BR.

## UP certificate (`F14/UpCert.lean`, `F14/UpWitness14.lean`, `F14/UpBridge.lean`)

From `../uplean/` (see its README for the predicate, the data and the bridge). `UP.Cert d` is a
finite exact statement (planes, vertices with exact incidence, convex faces, closed surface,
exact centroid by cone volumes, residual signs), and `UP.Witness14.cert : UP.Cert
UP.Witness14.data` is checked by the kernel with `decide +kernel` (Paper A's witness).
**Labelled corollaries, bridge as a hypothesis:** `CertBridge facets Mono := ∀ d, UP.Cert d → ∃ K,
Mono K ∧ facets K = 14` is informal (opaque `Mono`, `facets`); `up_of_cert`, `setting_of_cert`,
`fmin_eq_14_of_x13_cert`, `fmin_eq_14_of_no13_cert`, `fmin_eq_14_either_cert`, `fmin_eq_14_cert`
take `hB : CertBridge facets Mono` in place of `S.up`. So UP becomes "kernel-checked certificate
+ one informal bridge" instead of "exact computation outside Lean".
## Layout (one module per DAG layer)

| Module | Content | Lines | Build (s, one worker) |
|---|---|---|---|
| `F14/Basic.lean` | `V3`, `S3`, forms, PSD/PD, Sylvester's easy direction, coercivity, `perturb`, `small_eps`, `Complete` | 311 | 3.1 |
| `F14/Defs.lean` | contact convention; `u`, `AllLinks`, `InP` (P̄), `StrictIn` (int P̄), `ThinMetric`, `Thin`, `Thin2`, `ch`, `pa`, `LinksGeOne`, `HasWitness`, `Flattenable`, `WitnessKind`, `linkT`, `smu`, `L4`, `Nonthin` (with the NONTHIN bridge); ratio lemmas; row-level bridge | 200 | 0.7 |
| `F14/Cone.lean` | ray and segment endpoints; **Lemma C″**; `not_witness_of_thin`; `cone_dichotomy`; `orbit_dichotomy`; `exists_flat_iff` | 193 | 1.4 |
| `F14/Thin.lean` | rank-two perturbation, `thin_of_thin2`; `exists_flat_of_thinMetric`; `inflate`; **E1**; **N1** | 195 | 1.6 |
| `F14/L4.lean` | trace pairing, LDLᵀ identity, `inner_pos`, `L4.dual`, `not_witness_of_L4` | 96 | 0.9 |
| `F14/Chain.lean` | kinds, **CERT**, **X13 ⟺ TH ∧ RES**, `x13_of_thin`, `x13_of_nonthin` | 82 | 0.3 |
| `F14/Top.lean` | `FMin`, `Setting`, `lower_of_x13`, `fmin_eq_of_x13`, `fmin_eq_14`, `_of_thin`, `_of_L4` | 109 | 0.3 |
| `F14/Variant.lean` | `fmin_eq_14_of_x13`, `fmin_eq_14_of_no13`, `fmin_eq_14_either` | 58 | see `verify.log` |
| `F14/UpCert.lean` | `UP.Data`, `UP.Cert`, `UP.CertStrict`, `UP.residual`, `UP.centroidQ` | — | see `verify.log` |
| `F14/UpWitness14.lean` | Paper A's witness data; `cert`, `certStrict`, `residual_spec`, `centroidQ_eq`, `centroid_eq` | — | see `verify.log` |
| `F14/UpBridge.lean` | `CertBridge`; `up_of_cert`, `setting_of_cert`, `fmin_eq_14_*_cert` | — | see `verify.log` |
| `F14/Example.lean` | non-vacuity over ℚ | 162 | 0.8 |
| `F14.lean` | root: imports all | 19 | 0.2 |
| `real/F14Real.lean` | `complete_real`, `lemma_C2_real`, `x13_iff_real`, `fmin_eq_14_real`, `fmin_eq_14_of_thin_real` | 50 | 9.9 with the 9 Std modules (lake) |

Import order = DAG order: Basic → Defs → {Cone, Thin, L4} → Chain → Top → Example.

| | Std lines | ℝ lines | public theorems | Std build | ℝ build |
|---|---|---|---|---|---|
| before review (`0f7e0314`) | 1,221 | 54 | 83 | 9.8 s (this session; 8.7–11.4 s in the old log) | 12.0–19.3 s (old log, load-dependent) |
| after review | 1,367 | 50 | 96 | 8.3–9.4 s | 9.8–9.9 s |

The growth is new content (CERT, X13 ⟺ TH ∧ RES, the kinds, flattening, `Setting`/`FMin`) and
the wider example module; `Cone` is shorter despite gaining `exists_flat_iff`.

## How to build

```
export ELAN_HOME=<elan dir>; export PATH=$ELAN_HOME/bin:$PATH      # Lean 4.36.0
python3 -IBS research/closeout/paths/f14lean/verify.py              # Std layer, no Mathlib
python3 -IBS research/closeout/paths/f14lean/verify.py --real       # + ℝ wrapper
python3 -IBS research/closeout/paths/f14lean/verify.py --tamper     # fault injection
```

`verify.py` (stdlib only, any cwd) copies the sources to a fresh temp dir, rejects forbidden
tokens, compiles every module with `lean -j1` in DAG order, fails on any warning (so the unused
variable linter is enforced) or error, prints `#print axioms` for every public theorem plus a
fixed list of main theorems (missing ⇒ fail), and checks them against the standard three.
`--real` builds a temp lake project whose `.lake/packages` is a symlink to the existing cache
`../cpp_lean/real/.lake/packages` (or `real/.lake/packages` if present); it passes
`--no-cache` and never downloads. The only diagnostic it filters is Lake's advisory that Mathlib
is designed for the module system (the Std library is not a `module`, so `F14Real` cannot be one).
Interactive ℝ builds: `ln -s ../../cpp_lean/real/.lake/packages real/.lake/packages`, then
`lake build` in `real/` (both gitignored).

Tamper results (`--tamper`): `sorry` (caught by the token scan; with the scan off, by the
"declaration uses sorry" warning), a new `axiom` used by a theorem with the scan off (caught by the
axiom check: `F14.cheat`), an unused hypothesis (linter warning), a renamed main theorem (missing
axiom report), `set_option maxHeartbeats 0` (token scan). All six rejected.

## Statement fidelity table

Notation: rows `b_i`, root `0`, `K = {X : b_i·X ≤ 1}` with centroid 0; parent map `p`;
`T_i = sym(b_i(b_i − b_{p(i)})ᵀ)`; `q_i(M) = b_iᵀMb_i`; link `r_i(M) = b_iᵀMb_{p(i)} / b_iᵀMb_i`;
`P̄(b) = {M : ⟨M,T_i⟩ ≤ 0 ∀i}`, `int P̄(b) = {M : ⟨M,T_i⟩ < 0 ∀i}`. In Lean a link is a pair
`(x, y) = (b_i, b_{p(i)})` and `u M x y = xᵀMy − xᵀMx = −⟨M,T_i⟩`. "Gap" lists every difference
I know of between the Lean statement and the informal one.

| Lean | node | Informal statement | Gap |
|---|---|---|---|
| `lemma_C2` | C2 | M0 ∈ P̄ ∩ PD, M1 ∈ int P̄ not PSD ⇒ some (1 − t)M0 + tM1, 0 < t < 1, is a thin metric | `Complete R` (discharged over ℝ). Any index set, any pairs: nothing about trees or centring. The old form (N ∈ K(b) not NSD, point M0 − tN) is the same statement with M1 = −N rescaled. |
| `cone_dichotomy`, `orbit_dichotomy` | structure of P̄ | segment walk with M1 ∈ P̄; under TH, P̄ ∩ PD = ∅ or int P̄ ⊆ PSD | Second disjunct is "int P̄ ⊆ PSD" (cpp corrections (a), (b)); vacuous when int P̄ = ∅. |
| `StrictIn`, `WitnessKind`, `flattenable_iff_cpp`, `flattenable_iff_not_witnessKind`, `exists_flat_iff` | kinds of `paths/cpp` | CPP = int P̄ ≠ ∅ ∧ P̄ ⊄ PSD; WITNESS = int P̄ ≠ ∅ ∧ P̄ ⊆ PSD | none. ZERO and DEGENERATE have no Lean name; both are `¬ ∃ M, StrictIn M`. |
| `HasWitness` | — | P̄ ∩ PD ≠ ∅ ("has a witness metric") | none; renamed from `Witness` to avoid the clash with the WITNESS kind (`ex1` has a witness metric and is CPP kind). |
| `allLinks_iff`, `hasWitness_iff` | conventions | ratio forms | `hasWitness_iff` needs nonzero child rows (Lean's `0/0 = 0`); the definitions are division-free. |
| `ThinMetric`, `Thin`, `Thin2` (`hTH`) | TH | no PSD M of rank exactly 2 with q_i > 0 and ⟨M,T_i⟩ < 0 ∀i | None for the strict form. Rank exactly 2 = `Singular ∧ RankGe2`. The board's "links ≥ 1" form (PROOF_MAP I2) is not what is formalised or used. |
| `rank_two_perturb`, `thin_of_thin2` | C2 (rank-two part) | Thin2 ⇒ Thin | Needs one link; always true in use. |
| `exists_flat_of_thinMetric`, `flattenable_of_thinMetric`, `flattenable_iff_not_thin` | CERT | on a witness orbit, C″ certificate ⟺ thin metric | none; the backward half needs neither witness nor completeness. |
| `thin_of_no_witness`, `thin_of_x13` | E1 | X13 ⇒ TH | none |
| `x13_iff` | X13 | ¬W ⟺ TH ∧ RES | Per orbit, any `Fin (n+2)` row array and any map p. |
| `Nonthin` (`hNT`), `thin_of_nonthin` | NT, N1 | NONTHIN: a centred 13-facet body with exactly one stable facet has W > 1/123 | **Informal bridge, routine** (REVIEW §1.1, four steps in the `Nonthin` docstring): linear image M^{−1/2}K is centred with 13 facets and links r_i(M) > 1, hence exactly one stable facet under either convention; NONTHIN on its rows, evaluated on the unit eigenvector, squared, is `Nonthin` verbatim, strict, same 13 rows. Weaker than NONTHIN (eigen-directions only). Needs GL-invariance of `Adm`. No orbit is exhibited where `Nonthin` holds together with a witness metric (that would be a quantitative thin theorem). |
| `Flattenable`, `hRES` | RES | for admissible (b,p) with links ≥ 1 at I: int P̄(b) ⊄ PSD | none beyond opaque `Adm`. By the contact convention it includes "int P̄ ≠ ∅" (the DEGENERATE clause). |
| `L4`, `L4.dual`, `not_witness_of_L4`, `hL4` | ALT / L4ALL | μ ≥ 0, Σ μ_i T_i ≻ 0 ⇒ no witness | Matrix form with T_i exact (`inner_linkT`). Not re-checked: whether fat/scale's S_V(μ) is this full matrix or a compression. |
| `LinksGeOne`, `hasWitness_of_rows`, `Setting.br` | BR + CEN | a monostable 13-facet body has rows b and a tree p ∈ {4+8, 5+7, 6+6} with b_i·b_{p(i)} ≥ \|b_i\|² | Row condition exact; Lean derives `HasWitness` (M0 = I). Geometry (polytope ↔ rows, centroid, parent existence and acyclicity, CEN) is in the hypothesis. Boundary contact blocked (≥), matching REFERENCE §2. |
| `Setting.low`, `Setting.up`, `FMin` | L12, UP, T | — | `FMin … 14` is "min = 14". |
| `lower_of_x13`, `fmin_eq_of_x13` | T (assembly) | L_{≤n+1} + BR + X13 at n+2 ⇒ n+3 ≤ facets; with UP, F_min = n+3 | Any facet count; X13 asked only in the bridge frame. |
| `fmin_eq_14`, `_of_thin`, `_of_L4`, `*_real` | T | F_min = 14 | Conditional as in the hypothesis table. |

