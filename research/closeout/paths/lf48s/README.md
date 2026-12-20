# lf48s: proof check of S48l (4+8 meridian semantics, kernel meaning, quadrature)

Scope: K. Jiang, *The Lone Facet Theorem*, 4+8 tree T7077, ledger row **S48l** (was A, no
agent). The three claims are those of the row and of lf48b §2 "What remains" items 1–3. The
full argument is in **PROOF.md**.

Sources were read as text only, with Python `zipfile`: `proof-data.zip` (`tmp/z41meridian.md`,
`z43integral.md`, `a43domain.md`, `z43radius.py`, `a51radius.py`, `z43weights.py`, `z41final.md`)
and `Lone_Facet_sources.zip` (`arms.tex` = **arms**, `principles.tex` = **pr**). Nothing from them
was executed, imported or compiled, and no code was copied. The scripts here use only our own code:
- `../lf48b/m41.py`, the meridian kernel port, imported unchanged;
- `../lf48/w48.py`, the first-calculation weights, imported unchanged.

Labels: **P** proved here; **E** exact computation by our code; **A** taken from the archive;
**C** credited in another ledger row.

## Verdicts

| claim | verdict |
|---|---|
| 1. Meridian box semantics | **P + E**. The S48k bounds are not needed. |
| 2. Kernel cell tests ⇒ meridian inequality | **P + E**, for a minimal sub-kernel of z41M that closes both boxes. |
| 3. Quadrature as a lower bound of the transport integral | **P + E**. |

**No GAP found.**

## G-table

| # | Item | Verdict | Label | Where |
|---|---|---|---|---|
| G1 | Cell variables → kernel coordinates: `d = b/√(1+b²)`, `a = 1/k`, `v_L·v_S = 2z − 1` | **P** | P; identity E (622 exact pairs) | PROOF §1.1; `sem48s` S1 |
| G2 | Kernel slot layout `[d_L, a_L, d_S, a_S, γ]`, codes 6/4/3 ↔ `C_7/C_3/C_2`, ball factor 1 or 9/8 | **P** | P (our port = archive log, lf48b C1d) | PROOF §1.2; `sem48s` S4 |
| G3 | Hole cells ⊂ the **cell boxes**, which use only cell data (`b_L ≤ .30` or `.20`, `k_L ∈ [1.165,1.285]`, `b_S ∈ [0 or −.076, 1.334]`, `k_S ∈ [1,1.285]`, `z ∈ [0,.10]`); both kernels close both cell boxes | **P + E** | E | PROOF §1.3; `sem48s` S2/S3; `logs/ablate_*.jsonl` |
| G4 | Which kernel parts are needed: drop savings, cube and early exits ⇒ still closes; also drop the γ<0 piece ⇒ open | **E** | E | PROOF §2.2; `logs/ablate_full.jsonl`, `logs/ablate_min.jsonl` |
| G5 | A minimal-kernel leaf gives a strict violation of `lem:eight`, `∫(−t)_+² ≤ 8∫t_+²` (pr:1328-1335): support tables, envelope with padding, predecessor balls, fan inner bound, `a:meridian` triangle, γ<0 cut piece, all roundings outward, closed boxes, bisection | **P** | P; `lem:eight` C (L12c); `lem:cos` C (S66i/S57j) | PROOF §2.3 |
| G6 | The minimal kernel closes z43 (300,1165,0) in 49,185 nodes (min margin 26·10⁻⁶), a51 in 1,425, z43cell in **44,713** (margin 47), a51cell in **1,303** (margin 209) | **E** | E | `logs/ablate_min.jsonl` |
| G7 | Nodal weights (triangle `|det|(Σt+t_i)`, edge `Δt(4t_iℓ_i+2ΣtΣℓ)`, axis `(b−a)(2t_i²+(a+b)²)`) are exact for affine integrands | **P + E** | E (2,000 exact cases each) | PROOF §3.2(3); `quad48s` Q1–Q3 |
| G8 | Lower bound: positive measure (`t, ℓ ≥ 0`, `w > 0`, fibre-monotone jumps asserted `Δw > 0`), concave integrand interpolated at **vertices** | **P** | P; cell/edge form C (J6, thm61 Prop. 5.1–5.3) | PROOF §3.2(1,2); `quad48s` Q4 |
| G9 | Our `w48.nodes` *is* that rule: the exact identity Σκ_v g(v) = cell + edge + roof terms for g ∈ {1,t,ℓ}, both rounding ends, 4 first-calculation plans; axial table brackets ∫12t²g | **E** | E | `quad48s` Q5, Q6 |
| G10 | Rounding: first calculation S48b (C); second calculation `h > 0`, `g ≥ 0` asserted, columns down/down/up/down, `d` sign picks the column, splitting is superadditive | **P** | P; C (S48b) | PROOF §3.2(5,6) |

Thin margins:
- the minimal kernel on z43: 26·10⁻⁶ in `10⁶(N − 8M)` units (`min_margin`);
- the full z41N kernel on z43cell: 16·10⁻⁶.

All are strict integer margins on closed boxes.

**Not proved and not needed:**
- the z41M `saving`/`second_gain` corrections (c22low/e25third/e28low), the `cube` test and the
  early exits;
- the whole z41N kernel (E only; it closes all four boxes independently).

## Remaining assumptions

- **Credited (C):**
  - L12c (`lem:eight`, Lemma 5.2);
  - J6 (transport lemma; cell/edge form and quadrature, thm61 Prop. 5.1–5.3);
  - S66i/S57j (`lem:cos`, the angular envelope);
  - S48b (weight rounding and k-interpolation);
  - lf48b C1d (our `m41.py` reproduces the archive's `z41MN.log`, 4/4);
  - lf48d G8 and lf48b `assemble48` (the hole lists).
- **Nothing from S48k is used by S48l any more.** The archive boxes rely on S48k bounds:
  - `a ≥ .78` and `d_2^L ≥ .10` (z41meridian.md:7, arms:1906-1913);
  - `a_S ≥ .78` and `d_2^S > 0` (z41prefix);
  - `d_2^S ≤ .80` (the selection rule).

  Our cell boxes drop the S48k bounds and still close. S48k is still needed for the domain
  coverage (S48g/S48j), which is outside S48l.

## Proposed ledger change

- **S48l: A → P (P + E).** Proposed statement: "Cell → box map: `d = b/√(1+b²)`,
  `a = 1/k`, `v_L·v_S = 2z − 1`. The hole cells lie in cell-implied boxes that use no S48k bound,
  and both kernels close these boxes. A minimal z41M sub-kernel (fan inner bound, `a:meridian`
  triangle, γ<0 cut piece; no savings, cube or exits) is proved to imply a strict violation of
  `lem:eight` and closes all four boxes (44,713 / 1,303 nodes on the cell boxes). The lattice/edge
  quadrature is a lower bound of the transport integral: exact nodal weights, vertex evaluation of
  a concave integrand, positive fibre-monotone jumps, and outward rounding. `w48.nodes` satisfies
  the exact cell/edge identity on 4 plans." Where checked: `P/lf48s`. Depends on: L12c, J6, S66i,
  S48b, S48i.
- **S48j** (historical assessment): its "meridian holes A" qualifier can go. The holes are now
  E (S48i) plus P (S48l), so S48j can read "E (cell level)".
- **S48i:** unchanged (E). It can now cite S48l for the meaning of the box coordinates.

## Wording fixes (text only; no record changes)

- **W1** (arms:2384-2385): "The lower cosine bound comes from the initial meridian test, since a
  cotangent of .10 by itself would be insufficient." This is not true for the kernels as
  programmed. With `d_2^L ≥ .099503` (cotangent .10 alone) and `a ≥ 1/1.285` both kernels still
  close the a51 box (37 and 45 nodes), and so does the minimal sub-kernel (1,303 nodes).
  Suggest: "The cell bounds alone suffice; the box uses the slightly stronger bounds .10 and .78
  from the initial meridian tests."
- **W2** (arms:409-411): pieces removed from the `a:meridian` triangle must lie *inside the
  triangle and outside the interior of P*, not only have disjoint interiors. The code's γ<0 piece
  satisfies all three (PROOF §2.3(f)). In `a:meridian`, equality holds on the triangle.
- **W3** (z43integral.md:41): add that the five ranges are the pivot cosine and normalized radius
  of each arm and the unit transverse product `v_L·v_S = 2z − 1`. Also add that `u_S ≤ .80` uses
  the S₂/S₃ selection rule, not the cell grid, which reaches .800144.
- **W4** (z41meridian.md:35, arms:407-417): add one sentence saying that, for z43radius/a51radius,
  the first-point and predecessor corrections and the cube test are not needed.

## Replay

One core at a time, from `/tmp`, with `OMP/OPENBLAS/MKL_NUM_THREADS=1`. `D` is this folder and
`PY` is the numpy venv (`<venv>/bin/python -B -I`); the other scripts run under
`python3 -IB` (standard library only). No archive file is needed: `ablate48s` imports
`../lf48b/m41.py` and `quad48s` imports `../lf48/w48.py`.

```
m=nosave,nocube,noexit,noexitall
nice -19 python3 -IB $D/ablate48s.py $D/logs/ablate_min.jsonl M:z43cell:$m M:a51cell:$m M:z43:$m M:a51:$m \
   M:negbox:$m M:z43:$m,nogamma M:a51:$m,nogamma                      > $D/logs/ablate_min.out   # ≈ 4.5 min
nice -19 python3 -IB $D/ablate48s.py $D/logs/ablate_full.jsonl M:z43: M:a51: N:z43: N:a51: M:z43cell: \
   M:a51cell: N:z43cell: N:a51cell: M:z43:nocube M:z43:nosave M:z43:nogamma M:z43:nosave,nocube \
   M:z43:nosave,nogamma M:a51:nosave M:a51:nogamma                    > $D/logs/ablate_full.out  # ≈ 10 min
python3 -IB $D/sem48s.py                                              > $D/logs/sem48s.log       # < 1 s
nice -19 $PY $D/quad48s.py                                            > $D/logs/quad48s.log      # ≈ 2 min
```

Results:
- `ablate_min.out`: the four boxes are `closed: true`. The three controls are `closed: false`:
  `negbox`, and the two runs with `nogamma`. rc=0.
- `ablate_full.out`: every configuration closes except `M:z43:nosave,nogamma`, which is open as
  expected. Full-kernel node counts equal lf48b: 4,299 / 37 / 4,461 / 43. rc=0.
- `sem48s.log`: 7 checks pass and 3 controls fail as required; ALL OK. rc=0.
- `quad48s.log`: 17 checks pass and 10 controls fail as required; ALL OK. rc=0.

`sem48s` and `quad48s` exit non-zero if any check fails or any control passes. In `ablate48s`,
read the `closed` field.

## Files

- `ablate48s.py`: switches parts of our z41M/z41N ports off; adds the cell boxes and the
  controls.
- `sem48s.py`: claim-1 exact checks.
- `quad48s.py`: claim-3 checks (formulas, concavity, the w48 identity).
- `PROOF.md`.
- `logs/`: `ablate_min.*`, `ablate_full.*`, `sem48s.log`, `quad48s.log`.
- `SHA256SUMS`.
