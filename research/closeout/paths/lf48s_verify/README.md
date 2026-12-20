# lf48s: analytic proof-check of 4+8 meridian semantics, M/N kernels, and transport quadrature (`S48l`)

Scope: K. Jiang, *The Lone Facet Theorem* (Zenodo 10.5281/zenodo.25196536), 4+8 tree `T7077`. This folder upgrades `CLAIMS_LEDGER.md` item **`S48l`** (the three remaining items of `../lf48b/README.md` §2) from `A` to **`P + E`** (with explicit `S48k` dependencies noted for the box endpoints).

Third-party archive handling (the archive policy):
- `Lone_Facet_sources.zip` (SHA-256 `fe3381ae1d89cef7634a21a9ae4ae8374b80d54fe7b1e143184f2c0a29953bcd`)
- `proof-data.zip` (SHA-256 `1896f8d1297a7f9015bc83645c7ec4a53804e984c1e7ac671449244955dd063d`)
- All archive members were read strictly **in memory** via `zipfile.ZipFile`; nothing was extracted, imported, compiled, or executed.

## Verdicts

| # | Component | Verdict | Label | Key facts / dependencies |
|---|---|---|---|---|
| 1 | **Meridian box semantics** (`tmp/z41meridian.md`, `tmp/z43radius.py`, `tmp/a51radius.py`, `arms.tex:2362-2389`) | **PASS** (conditional on **`S48k`** for initial box endpoints) | **P + E** | Exact coordinate map `(b_L, k_L, b_S, z) → (d_L, a_L, d_S, a_S, γ = 2z−1)`, exact `zbound` outer enclosures, `z41M`/`z41N` permutation `(0,2,1,3,4)`, and containment of all **5,400** 1st-calc `z43radius` slots, **3,018** Z44 / **720** Z45 2nd-calc section boxes, **7** A51 entries (**97** slots, `b_S ≤ .40`), and **15** H23 cells (`b_S ≤ .60`). **Depends on `S48k` (A)** for `.10 ≤ d_2^L`, `.78 ≤ a_2^L`, `.78 ≤ a_S`, `0 ≤ d_2^S` (also from grid), and `z ≤ .10` (`γ ≤ -.80`). |
| 2 | **Meaning of `M`/`N` kernels** (`../lf48b/m41.py`, `tmp/z41M.c`, `tmp/z41N.c` vs `a:meridian`, `a:simplex`, `a:tetra`) | **PASS** | **P + E** | Full first-principles derivation: Chebyshev `caps` (`p_7` bracket for `cos(π/7)`), concave `G_j` tangents (20,010 entries checked in `Fraction`), `G_3+4` slack, `G_4` exact formula, ball factors (`1, 1.125, 1.25, 1.335`), `plane()`/`positive()` upper bounds + disjoint opposite root cut / first-pole (`c22low` eqs. 1–2) / predecessor (`e25third` eqs. 2–3) removals, `compare()`/`check()` fan/square lower bounds, `cube()`/`solid()` `a:simplex` (`81/|det|`) and `a:tetra` (200 octahedron dets), strict `>` acceptance under Ball's factor-8 inequality, and weak-comparison soundness (the weak convention). |
| 3 | **Transport quadrature lower bounds** (`tmp/z43integral.md`, `tmp/a43domain.md`, `../thm61/PROOF.md` Prop. 5.3) | **PASS** | **P + E** | Exact `polycut`/`clip`, `cub`/`mass`, vertex-nodal 2-D triangle, 1-D edge, and 1-D axial rules exact on affine basis polynomials; fibre monotonicity equivalent to asserted `Δw_E > 0`; vertical walls (`a49weights`, `h44wall`, `h44choice`, `z45weights`) contribute zero mass and `dt = 0`; opposite-sign `w3` rounding (`ceil` in 1st calc vs `floor` in 2nd calc) sound; `clip`/`emit` superadditivity & telescoping, `>> 14`, and `down` sound; end-to-end exact checks vs continuous 2-D integrals and Prop. 5.1 == Prop. 5.3. **No midpoint-quadrature flaw exists anywhere in 4+8.** |
| — | `z44angle` count identities (low priority) | **PASS** | **E** | All 30 `tmp/z44_*.json` tables (`len(Y)=37`, `len(W)=32`) satisfy `c0+c1=31`, `c2=31`, `c3+c4=1116`, `0≤c5≤1116`, summing to `[22, 908, 930, 117, 33363, 22526]` (`../lf48b/logs/ang48.out`). |

**Proposed ledger change:** `S48l` (`A` → **`P + E`**), noting explicitly that box-search completion of the initial bounds `.10 ≤ d_2^L`, `.78 ≤ a_2^L`, `.78 ≤ a_S`, and `z ≤ .10` remains in **`S48k`** (`A`).

## Bugs, gaps, and subtleties

**No mathematical gap, unsound rounding bug, coordinate-map mismatch, or midpoint-quadrature flaw was found.** The following subtleties are documented explicitly in `PROOFS.md`:

1. **`S48k` box-endpoint non-implications (semantic separation):**
   - `b_L ≥ .10` does **not** imply `d_2^L ≥ .10` (`.10/√1.01 < .10`); `d_2^L ≥ .10` comes from `S48k` (`tmp/z41meridian.md:7`, `arms.tex:2384-2385`).
   - `k_L ≤ 1.285` (and `k_S ≤ 1.285`) does **not** imply `a ≥ .78` (`1/1.285 = 200/257 < 39/50 = .78`); `a_2^L > .78` and `a_S > .78` come from `S48k` (`tmp/z41meridian.md:7`, `tmp/z41prefix.md:11`).
   - `b_S ≤ 1.334` does **not** imply `d^S ≤ .80` (`1.334/√(1+1.334²) > .80`); for `S_2` this comes from the pivot-selection rule (`d_2^S < .80`), and for all 22 `a51`/`H23` (`S_3`) cells it holds directly from `b_S ≤ .60` (`.60/√1.36 < .80`).
2. **Implicit `A ≥ 0` in `tmp/z41N.c:74-75` (`../lf48b/m41.py:511-512`):** `gain()` omits an explicit `A < 0` check (unlike `predecessor()` at `tmp/z41N.c:114`). It is safe because `p.u > 0` forces `p.b ≤ L − 1` and `p.R ≤ L`, giving `L²/p.R − p.b·x/L − 1 ≥ 1 ≥ 0` and hence `yl ≥ 0`, `A ≥ 0` (and true `H_2(x) > 0` always).
3. **Doc-vs-code ball factor (`tmp/z41meridian.md:33` vs `tmp/z41M.c:276`, `tmp/z41N.c:283`):** The note writes `1.125`/`1.17` for `L_3`/`L_4`; the kernels use the larger (weaker, safe) values `1.250`/`1.335` matching the `2/3` predecessor cutoff (`arms.tex:1914-1917`).
4. **Archive summary granularity for `z43radius` 1st calc:** The archive summary JSONs (`a44_bulk`, `a46_bulk`, `a48high`, `a49u_2`) record accepted counts `(120` vs `150)` rather than cell indices; cell-level identity of the 30 missing cells as `BL[i+1] ≤ 300` relies on `lf48`/`lf48d` (`cover48.py`, G8). All 7 A51 entries and 15 H23 cells carry explicit cell indices in `proof-data.zip` and are checked directly.
5. **Unused `tmp/a16weights.py:65` Simpson edge rule:** Not called by any 4+8 generator, and even where called it runs after `ranges()` splits at all breakpoints so the active row is genuinely affine (cubic integrand, Simpson exact).
6. **Weak-comparison / the weak convention compliance:** All kernel acceptance tests (`negative > 8*M`, `gn - 8*cost > 0`, `total*det > 81*U²`), axial cuts (`3 r_i^L G_{9-i}(-u_i^L) < 1`), predecessor cuts, and fibre jump-positivity guards (`Δw_E > 0`) are strict in the safe direction; all quadrature lower bounds are weak `≤` inequalities valid under ties.

## Files

- `PROOFS.md`: complete self-contained proofs for Items 1, 2, 3, `z44angle` count check, and the the weak convention weak-comparison table.
- `verify_lf48s.py`: standalone pure-stdlib zero-float (`Fraction`/`int` only, AST self-checked) verifier covering Sections 1–3 plus **22/22 negative/mutation controls** (coordinate map, `S48k` witnesses, flipped rounding, Chebyshev/tangent errors, relaxed `>=` vs `>`, dropped opposite cutoff, 1-D/2-D/4+8-edge midpoint quadrature traps, negative jump weight, flipped `w3` rounding for both `a44` and `z43`, wrong `d<0` column, wrong `clip` rounding).
- `verify.log`: exact stdout from running `verify_lf48s.py` from `/tmp`.
- `SHA256SUMS`: checksums verified via `sha256sum -c SHA256SUMS`.

## Replay

Run from `/tmp` (exits nonzero on bad args, archive hash mismatch, or any failed check/control):

```bash
python3 -IBS <repo>/research/closeout/paths/lf48s/verify_lf48s.py \
  <archive_dir>/Lone_Facet_sources.zip \
  <archive_dir>/proof-data.zip \
  <repo>/research/closeout/paths/lf48b
```
