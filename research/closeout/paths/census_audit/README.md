# census_audit: C4 Analytic Audit of the 13-Node Census

19 December 2026. Independent referee pass closing claims-ledger item **C4** (the four **A**-labelled analytic internals of the 13-node census flagged in [`censusties/README.md`](../censusties/README.md#L206-L207)).

No existing repository file was edited, committed, or pushed; all new files live under `research/closeout/paths/census_audit/`. Programme labels: **P** = proved here by hand derivation ([`PROOFS.md`](PROOFS.md)); **E** = verified here by exact integer/`Fraction` computation ([`verify_census_audit.py`](verify_census_audit.py), zero floats in deciding checks, plus read-only replay from `/tmp` of 16/17 unmodified readers — `axis13/early.py` exceeded the 300s cap here and is cross-referenced to `censusties/margins.tsv:5`).

## Bottom line

* **All four C4 subsystems upgrade from A to P+E: WEAK-OK, SOUND.**
* **No mathematical gaps, no unsound rounding bugs, no unguarded strict-tie assumptions, and no wrong constants** were found in `stem10`, `deep13`, `axis13`, or `span13`.
* **Zero trusted floats.** Exhaustive scan across all `.py` files in the four directories found five floating-point sites (`stem10/check.py:45`, `axis13/arc.py:18`, `axis13/arc.py:138`, `axis13/twin.py:50-67,166`, `span13/check.py:49`). Every one is strictly an untrusted proposal hint certified immediately by exact integer or `Fraction` assertions.
* **Exact verification suite:** `verify_census_audit.py` exits `0` in **5.26s** from `/tmp` under `python3 -IBS`, passing all four subsystems and catching **28/28** negative/mutation controls (`--bad` exits `2`; `-O` exits `1`).
* **Two minor non-unsound notes (no mathematics or certificate changes):**
  1. `span13/check.py:133` comment says `>= 3 cutoff/2`, whereas line 132 tests the stronger condition `>= 2 cutoff` (`p[0]*d*d <= p[2]*(c*c - s*s)`). The stronger condition is sound.
  2. `axis13/crown.py` omits explicit Python asserts for the numerical inequalities in `crown.md:30-35` ($0.8064 > 0.806$, $20/21 > 0.95$, $1-0.806^2 < 0.60^2$, $1-0.95^2 < 0.32^2$, $0.806\cdot 0.95 - 0.60\cdot 0.32 > 0.57$, $0.43/1.60 < 0.30$); all are proved in [`PROOFS.md`](PROOFS.md#L299) and verified in exact `Fraction` arithmetic in `verify_census_audit.py`. (Also `axis13/check.py:127` asserts an extra unused inequality `500*coshi(1590000000) < -9*T`.)

## Verdict table (all 4 C4 subsystems and sub-modules)

Minimum certified margins are from [`censusties/margins.tsv`](../censusties/margins.tsv) (strict outward-rounded comparisons over closed boxes).

| Subsystem / sub-module | Key derivation audited | Verdict | Tie-safety | Tightest margin (`censusties/margins.tsv`) | Unmodified reader replay (`/tmp`, `python3 -IBS`) |
|---|---|---|---|---|---|
| **`stem10`** (`check.py`, `count.py`) | Tridiagonal ancestor-ball algebra (incl. $E=0$), first-crossing split ($z_i \le c_i$), $F_k(t) \le (k-1+t)/k$ (both endpoints), obtuse caps, `+3` radius pad, rotated fan cost rounding | **P+E** | **WEAK-OK** | surplus `1` on neg sum `22,777` (rel. `4.39e-5`), 1,073 tests | `stem10/check.py`: exit `0` (35.89s; `9 [70,138,95,43,19] 365`, `10 [220,349,212,107,49,27] 964`) |
| **`deep13` / `ninth.py`** | Old-ancestor bounds, 3 closed transverse cases, `old(d, mode)`, wedge integral $G/\lambda$ & `div`, tilt-reversal integral & monotonicity | **P+E** | **WEAK-OK** | ratio `1.0054` (`ninth`), `1.0000041` (`triangle`) | `deep13/ninth.py`: exit `0` (1.23s; 233 intervals; F11/12/13: 7/32/117) |
| **`deep13` / `general.py`** | Effective wedge parameter $\delta = 1/10$ through $\lambda \le 1/2$ (`21*16^3 < 6*11^4`), parent-corner ($x>0$) vs wedge ($x\le 0$) disjointness | **P+E** | **WEAK-OK** | ratio `1.0032` (`general`), `1.000031` (`walk13`) | `deep13/general.py`: exit `0` (6.26s; rev `[20,13,5]`; F11/12/13: 7/34/134) |
| **`deep13` / `advance.py`** | $\sin g/n < 1.15$ (incl. parallel $g=0$), `narrow`/`wide` closed at $O_x = -0.75$, wedge integral $1/\lambda - 1/(\lambda+0.75)$ | **P+E** | **WEAK-OK** | ratio `1.00062` (`triangle`), `1.0000080` (`walk8x`) | `deep13/advance.py`: exit `0` (5.98s; 8 init + 8 counts; F11/12/13: 8/41/166) |
| **`axis13` / `check.py`** | Necessary turn, exact `0.746` enclosure (slack $\approx 4.44\times 10^{-5}$ for the enclosure; $\approx 4.47\times 10^{-5}$ above sharp tie $\approx 0.74595535$), $q=24/25$ ball, `ang` wrap at $w>2T$ | **P+E** | **WEAK-OK** | ratio `1.00028` (148 tests) | `axis13/check.py`: exit `0` (1.56s; `(98, 50)`) |
| **`axis13` / `arc.py`** | 3 Green balls, triple-angle prefix bounds ($i=4, j\in\{1,3\}$), discrete convexity & single-interval lemma, $c(y,w)$ dual pricing (`-2*max(u, 100TN)`), interval `walk` | **P+E** | **WEAK-OK** | surplus `6.2e17` (454 tests) | `axis13/arc.py`: exit `0` (78.80s; `[107,319,2827,216,90,61]`, 3,620 boxes) |
| **`axis13` / `twin.py`** | $F_k$ concavity (root pairing of $U_{k-1}$), `dr >= 0` discrete convexity of $r_t$, tangent `+1` pad, AM-GM `paid` (incl. $W=0, R=0$) | **P+E** | **WEAK-OK** | surplus `6.2e17` (678 tests) | `axis13/twin.py`: exit `0` (81.48s; `[107,245,2913,240,90,61]`, 3,656 boxes) |
| **`axis13` / `fifth.py`** | Depth-5 leaf stopping ($s-z_4 < 2/3$, $3(1-n)/(2n) < 3/8$), norm-interval `leaf()` rounding | **P+E** | **WEAK-OK** | via `arc.py` | `axis13/fifth.py`: exit `0` (58.09s; `T12314 [275,107,123] 505`) |
| **`axis13` / `leaf.py`** | Depths 6–7 leaves ($z_5>0.35$, $(1-n)/n < 1/4$) | **P+E** | **WEAK-OK** | surplus `6.7e19` (139 tests) | `axis13/leaf.py`: exit `0` (12.93s; `[92, 106]`) |
| **`axis13` / `crown.py`** | Arbitrary leaves at 5–7 ($\le 0.30$), copied roots (equality edges, zero slack weight) | **P+E** | **WEAK-OK** | surplus `6.2e17` (236 tests) | `axis13/crown.py`: exit `0` (63.93s; `[275,111,146]`) |
| **`axis13` / `early.py`** | Depth-4 leaf ($s-z_3 < 2/3$), lemma $(s-p\cdot u)/(2n) < 0.30$, decreasing-`R` break & empty-interval skip | **P+E** | **WEAK-OK** | surplus `6.2e17` (545 tests) | `axis13/early.py`: timed out at 300s (exit `124`) here; lemmas verified in `verify_census_audit.py`, full pass in `censusties/margins.tsv:5` |
| **`axis13` / `double.py`** | Two depth-11 siblings ($C_5(\pi)<7/20$) + `crown` bound $0.30$ | **P+E** | **WEAK-OK** | surplus `6.2e17` (85 tests) | `axis13/double.py`: exit `0` (26.69s; `300`, `372` shapes) |
| **`axis13` / `six.py`** | Depth-6 stopping ($C_7(\pi)<0.55$, `0.746 + 0.25 < 1`) | **P+E** | **WEAK-OK** | via `check.py` + `arc.py` | `axis13/six.py`: exit `0` (1.05s; `[12457,12474,12480]`) |
| **`axis13` / `joint.py`, `joint_control.py`** | Lower convex minorant hull (`det(0,2N)=0` safe), single root leaf + unique terminal disjoint-interval DP (scoped to T4765) | **P+E** | **WEAK-OK** | 9/9 cases pass both hull & DP | `joint.py`: exit `0` (1.93s); `joint_control.py`: exit `0` (4.25s) |
| **`span13` / `pivot.py`** | Depth-2 pivot, both $-e/3$ and $-q/3$ projected along $-u$ (incl. $g=0$ parallel root copy), $n>0.92$ | **P+E** | **WEAK-OK** | ratio `1.0041` (81 tests) | `span13/pivot.py`: exit `0` (0.50s; `(30, 16)`) |
| **`span13` / `check.py`** | Global $F_3, F_5$ tangents (incl. $t=-1$), `focus/pair.py` $F_4$ tangent, unique-terminal binding over all $i \in [i_0, i_1]$ (incl. non-active binders & ties), anchor switch at equality $v=\alpha$, blocker ball | **P+E** | **WEAK-OK** | surplus `5.7e14` (12,436 tests) | `span13/check.py`: exit `0` (44.15s; `low [107,362,1121,1589]`, `high [168,766,9668,10601]`, `unique [90,2275,5167,7531]`) |

*(Note: `J130`/`J138` do not appear in `stem10/` or `research/f13_final/`; the tightest margin-1 certificates in `stem10` are the integer surplus-1 cases over closed boxes audited in `censusties/margins.tsv:22,32,33,41`.)*

## Files and replay

| File | Description |
|---|---|
| [`PROOFS.md`](PROOFS.md) | Complete independent hand derivations and line-by-line rounding/tie audit of shared helpers and all four C4 subsystems. |
| [`verify_census_audit.py`](verify_census_audit.py) | Standalone exact `int`/`Fraction` verification suite with 28 negative/mutation controls (zero floats in deciding checks). |
| [`verify.log`](verify.log) | Exact stdout from running `verify_census_audit.py` from `/tmp`. |
| [`SHA256SUMS`](SHA256SUMS) | SHA-256 digests for all files in this directory (excluding `SHA256SUMS`). |

Exact replay commands:

```bash
# Run from /tmp (or any directory):
python3 -IBS /abs/path/to/research/closeout/paths/census_audit/verify_census_audit.py
# Verify digests from inside research/closeout/paths/census_audit/:
sha256sum -c SHA256SUMS
```
