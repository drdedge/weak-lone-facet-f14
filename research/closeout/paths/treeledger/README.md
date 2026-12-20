# Thirteen-node tree ledger

This is an earlier census snapshot. The final counts are 12,481 whole trees and two arm cases excluded, leaving three for the separate live-arm arguments. Run `python3 -IBS check_ledger.py` to verify the table.

## Files

| File | What |
|---|---|
| `ledger.tsv` | 12,486 rows, 24 columns (below). Built by `build_ledger.py`; nothing hand-copied. |
| `build_ledger.py` | Rebuilds the ledger from the repo's code and data (read-only). 25 s. |
| `check_ledger.py` | Stdlib replay: re-derives the 12,486 trees and the ACE order, checks the ledger structure. 0.7 s. |
| `ind_rules.py` | Our own implementations of seven route hypotheses, written from the route READMEs (not from the repo's `applies`). |
| `ind_rules_agreement.tsv` | Our 7 rules vs the repo's `applies` on all 12,486 trees: identical sets. |
| `summary.tsv`, `groups.tsv` | Counts by class x proof source x tie status x reproduced; counts by argument group. |
| `unreproduced_4090.tsv`, `unreproduced_by_rule.tsv` | The 4,090 census exclusions, by route and census rule, with what reproduced. |
| `preprint_steps.tsv` | Per tree: number of marked orbits, the last step of the preprint's `assignment.json.gz`, its name (derived data). |
| `verifier_runs.tsv`, `verifier_logs/` | The 27 repo verifier scripts I ran read-only (exit code, seconds, output). |
| `verifier_scan.tsv` | Per verifier: lines, dot-product constructs found (0 in all 20), strictness keywords (0). |

## Method

1. **Trees.** `census/census.py` (ours) enumerates all rooted trees on 13 nodes two ways (Beyer-Hedetniemi and
   child multisets), checks A000081 (12,486) and ranks them by ACE. The repo's `history.py --all` gives its owner
   route and parent row for each id. Both agree on all 12,486 (every repo parent row canonicalises to our form and
   our rank equals the repo index).
2. **Ours.** The repo's first-hit route per tree is the `ours_route` column: 12,367 at #164, 47 at #171,
   29 at #177, 18 at #185, 22 at #192, 3 OPEN. `history.py --source` (the repo's pinned predicates,
   `f11-discovery/relay/shortcuts.py`) was run: it re-derives the route tag of all 12,367 stage-164 trees (`repo_code_replay` = YES) in 0.8 s;
   stages 171-192 are set arithmetic only (`SETS`).
3. **Preprint.** The authors' `assignment.json.gz` (data only, from `Lone_Facet_sources.zip`, md5 verified, never
   executed) gives each (tree, mark orbit) a step 0..300. A tree is excluded at the **maximum** step over its
   orbits (a tree stays in Table 4 while one mark remains). I recompute Table 4's tree column at all 16 listed steps
   (checked in `check_ledger.py`). Phases: no claim = height <= 3 (1,001); step <= 65 front; <= 148 ordinary; <= 295 marked; 296-300 the five arms.
4. **Independent re-derivation (ours).** Methods recorded in `repro_method`: `A1` (height <= 3 chain cap, exact integers),
   `B1`, `B2` (census Tier B ports, geometry cited), `direct2:*` (the repo's second implementation `direct(t)` for
   span13, walk13, twig13, run on *our* tree forms), `own:*` (our seven from-text rules), `copy+...` (the repo's
   one-copy rule, applied before the same predicates). **This reproduces which trees a route's combinatorial hypothesis applies to. It does not re-derive any geometry.**
5. **Tie status.** Two separate questions. `tie_text_*`: does a file state the step for weak comparisons (line located automatically by regex, e.g.
   `span13/README.md:5` "|v|^2 <= u.v", `walk13/README.md:16` "Weak blocker ties are allowed throughout")? `tie_status`:
   stated weak **and** checked in code at ties. YES only for the exact integer test `census/lemmas_facet.py:7,18-31`. Everything else is UNKNOWN. Nothing is NO at the combined level
   (the 2+10 and 3+9 *preprint* steps are NO on the text side: `STRICT_core.md:408` (O2), `:420` (O9), `README.md:32`).
   `tie_basis` records why: `W+C` = text weak, verifier run here, verifier has no pole comparison (`verifier_scan.tsv`) but the derivation of its constants at ties has not been audited.
6. **Weak copies.** The brief asked for a weak copy of any strict comparison. There is none to flip: the route predicates test tree shape only, and none of the 20 route
   verifiers forms a pole dot product or foot test (`verifier_scan.tsv`; they compute chain caps C_k, triangle and section bounds in integer interval arithmetic and return False when no strictly positive margin is certified, which is the safe direction).
   The only strict comparisons in the programme live in the control suites (see `paths/zcrit`, and `nonstrict13/firewall_ties.log`), which this ledger does not use.

## Columns of `ledger.tsv`

`tree_id` (ACE rank), `parents` (the repo's row, root -1), `height`, `class` (census-excluded / arm-closed / live-arm), `arm` (2+10 .. 6+6 for the five two-arm trees),
`ours_route`, `ours_step_ref` (file:line), `pre_step`, `pre_step_name`, `pre_phase`, `pre_step_ref`, `excluding_step`, `proves` (both / preprint),
`tie_text_ours`, `tie_text_pre`, `tie_status_ours`, `tie_status_pre`, `tie_status`, `tie_basis`, `tie_evidence`, `reproduced_indep`, `repro_method`, `repo_code_replay`, `argument_group`.

## Summary

### Classes (12,486 rows, no duplicates, one class each)

| class | trees | ours | preprint |
|---|---:|---|---|
| census-excluded | 12,481 | route at #164-#192 | steps 0..295 (or height <= 3) |
| arm-closed: T5888 (2+10), T6597 (3+9) | 2 | #192 ROOT2 / THREE | arms 299 / 300 |
| live-arm: T7077 (4+8), T7509 (5+7), T7719 (6+6) | 3 | OPEN | arms 298 / 297 / 296 |

### Class x proof source x tie status x reproduced

`summary.tsv` has the full cross-tab; tie_text_ours / tie_text_pre are YES except where noted.

| class | proves | tie_status | tie text (ours / preprint) | reproduced indep. (combinatorial) | trees |
|---|---|---|---|---|---:|
| census-excluded, height <= 3 | both | **YES** | YES / YES | YES (A1) | 1,001 |
| census-excluded, stage 164 (not height <= 3) | both | UNKNOWN | YES / YES | YES | 11,347 |
| census-excluded, stage 164, axis13 | both | UNKNOWN | YES / YES | NO | 19 |
| census-excluded, stages 171, 177, 185, 192 | both | UNKNOWN | YES / YES | NO | 114 |
| arm-closed 2+10, 3+9 | both | UNKNOWN | YES (ours) / **NO** (preprint arm) | NO | 2 |
| live-arm 4+8, 5+7, 6+6 | preprint | UNKNOWN | n/a (OPEN) / YES (text) | NO | 3 |
| **total** | | YES 1,001; UNKNOWN 11,485 | | YES 12,348; NO 138 | 12,486 |

(Not re-derived, 138 = 19 axis13 + 114 later-stage + 2 arm-closed + 3 live.)

Preprint side, by `pre_phase`: depth3 1,001; front 11,047; ordinary 200; marked 233; arm 5. All have text-weak status per `nonstrict13`
(front/ordinary: 25 OK incl. one modulo B5/D4 in `STRICT_front_ordinary.md`, with 5 UP, 3 NEW, 2 FLT rows open; marked: 29 C + 45 I, with 15 A, 10 X, 2 N rows open). Authors' code was **not** run.

### Argument groups (`groups.tsv`)

| group | trees | tie_status | re-derived | in the 4,090 |
|---|---:|---|---:|---:|
| G0 height <= 3 chain cap | 1,001 | YES | 1,001 | 0 |
| G1 span13 (heights 4 and 6, incl. 2 via copy) | 5,329 | UNKNOWN | 5,329 | 1,397 |
| G2 focus/pair (heights 5, 6) | 3,460 | UNKNOWN | 3,460 | 0 |
| G3 walk13 / walk8x / switch7 (heights 7, 8, incl. 52 via copy) | 2,282 | UNKNOWN | 2,282 | 2,282 |
| G4 deep13 / stem9x (height 9, incl. 8 via copy) | 239 | UNKNOWN | 239 | 239 |
| G5 twig13 (height 10) | 37 | UNKNOWN | 37 | 37 |
| G6 axis13 (height <= 11) | 19 | UNKNOWN | 0 | 19 |
| G7 stage 171 | 47 | UNKNOWN | 0 | 47 |
| G8 stage 177 | 29 | UNKNOWN | 0 | 29 |
| G8b stage 185 | 18 | UNKNOWN | 0 | 18 |
| G10 whole-tree #192 (20 trees) | 20 | UNKNOWN | 0 | 20 |
| G11 T5888, T6597 (#192 vs preprint arm) | 2 | UNKNOWN | 0 | 2 |
| G9 live arms | 3 | UNKNOWN | 0 | 0 |

## The 4,090 unreproduced census exclusions

They are the repo exclusions our Tier A+B (`census/`) did not rebuild. By census rule (`unreproduced_by_rule.tsv`):

| rule | trees | re-derived here |
|---|---:|---:|
| 164 walk13 (incl. 51 via copy) | 2,163 | 2,163 |
| 164 span13 (incl. 2 via copy) | 1,397 | 1,397 |
| 164 deep13/general (incl. 8 copy), deep13/advance, stem9x/late | 239 | 239 |
| 164 switch7 (count 57, siblings 12), walk8x 50 | 119 | 119 |
| 164 twig13 (check 30, arc 7) | 37 | 37 |
| 164 axis13 (crown 9, six 6, early 2, double 1, twin 1) | 19 | 0 |
| 171 (rules 55, spine, 64) | 47 | 0 |
| 177 (split38, other, four_seven, five_six, twins) | 29 | 0 |
| 185 (transfer/*, siblings/*) | 18 | 0 |
| 192 (per-tree notes; includes ROOT2, THREE) | 22 | 0 |
| **total** | **4,090** | **3,955** |

**Reproduced: 3,955 of 4,090** by code that we wrote or the repo's independent second implementation, run on our own tree forms and
agreeing with the repo's predicates on all 12,486 trees (`ind_rules_agreement.tsv`: 7 rules, 0 differences). A further 19 (axis13) are re-derived only by the repo's own
predicate (`repo_code_replay` YES for 3,974 = 3,955 + 19). The remaining 116 (stages 171-192) are set arithmetic from the repo's ledgers and nothing else. Both counts are **combinatorial**: they show which trees a route's hypothesis covers. The geometry of every
route is the repo's, re-run only: the 25 runnable verifier scripts pass their own asserts in 0 to 104 s (`verifier_runs.tsv`), none contains a strict pole comparison, so a
"weak" rerun would be the identical computation. Whether each route's *derivation* holds at ties is the open audit below.

