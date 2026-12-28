# Changelog

## Version 2.1.0 (2026-12-28)

Zenodo DOI: [10.5281/zenodo.25731246](https://doi.org/10.5281/zenodo.25731246).

**The result, the proofs and the programs are unchanged.** This version corrects how the paper describes earlier work.

- Section 2.2, Table 1 and the abstract now say that Lemma Z and Theorem 6.1' follow Section 6.6 of Jiang's preprint, which
  already treats parallel facets by perturbing the section direction only. Earlier versions presented this as our alternative
  to Jiang's method. Rows J9 and J12 of the claims ledger say the same.
- Section 1.1 now says what Conway and Guy conjectured in 1966. The question of the minimum number of facets is credited to
  Shephard (1968), following Langi (2022).
- Section 1.2 now cites the examples with 19 facets (Goldberg and Guy, 1969) and 18 facets (Bezdek, 2011). It also says that
  Jiang uses a tree of strict comparisons and credits the idea to Bozoki, Domokos, Papp and Regos (2024), and that the
  factor-eight inequality is also Jiang's Lemma 5.2.
- Lemma W is described as an application of Jiang's Lemma 2.3. The activity bonus is now located in Jiang's Section 6.3, not
  Lemma 6.2. Jiang's Lemma 10.2 is described as settling F <= 12, not F < 12.

## Version 2.0.0 (2026-12-28)

Zenodo DOI: [10.5281/zenodo.25728519](https://doi.org/10.5281/zenodo.25728519).

**The result is unchanged.** F_min = 14 under the convention that boundary contact counts as unstable. The proof is
computer-assisted. In Lean, F_min <= 14 is unconditional. F_min = 14 is proved there only from explicit hypotheses, and the
exclusion of 13 facets is not formalised.

**Corrected**

- Claims ledger, title and row T0. They gave 13 <= F_min <= 14, the range accepted before the last computations closed. They
  now give F_min = 14, as rows LB and UB and the paper already did. No label or count changed: 100 atomic claims (E 42, P 50,
  A 8) and 4 composite rows.
- Claims ledger, new section 10. It lists the 14 cited folders which this release omits or contains only in part, the rows
  that cite them, and what is here instead. Version 1 omitted 22 cited folders without saying so.

**Added** (under `research/closeout/paths/`)

- `rust66_s66u_fix`: the corrected source and logs behind row S66u. Version 1 contained only the earlier source
  `rust66_s66u`, in which two upper bounds were rounded down instead of up. The published result used the corrected source,
  whose hash is the one in Table 5 of the paper. The earlier folder is now labelled as superseded.
- `ties5888`, `pricing1`, `pricing2`, `pricing3`: the arguments, checks and logs for the T5888 and T6597 closures (rows
  T1-T6, T8). The programs that they examine (`research/f13_final`) are still not included.
- `censusties`, `replay67`: the tie audit of the census stages and the replay of 67 trees (rows C3, C5, C6, C8).
- `nonstrict13_audit`, and from `nsreview` the program `wall_indep.py` with its log: checks of the wall times (rows J9-J11).
- `lonefacet_reproof/lflib.py` with its check: the library that several record scripts import. Without it they did not run.

**Not included**

- Third-party archives, code, data tables and coordinates, as in version 1. The folders `lfread` and `lfread2` and most of
  `nsreview` are left out because they reproduce parts of a third-party archive.

**Manuscript**

- The manuscript is unchanged, and the PDF is the file released with version 1. Section 5 refers to a packaging script,
  `zenodo_release/build_zenodo.sh`, and Table 5 lists a Windows build of `rust66_s66u` (`d0ba7db8f2172dff`). Neither is in this package. The
  row to compare with the source here is the one for `rust66_s66u_fix`.

## Version 1.0.0 (2026-12-20)

First release, [10.5281/zenodo.25462626](https://doi.org/10.5281/zenodo.25462626).
