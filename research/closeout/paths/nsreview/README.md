# Wall times of Lemma W: a second exact check

`wall_indep.py` recomputes the wall times of Lemma W (ledger rows J9, J10) in exact rational interval
arithmetic, with its own branch of the angular bound and its own subdivision. `wall_indep.log` is its output.
The domains and the cutoffs are those of K. Jiang, *The Lone Facet Theorem*
([10.5281/zenodo.25196536](https://doi.org/10.5281/zenodo.25196536)). The code is ours.

The rest of this review (rows J12 to J15) quotes that preprint and tabulates data from its archive. It is not
included.

    python3 -IBS wall_indep.py
