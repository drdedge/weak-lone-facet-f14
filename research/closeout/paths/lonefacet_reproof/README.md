# lflib: exact interval library for the section test

`lflib.py` is the library that the record scripts in `../lf48`, `../lf48b`, `../lf57`, `../lf66`, `../lf66b`,
`../lfcheck` and `../nonstrict13_audit` import. `check_lflib.py` tests it in exact arithmetic. The formulas follow
K. Jiang, *The Lone Facet Theorem* ([10.5281/zenodo.25196536](https://doi.org/10.5281/zenodo.25196536)); the code is ours.

The other files of this development folder are not included.

    python3 -IBS check_lflib.py
