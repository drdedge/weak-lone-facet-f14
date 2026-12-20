# How `verify/F/` differs from the archived route-F package

`verify/F/` is the 57-file route-F package with **one control body removed**: line 17 of `twelve-cleanroom/controls.json`, a transcription of a published
solid whose provenance could not be established. The other 16 control bodies (including the
paper's own 14-facet witness, control 15) are kept.

Edits forced by the removal (all other bytes of the 57 files are unchanged):

| File | Edit |
|---|---|
| `twelve-cleanroom/controls.json` | line 17 deleted; SHA-256 `a7e35428...` becomes `c083af31920ed9db88849aeba5b345ad24e5df8a41712f890f4d8d4e1cbd5517` |
| `twelve-cleanroom/verify_twelve.py`, `independent_audit.py` | the pinned hash of `controls.json`; the label tuple / index test that named control 17 |
| `programme/replay.py` | the expected output lines no longer include `reshetov_14 stable [10]` |
| `consolidation/referee/guard_probe.py` | the pinned SHA-256 of the two edited reader files added to the allowed set (old pins kept) |
| `programme/logs/primary.txt`, `audit.txt` | recorded transcripts: the `reshetov_14` line removed, `17` becomes `16` |
| `SHA256` | the package manifest, regenerated |

No inequality, rounding rule, tree enumeration, stream or threshold was changed. The diff of the code files is
`F_PATCH.diff` (the removed data line itself is not reproduced there).
**The edited package is mine; the full replay reported in the paper was run on this edited package**, and the two
transcripts above were corrected by hand before that run and then confirmed byte for byte by it (the run compares
its output with the saved transcript). Restoring row 17, or removing it with a different patch, requires
re-recording these files.
