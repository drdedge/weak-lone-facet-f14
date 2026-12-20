"""geo24: the a24 range through the same interface as geo26 (wraps ../lfread/proto66.py, unchanged).
Used only as a regression control: rec26.py with geo24 must reproduce lf66's a24 records."""
import sys
HERE = __file__.rsplit('/', 1)[0]
sys.path.insert(0, HERE + '/../lfread')
from proto66 import *          # noqa: F401,F403  (X, Y, T, S, B, K, scale, down, up, third, common_rows, entries)
import proto66 as _p
TIE = 520
NEG, TAB, TAIL, POS = 'tmp/a24neg{}.json', 'tmp/a24z{}.npz', 'tmp/a24tailcert.json', 'tmp/a24pos.json'
