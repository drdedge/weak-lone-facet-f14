"""Read-only margin harness (paths/censusties). Usage, from /tmp:
  python3 -IBS margin_harness.py [--call FUNC] /abs/path/reader.py [args]
 Executes in memory an instrumented copy of a repo reader and of every
reader it loads through runpy.run_path. Records, per source file, the minimum certified margin at
the final moment comparison:
  (a) 'if L <= 8 * R: return False'  -> ratio L/R over passing comparisons
  (b) 'return X > 8 * R'             -> ratio X/(8*R)... recorded as X/(8 R) over passing
  (c) 'return tot|total > 0'         -> integer surplus over passing
  (d) 'if neg * ... > 8 * R: return True' -> ratio over passing
No repo file is written. Minima are over every passing comparison (a lower bound for accepted boxes)."""
import sys, re, runpy
from fractions import Fraction
STATS = {}
PA = re.compile(r"^(\s*)if (.+?) <= (8 \* .+):\n(\s*)return False\n", re.M)
PB = re.compile(r"^(\s*)return (.+?) > (8 \* .+)$", re.M)
PD = re.compile(r"^(\s*)if (neg \* .+?) > (8 \* .+):\n(\s*)return True\n", re.M)
PC = re.compile(r"^(\s*)return (tot|total) > 0", re.M)
def rec(path, kind, val):
    s = STATS.setdefault((path, kind), [0, None])
    s[0] += 1
    if s[1] is None or val < s[1]:
        s[1] = val
def instrument(path, src):
    src = PA.sub(lambda m: f"{m.group(1)}_l = {m.group(2)}; _r = {m.group(3)}\n{m.group(1)}if _l <= _r:\n{m.group(4)}return False\n{m.group(1)}_REC({path!r}, 'ratio', _Fr(_l, _r))\n", src)
    src = PB.sub(lambda m: f"{m.group(1)}_l = {m.group(2)}; _r = {m.group(3)}\n{m.group(1)}(_REC({path!r}, 'ratio', _Fr(_l, _r)) if _l > _r else None)\n{m.group(1)}return _l > _r", src)
    src = PC.sub(lambda m: f"{m.group(1)}(_REC({path!r}, 'surplus', {m.group(2)}) if {m.group(2)} > 0 else None)\n{m.group(1)}return {m.group(2)} > 0", src)
    src = PD.sub(lambda m: f"{m.group(1)}_l = {m.group(2)}; _r = {m.group(3)}\n{m.group(1)}if _l > _r:\n{m.group(4)}_REC({path!r}, 'ratio', _Fr(_l, _r))\n{m.group(4)}return True\n", src)
    return src
_orig = runpy.run_path
def run_path(path, init_globals=None, run_name=None):
    path = str(path)
    src = instrument(path, open(path).read())
    g = {"__name__": run_name or "<run_path>", "__file__": path, "_REC": rec, "_Fr": Fraction}
    if init_globals: g.update(init_globals)
    exec(compile(src, path, "exec"), g)
    return g
runpy.run_path = run_path
call = None
if sys.argv[1:2] == ["--call"]:
    call = sys.argv[2]; del sys.argv[1:3]
main = sys.argv[1]
sys.argv = [main] + sys.argv[2:]
if call:
    run_path(main, run_name="lib")[call]()
else:
    run_path(main, run_name="__main__")
for (p, k), (n, v) in sorted(STATS.items()):
    print(f"MARGIN\t{p.split('f11-discovery/')[-1]}\t{k}\t{n}\t{float(v) if k=='ratio' else v}")
