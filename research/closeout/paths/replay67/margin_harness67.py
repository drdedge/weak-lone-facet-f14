"""Read-only margin harness for the 67 YES-A trees (paths/replay67).

Usage, from /tmp, with the clean copy under /tmp/r67:
    python3.12 -IBS margin_harness67.py /abs/path/reader.py [args]

It executes, in memory, an instrumented copy of the reader and of every file the reader loads
through runpy.run_path.  Each reader's own asserts still run.  No file is written.
It records, for each source file and each comparison idiom, the number of passing comparisons and
the smallest certified margin.  Two numbers per idiom:
    abs  = smallest integer surplus (strictly positive when the comparison passes),
    rel  = smallest surplus divided by the quantity it is compared with (the relative margin).
Idioms (the final 'exclusion' comparison of the cleanroom / programme / minimum13 readers):
    S1  shared():   sums[-1] > target                          (surplus sums-target, vs target)
    S2  shared():   left + right > need                        (surplus left+right-need, vs target)
    D1  direct:     neg > 8 * pos                              (vs 8*pos)
    D2  direct:     neg > target + 8 * pos                     (vs target+8*pos)
    D3  one-liner:  if neg>8*pos:return True                   (vs 8*pos)
    T1  integer:    return total > 0 / total>0                 (surplus total, abs only)
The minimum is taken over every comparison that PASSES (a lower bound for the accepted boxes).
A margin of exactly 0 can never be recorded, because every idiom is a strict '>' on integers.
"""
import sys, re, runpy
from fractions import Fraction

STATS = {}


def rec(path, kind, margin, ref=None):
    s = STATS.setdefault((path, kind), [0, None, None])
    s[0] += 1
    if s[1] is None or margin < s[1]:
        s[1] = margin
    if ref:
        r = Fraction(margin, ref) if ref > 0 else None
        if r is not None and (s[2] is None or r < s[2]):
            s[2] = r


RULES = [
    ("S1", re.compile(r"^(\s*)if not exact and sums\[-1\] > target:\n(\s*)return True\n", re.M),
     lambda p, m: f"{m.group(1)}if not exact and sums[-1] > target:\n{m.group(2)}_REC({p!r},'S1',sums[-1]-target,target)\n{m.group(2)}return True\n"),
    ("S2", re.compile(r"^(\s*)if left \+ right > need:\n(\s*)return True\n", re.M),
     lambda p, m: f"{m.group(1)}if left + right > need:\n{m.group(2)}_REC({p!r},'S2',left+right-need,target)\n{m.group(2)}return True\n"),
    ("D1", re.compile(r"^(\s*)if neg > 8 \* pos:\n(\s*)return True\n", re.M),
     lambda p, m: f"{m.group(1)}if neg > 8 * pos:\n{m.group(2)}_REC({p!r},'D1',neg-8*pos,8*pos)\n{m.group(2)}return True\n"),
    ("D2", re.compile(r"^(\s*)if neg>target\+8\*pos:\n(\s*)return True\n", re.M),
     lambda p, m: f"{m.group(1)}if neg>target+8*pos:\n{m.group(2)}_REC({p!r},'D2',neg-target-8*pos,target+8*pos)\n{m.group(2)}return True\n"),
    ("D3", re.compile(r"^(\s*)if neg>8\*pos:return True\n", re.M),
     lambda p, m: f"{m.group(1)}if neg>8*pos:\n{m.group(1)}    _REC({p!r},'D3',neg-8*pos,8*pos)\n{m.group(1)}    return True\n"),
    ("T1", re.compile(r"^(\s*)return total ?> ?0\n", re.M),
     lambda p, m: f"{m.group(1)}(_REC({p!r},'T1',total,None) if total > 0 else None)\n{m.group(1)}return total > 0\n"),
]


def instrument(path, src):
    for name, pat, fn in RULES:
        src = pat.sub(lambda m, fn=fn: fn(path, m), src)
    return src


def run_path(path, init_globals=None, run_name=None):
    path = str(path)
    src = instrument(path, open(path, encoding="utf-8").read())
    g = {"__name__": run_name or "<run_path>", "__file__": path, "_REC": rec}
    if init_globals:
        g.update(init_globals)
    exec(compile(src, path, "exec"), g)
    return g


runpy.run_path = run_path
main = sys.argv[1]
sys.argv = [main] + sys.argv[2:]
try:
    run_path(main, run_name="__main__")
finally:
    for (p, k), (n, a, r) in sorted(STATS.items()):
        short = p.split("monostable-9-through-13/")[-1]
        print(f"MARGIN\t{short}\t{k}\t{n}\tabs={a}\trel={float(r) if r is not None else ''}", file=sys.stderr)
