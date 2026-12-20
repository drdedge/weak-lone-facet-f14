"""Verify membership and counts, not the numerical kernels. Run from the crate."""
import re
from fractions import Fraction
from pathlib import Path

if not __debug__:
    raise SystemExit("Run without -O")

S = 2**48
logs = Path("logs")


def parent(mode, index):
    gamma = (-S, -(49*S//50)) if mode == "a" else (-49*S//50, -(4*S//5))
    box = [(-S, S), (0, S), (S//10, (7926*S+9999)//10000), (4*S//5, S), gamma]
    weights = (3, 4, 3, 4, 1)
    assert 0 <= index < 4096
    for bit in format(index, "012b"):
        scores = [(h-l)*w for (l, h), w in zip(box, weights)]
        k = scores.index(max(scores))
        lo, hi = box[k]
        cut = (lo+hi)//2
        assert lo < cut < hi
        box[k] = (lo, cut) if bit == "0" else (cut, hi)
    return box


trees = {}
for mode in "ab":
    for source in ("local", "parts"):
        prefix = f"c27up_g0{mode}_tri2"
        path = logs / f"{prefix}-{source}-gcp.log"
        stream = iter(path.read_text().splitlines())
        for line in stream:
            if line.startswith("rust66_s66p_tail cmd="):
                line = next(stream)
            i = int(re.match(r".*\[part=(\d+)/4096\]", line)[1])
            label = f"{prefix}[part={i}/4096]"
            assert line == f"{label} box={parent(mode,i)} scale={S} parent_nodes_total=4095"
            result = next(stream)
            assert result.startswith(label + " | PASS | ") and next(stream) == "rc=0"
            n, l, counts = re.search(r"nodes (\d+) \| leaves (\d+) \{([^}]+)\}", result).groups()
            assert sum(map(int, re.findall(r": (\d+)", counts))) == int(l)
            assert (mode, i) not in trees and int(n)+1 == 2*int(l)
            trees[mode, i] = int(n), int(l)

assert len(trees) == 8179
text = (logs / "tail13-gcp.log").read_text()
records, control = text.split("$ tail13 --parents\n")[1].split("rc=0\n$ tail13 --control\n")
assert control.startswith("UNRESOLVED no_A_cut ") and control.endswith("rc=1\n")
stream = iter(records.splitlines())
for line in stream:
    key, *coords = re.fullmatch(r"([ab]-\d+) \[(.+)\] \[(.+)\]", line).groups()
    mode, i = key[0], int(key[2:])
    assert (mode, i) not in trees
    lo, hi = [[Fraction(int(x), 10**6) for x in row.split(", ")] for row in coords]
    assert len(lo) == len(hi) == 5
    b = [(Fraction(x, S), Fraction(y, S)) for x, y in parent(mode, i)]
    for j, k in enumerate((0, 2, 1, 3)):
        assert lo[j] <= b[k][0] < b[k][1] <= hi[j]
    assert lo[4] <= (1+b[4][0])/2 < (1+min(b[4][1], Fraction(-4, 5)))/2 <= hi[4]
    n, l, e, gap = map(int, re.fullmatch(
        r"PASS nodes=(\d+) leaves=(\d+) empty=(\d+) min_gap=(\d+)", next(stream)
    ).groups())
    assert n+1 == 2*l and gap > 0 and e <= l
    trees[mode, i] = n, l

assert len(trees) == 8192
for mode in "ab":
    nodes, leaves = 4095, 0
    for i in range(4096):
        n, l = trees[mode, i]
        nodes += n
        leaves += l
    assert nodes+1 == 2*leaves
    print(f"g0{mode} parents=4096 nodes={nodes} leaves={leaves}")
