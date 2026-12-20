"""Census for crossing proofs with a common stem."""

from pathlib import Path
import runpy
import json
from collections import Counter

base = Path(__file__).resolve().parent.parent
lib = runpy.run_path(str(base.parent / "ace-v4/multiratio/replay.py"))
depth = runpy.run_path(str(base / "outer13/census.py"))["depth"]


def applies(row):
    depths = Counter(map(len, depth(row)))
    h = max(depths)
    return h in (9, 10) and all(
        depths[j] == 1 for j in range(2 if h == 9 else 1, h - 2)
    )


def direct(t):
    def height(t):
        return max((height(c) + 1 for c in t), default=0)

    h = height(t)
    if h not in (9, 10):
        return False
    if h == 9:
        if len([c for c in t if c]) != 1:
            return False
        t = next(c for c in t if c)
    for _ in range(5 if h == 9 else 7):
        if len(t) != 1:
            return False
        t = t[0]
    return True


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("assertions required")
    for doc in map(json.loads, (base / "focus/open.jsonl").read_text().splitlines()):
        if not doc["central_credit"]:
            continue
        n = doc["facets"]
        ts = lib["trees_N"](n)
        hits = {i for i, t in enumerate(ts) if applies(lib["parent_array"](t))}
        assert hits == {i for i, t in enumerate(ts) if direct(t)}
        print(
            n,
            len(hits),
            Counter(
                max(lib["depths"](lib["parent_array"](ts[i])))
                for i in hits.intersection(doc["remaining"])
            ),
        )
