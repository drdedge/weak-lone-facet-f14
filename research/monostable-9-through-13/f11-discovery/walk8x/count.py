"""Read-only census versus the frozen 444d968d ledger."""

from pathlib import Path
import runpy
import json
from hashlib import sha256
from functools import cache

root = Path(__file__).resolve().parent.parent
depth = runpy.run_path(str(root / "outer13/census.py"))["depth"]
lib = runpy.run_path(str(root.parent / "ace-v4/multiratio/replay.py"))
prior = runpy.run_path(str(root / "walk13/count.py"))["applies"]


def applies(row):
    paths = depth(row)
    return max(map(len, paths)) == 8 and all(
        len({p[:k] for p in paths if len(p) >= d}) == 1
        for k, d in ((2, 3), (3, 4), (4, 6), (5, 8))
    )


@cache
def height(tree):
    return max((height(c) + 1 for c in tree), default=0)


@cache
def reach(tree, d, h):
    if not d:
        return int(height(tree) >= h)
    return sum(reach(c, d - 1, h - 1) for c in tree)


def check():
    if not __debug__:
        raise RuntimeError("assertions required")
    data = (root / "focus/open.jsonl").read_bytes()
    assert (
        sha256(data).hexdigest()
        == "e8e5cc57abe0e282ba3c61cc093007a94322a13afee222af1d5cb9e574643ea2"
    )
    for row in map(json.loads, data.splitlines()):
        if not row["central_credit"]:
            continue
        n = row["facets"]
        parents = [lib["parent_array"](v) for v in lib["trees_N"](n)]
        raw = {i for i, v in enumerate(parents) if applies(v)}
        assert raw == {
            i
            for i, t in enumerate(lib["trees_N"](n))
            if height(t) == 8
            and all(reach(t, k, d) == 1 for k, d in ((2, 3), (3, 4), (4, 6), (5, 8)))
        }
        live = set(row["remaining"])
        other = {i for i, v in enumerate(parents) if prior(v)}
        result = (
            len(raw),
            len(raw & live),
            len((raw & live) - other),
            len(live - other - raw),
        )
        print(n, *result)
        assert (
            result
            == {11: (41, 9, 1, 10), 12: (166, 50, 9, 78), 13: (580, 215, 50, 493)}[n]
        )


if __name__ == "__main__":
    check()
