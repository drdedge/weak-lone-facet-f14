"""Read-only census versus the frozen 444d968d ledger."""

from pathlib import Path
import runpy
import json
from hashlib import sha256
from collections import Counter

root = Path(__file__).resolve().parent.parent
depth = runpy.run_path(str(root / "outer13/census.py"))["depth"]
lib = runpy.run_path(str(root.parent / "ace-v4/multiratio/replay.py"))
route = runpy.run_path(str(root / "audit-arms/route.py"))


def applies(row):
    paths = depth(row)
    h = max(map(len, paths))
    if h not in (7, 8):
        return False
    tests = ((2, 4), (3, 5), (4, 7)) if h == 7 else ((1, 2), (3, 5), (4, 6), (5, 8))
    return all(len({p[:k] for p in paths if len(p) >= d}) == 1 for k, d in tests)


def direct(t):
    def height(tree):
        return max((1 + height(v) for v in tree), default=0)

    def count(tree, level, target):
        if level == 0:
            return int(height(tree) >= target)
        return sum(count(sub, level - 1, target - 1) for sub in tree)

    def seven(tree):
        return all(count(tree, k, d) == 1 for k, d in ((2, 4), (3, 5), (4, 7)))

    if height(t) == 7:
        return seven(t)
    if height(t) == 8:
        arms = [c for c in t if c]
        return len(arms) == 1 and seven(arms[0])
    return False


def check():
    if not __debug__:
        raise RuntimeError("assertions required")
    data = (root / "focus/open.jsonl").read_bytes()
    assert (
        sha256(data).hexdigest()
        == "e8e5cc57abe0e282ba3c61cc093007a94322a13afee222af1d5cb9e574643ea2"
    )
    for record in map(json.loads, data.splitlines()):
        if not record["central_credit"]:
            continue
        n = record["facets"]
        t = lib["trees_N"](n)
        p = [lib["parent_array"](v) for v in t]
        wins = {i for i, x in enumerate(p) if applies(x)}
        assert wins == {i for i, v in enumerate(t) if direct(v)}
        live = set(record["remaining"])
        hits = wins & live

        def counts(ids):
            return Counter(max(lib["depths"](p[i])) for i in ids)

        assert (len(live), counts(wins), counts(hits)) == {
            11: (19, {7: 134, 8: 42}, {8: 8}),
            12: (142, {7: 465, 8: 176}, {7: 10, 8: 45}),
            13: (815, {7: 1471, 8: 641}, {7: 69, 8: 203}),
        }[n]
        print(n, len(live), counts(wins), counts(hits), len(live - wins))
        if n == 13:
            tag = Counter(
                route["route12"](set(route["signature"](t[i])))
                for i in hits
                if max(lib["depths"](p[i])) == 7
            )
            assert tag == {"walk1": 47, "walk2": 8, "walk3": 7, None: 7}
            print(tag)


if __name__ == "__main__":
    check()
