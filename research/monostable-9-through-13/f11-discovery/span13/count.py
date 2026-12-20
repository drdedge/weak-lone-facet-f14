"""Two independent checks of the three sufficient height-six conditions."""

from collections import Counter
import json
import runpy
from pathlib import Path
from hashlib import sha256
from functools import cache

base = Path(__file__).resolve().parent.parent
depth = runpy.run_path(str(base / "outer13/census.py"))["depth"]
lib = runpy.run_path(str(base.parent / "ace-v4/multiratio/replay.py"))


def applies(row):
    paths = depth(row)
    if max(map(len, paths)) != 6:
        return None
    if len({p[1] for p in paths if len(p) >= 4}) == 1:
        return "pivot"
    ends = [p for p in paths if len(p) == 6]
    if len({p[1] for p in paths if len(p) >= 3}) != 2:
        return None
    if len({p[1] for p in paths if len(p) >= 5}) != 1:
        return None
    if len(ends) == 1:
        return "unique"
    if len({p[2] for p in paths if len(p) >= 4 and p[1] == ends[0][1]}) == 1:
        return "switch"
    return None


@cache
def height(tree):
    return max((1 + height(c) for c in tree), default=0)


def direct(t):
    if height(t) != 6:
        return None
    groups = sorted((v for a in t for v in a if v), key=height)
    if len(groups) == 1 or height(groups[-2]) < 2:
        return "pivot"
    if len(groups) != 2 or height(groups[0]) > 2:
        return None
    v = groups[-1]
    if all(sum(height(c) == height(a) - 1 for c in a) == 1 for a in spine(v)):
        return "unique"
    if sum(bool(c) for c in v) == 1:
        return "switch"
    return None


def spine(t):
    while t:
        yield t
        t = max(t, key=height)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("assertions required")
    raw = (base / "focus/open.jsonl").read_bytes()
    assert (
        sha256(raw).hexdigest()
        == "e8e5cc57abe0e282ba3c61cc093007a94322a13afee222af1d5cb9e574643ea2"
    )
    for doc in map(json.loads, raw.splitlines()):
        n = doc["facets"]
        trees = lib["trees_N"](n)
        results = [applies(lib["parent_array"](t)) for t in trees]
        assert results == [direct(t) for t in trees]
        residual = [i for i in doc["remaining"] if height(trees[i]) == 6]
        stats = Counter(results[i] for i in residual)
        print(n, doc["central_credit"], len(residual), stats)
        key = n, doc["central_credit"]
        assert (
            tuple(stats[k] for k in ("pivot", "unique", "switch", None))
            == {
                (11, False): (0, 1, 0, 0),
                (11, True): (0, 0, 0, 0),
                (12, False): (1, 8, 1, 2),
                (12, True): (1, 7, 1, 0),
                (13, False): (7, 48, 11, 25),
                (13, True): (7, 47, 11, 23),
            }[key]
        )
