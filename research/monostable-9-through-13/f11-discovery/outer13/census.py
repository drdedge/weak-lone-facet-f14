"""Private F12–F13 comparison. Supply the two wider.py snapshot arguments."""

from pathlib import Path
from collections import Counter
import runpy
import sys

HERE = Path(__file__).resolve().parent


def depth(p):
    paths = [()]
    for i, j in enumerate(p, 1):
        paths.append(paths[j] + (i,))
    return paths


def direct(paths):
    if max(map(len, paths)) > 6:
        return False
    return (
        len({q[:2] for q in paths if len(q) > 3}) == 1
        and len({q[:3] for q in paths if len(q) == 6}) <= 1
    )


def seven(paths):
    return max(map(len, paths)) == 7 and all(
        len({q[:i] for q in paths if len(q) >= j}) == 1
        for i, j in [(2, 3), (3, 4), (4, 7)]
    )


def cost(p):
    """First applicable stem length, then code 7 for the separate case."""
    paths = depth(p)
    extra = seven(paths)
    for drop in range(3):
        if direct(paths):
            return drop
        if sum(len(q) == 1 for q in paths) != 1:
            break
        paths = [q[1:] for q in paths if q]
    return 7 if extra else None


def applies(p):
    return cost(p) is not None


def census(frontier, geometry):
    w = runpy.run_path(str(HERE.parent / "wider.py"))
    for n, tables, live in w["remaining"](frontier, geometry):
        a, b = w["wins"](tables, live)
        todo = live - a - b
        raw = {i for i, p in enumerate(tables) if applies(p)}
        hits = todo & raw
        stats = Counter(
            (max(map(len, depth(tables[i]))), cost(tables[i])) for i in hits
        )
        counts = len(raw), len(live & raw), len(hits), len(todo - hits)
        assert counts == {12: (3648, 366, 350, 264), 13: (9227, 2355, 2005, 1378)}[n]
        print(n, counts, sorted(stats.items()))
        yield n, hits


if __name__ == "__main__":
    runpy.run_path(str(HERE / "triangle.py"))["check"]()
    list(census(*sys.argv[1:]))
