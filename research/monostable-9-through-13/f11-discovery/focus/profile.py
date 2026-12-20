"""Compress side-slot profiles by disjoint depth intervals. No geometric replay."""

from collections import Counter
from pathlib import Path
from math import comb
import runpy
import sys

HERE = Path(__file__).resolve().parent
ledger = runpy.run_path(str(HERE / "ledger.py"))["ledger"]


def templates(k, q, start=0):
    if q == 0:
        yield ()
        return
    for i in range(start, k + 1):
        for n in range(1, q + 1):
            for rest in templates(k, q - n, i + n + 1):
                yield ((i, n),) + rest


def count(k, q):
    if not q:
        return 1
    return (
        k
        + 1
        + sum(
            comb(t - 1, r - 2) * comb(k - t + 1, r)
            for r in range(2, q + 1)
            for t in range(r - 1, min(q, k + 1))
        )
    )


def merge(k, a):
    out = []
    for i in range(k + 1):
        d = [j for h, j in a if h == i]
        if not d:
            continue
        assert all(i < j <= i + r for r, j in enumerate(d, 1))
        if out and out[-1][0] + out[-1][1] >= i:
            h, n = out.pop()
            out.append((h, n + len(d)))
        else:
            out.append((i, len(d)))
    return tuple(out)


def slots(b):
    return tuple((i, i + t) for i, n in b for t in range(1, n + 1))


def by_gaps(a):
    # Independent scan of slots in order. A new block opens beyond
    # the currently assigned terminal depth.
    out = []
    end = -1
    for i, j in a:
        if i > end:
            out.append([i, 0])
            end = i
        end += 1
        out[-1][1] += 1
        assert j <= end
    return tuple(map(tuple, out))


def profile(row):
    paths = [()]
    for i, p in enumerate(row, 1):
        paths.append(paths[p] + (i,))

    def common(v, w):
        i = 0
        while i < min(len(v), len(w)) and v[i] == w[i]:
            i += 1
        return i

    for w in paths:
        if len(w) >= 4:
            yield (
                len(w),
                tuple(
                    sorted((common(v, w), len(v)) for v in paths if v != w[: len(v)])
                ),
            )


def main(probes, frontier, geometry):
    trees, rows, live, miss, tag = ledger(probes, frontier, geometry)
    target = set()
    for k in range(13):
        temp = set(templates(k, 12 - k))
        assert len(temp) == count(k, 12 - k)
        if k <= 6:
            assert len(temp) == 2**k
        if k >= 4:
            target.update((k, b) for b in temp)
    assert len(target) == 594
    for ids, totals, levels in [
        (live & miss, (695, 5107, 4559, 553), [16, 32, 62, 102, 142, 130, 56, 12, 1]),
        (live, (1272, 8258, 7028, 571), [16, 32, 63, 109, 152, 130, 56, 12, 1]),
        (
            range(len(rows)),
            (12486, 57714, 36625, 594),
            [16, 32, 64, 120, 163, 130, 56, 12, 1],
        ),
    ]:
        data = Counter(pair for i in ids for pair in profile(rows[i]))
        out = set()
        for k, a in data:
            b = merge(k, a)
            assert b == by_gaps(a)
            assert (k, b) in target
            assert len(a) == 12 - k
            assert all(
                u <= i and v >= j for (i, j), (u, v) in zip(a, slots(b), strict=True)
            )
            out.add((k, b))
        assert (len(ids), sum(data.values()), len(data), len(out)) == totals
        counts = Counter(k for k, b in out)
        assert [counts[k] for k in range(4, 13)] == levels
        print(*totals, levels)
    assert out == target
    # Siblings can merge in the projection envelope even though
    # neither polar row blocks the other, in units of 1/20.
    assert 15 * 20 > 15**2 + 8**2 > 15**2 - 8**2


if __name__ == "__main__":
    main(*sys.argv[1:])
