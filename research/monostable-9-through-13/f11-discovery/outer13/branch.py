"""One advance with arbitrary root leaves, separate from the first census."""

from pathlib import Path
import runpy
import sys

HERE = Path(__file__).resolve().parent
fan = runpy.run_path(str(HERE / "triangle.py"))
base = runpy.run_path(str(HERE / "census.py"))
T, PI, CUT = fan["T"], fan["PI"], fan["CUT"]
up, bound = fan["up"], fan["bound"]
coslo, coshi, sinhi = fan["coslo"], fan["coshi"], fan["sinhi"]


def box(test, wide, a, b):
    factors = fan["TESTS"][test][0]
    y1 = 3 * bound(factors, PI - b)
    if test == "stem":
        bad = max(
            up(20 * T, 33),
            4 * (T - coslo(b)),
            up(5 * sinhi(b), 4) if b < T else 2 * T,
        )
        cap = min(coshi(a), bad)
        if b <= 900000000:
            y1 = min(y1, up(T * 3 * bound(7, PI), coslo(b)))
        return fan["compare"](test, a, b, cap, y1, lambda _: 0, 0)

    def extra(d):
        axial = up(33 * T - 28 * coslo(abs(d)), 10)
        right = up(8 * sinhi(d), 5)
        left = up((8 if wide else 3) * sinhi(-d), 5)
        return up(axial + max(right, left), 4)

    return fan["compare"](
        test, a, b, fan["radius"](test, a), y1, extra, 10 if wide else 0
    )


def cover(test, wide, a=CUT, b=2 * T):
    if box(test, wide, a, b):
        return 1
    assert b - a > 1, (test, a, b)
    m = (a + b) // 2
    return cover(test, wide, a, m) + cover(test, wide, m, b)


def check():
    if not __debug__:
        raise RuntimeError("enable assertions")
    fan["constants"]()
    assert 5 * coslo(900000000) > 3 * T
    assert 2 * 900000000 < PI
    lower = coslo(400000000)
    bad = max(up(20 * T, 33), 4 * (T - lower), up(5 * sinhi(400000000), 4))
    assert lower * T > bad * 3 * bound(7, PI)
    counts = [
        cover("stem", False, 400000000),
        *(cover(test, wide) for test in ("pivot", "last") for wide in (False, True)),
    ]
    assert counts == [10, 37, 82, 18, 13]
    print("Root leaf intervals", counts, sum(counts))


def applies(p):
    paths = base["depth"](p)
    starts = {v[0] for v in paths if len(v) >= 2}
    if len(starts) != 1:
        return False
    return base["direct"]([v[1:] for v in paths if v and v[0] in starts])


def census(frontier, geometry):
    wider = runpy.run_path(str(HERE.parent / "wider.py"))
    for n, tables, live in wider["remaining"](frontier, geometry):
        a, b = wider["wins"](tables, live)
        todo = live - a - b
        raw = {i for i, p in enumerate(tables) if applies(p)}
        hits = {i for i in todo & raw if not base["applies"](tables[i])}
        print(n, len(raw), len(todo & raw), len(hits))
        assert len(hits) == {12: 18, 13: 99}[n]
        yield n, hits


if __name__ == "__main__":
    check()
    list(census(*sys.argv[1:]))
