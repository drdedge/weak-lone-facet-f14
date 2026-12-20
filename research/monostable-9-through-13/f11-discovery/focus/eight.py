"""Shared height eight from seven tests of the private triangle lemma."""

from pathlib import Path
import runpy
import sys

HERE = Path(__file__).resolve().parent
fan = runpy.run_path(str(HERE.parent / "outer13/triangle.py"))
T, PI = fan["T"], fan["PI"]
coshi, coslo, sinhi = (fan[k] for k in ["coshi", "coslo", "sinhi"])
up, C = fan["up"], fan["bound"]
fan["TESTS"]["first"] = 8, 2


def check():
    if not __debug__:
        raise RuntimeError("enable assertions")
    fan["constants"]()
    assert 2 * coshi(2 * T) < 0
    assert 3 * C(8, PI) * 5 < 8 * T
    assert sinhi(780000000) < coslo(780000000)

    def cover(test, wide, a, b=2 * T):
        def extra(d):
            right = up(8 * sinhi(d), 5)
            left = up(8 * sinhi(-d), 5) if wide else sinhi(-d)
            return -coslo(abs(d)) + max(right, left)

        cap = coshi(a) if test in ("first", "six") else fan["radius"](test, a)
        y = 3 * C(fan["TESTS"][test][0], PI - b)
        if fan["compare"](
            test,
            a,
            b,
            cap,
            y,
            extra if test not in ("first", "six") else lambda _: 0,
            3 if wide else 0,
        ):
            return 1
        assert b - a > 1
        c = (a + b) // 2
        return cover(test, wide, a, c) + cover(test, wide, c, b)

    counts = [cover("first", False, 780000000)]
    for wide in (False, True):
        counts += [
            cover(test, wide, start)
            for test, start in [
                ("outer", T // 2),
                ("middle", fan["CUT"]),
                ("last", fan["CUT"]),
            ]
        ]
    print("Closed intervals", counts, sum(counts))
    fan["TESTS"]["six"] = 6, 2
    start = 450000000
    assert 2 * start < PI and 81 * sinhi(start) < 40 * coslo(start)
    six = cover("six", False, start)
    assert six == 8
    print("First step at height six", six)
    assert counts == [5, 19, 43, 18, 31, 18, 10]


base = runpy.run_path(str(HERE.parent / "outer13/census.py"))


def applies(row):
    paths = base["depth"](row)
    return row.count(0) == 1 and base["seven"]([p[1:] for p in paths if p])


def counts(frontier, geometry):
    arms = runpy.run_path(str(HERE.parent / "compare_arms.py"))
    for n, rows, live in arms["snapshots"](frontier, geometry):
        raw = {i for i, r in enumerate(rows) if applies(r)}
        live = {
            i
            for i in live
            if not (
                arms["arm"]["applies"](rows[i])
                or arms["leaf"]["applies"](rows[i])
                or arms["two"]["profile"](rows[i])
            )
        }
        print(n, len(raw), len(raw & live))


if __name__ == "__main__":
    check()
    counts(*sys.argv[1:])
