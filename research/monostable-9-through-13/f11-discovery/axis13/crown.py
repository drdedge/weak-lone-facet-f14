"""Joint allowance at depths five through seven and repeated initial rows."""

from pathlib import Path
import runpy

base = Path(__file__).resolve().parent
f = runpy.run_path(str(base / "fifth.py"))
arc = f["arc"]
six = runpy.run_path(str(base / "six.py"))["applies"]
lib = runpy.run_path(str(base.parents[1] / "ace-v4/multiratio/replay.py"))


def bound(i, j, p, q, m, z, x, r, floor, v):
    if j == 4:
        return f["leaf"](i, j, p, q, m, z, x, r, floor, v)
    assert j in (5, 6)
    return f["up"](r - v, 2)


def crown(t):
    for _ in range(4):
        if len(t) != 1:
            return False
        t = t[0]
    for _ in range(3):
        nonleaves = [u for u in t if u]
        if len(nonleaves) != 1:
            return False
        t = nonleaves[0]
    layer = [t]
    for _ in range(4):
        layer = [u for v in layer for u in v]
    return layer == [()]


def applies(t):
    h = max(lib["depths"](lib["parent_array"](t)))
    if h > 11:
        return None
    for _ in range(11 - h):
        t = (t,)
    d = lib["depths"](lib["parent_array"](t))
    if six(d):
        return "six"
    if crown(t):
        return "crown"
    if (
        d.count(10) == 1
        and d.count(11) <= 2
        and all(d.count(i) == 1 for i in range(1, 8))
    ):
        return "twin"
    return None


def independent(p):
    paths = [()]
    for i, j in enumerate(p, 1):
        paths.append(paths[j] + (i,))
    h = max(map(len, paths))
    if h > 11:
        return False

    def unique(d, last):
        return d <= 0 or len({p[:d] for p in paths if len(p) >= last}) == 1

    def one(k):
        return unique(k, k)

    deepest = sum(len(p) == h for p in paths)
    if (
        deepest == 1
        and all(one(d) for d in range(1, h - 6))
        and all(unique(d, d + 1) for d in range(h - 6, h - 3))
    ):
        return True
    return one(h - 1) and (
        (deepest == 1 and all(one(d) for d in range(1, h - 4)))
        or (deepest <= 2 and all(one(d) for d in range(1, h - 3)))
    )


def check():
    if not __debug__:
        raise RuntimeError("enable assertions")
    arc["stem"]["tr"]["constants"]()
    assert f["cuts"] == [i * arc["T"] // 100 for i in (100, 10, 16, 5, 13, 35, 55, 80)]
    assert 8 * arc["C"](5, arc["PI"]) < 3 * arc["T"]
    assert 4 * arc["C"](7, 3 * arc["PI"] // 4) < 3 * arc["T"]
    counts = [arc["run"](i, 11, f["cuts"], (4, 5, 6), 0, bound) for i in (5, 6, 7)]
    print("Side leaves", counts)
    assert counts == [275, 111, 146]


def count(records):
    trees = lib["trees_N"](13)
    result = {i: applies(t) for i, t in enumerate(trees) if applies(t)}
    assert set(result) == {
        i for i, t in enumerate(trees) if independent(lib["parent_array"](t))
    }
    assert len(result) == 3609
    for record in records:
        wins = {i: result[i] for i in record["remaining"] if i in result}
        assert set(wins) == {
            11881,
            11985,
            12024,
            12041,
            12047,
            12050,
            12360,
            12429,
            12462,
        }
        print(
            "Height eleven including copied roots",
            len(result),
            record["central_credit"],
            wins,
        )
        record["remaining"] = [i for i in record["remaining"] if i not in wins]
        yield record


if __name__ == "__main__":
    check()
