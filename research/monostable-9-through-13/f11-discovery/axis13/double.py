"""Two deepest siblings and three levels of side leaves."""

from pathlib import Path
import runpy

base = Path(__file__).resolve().parent
twin = runpy.run_path(str(base / "twin.py"))
crown = runpy.run_path(str(base / "crown.py"))
lib = crown["lib"]


def applies(t):
    h = max(lib["depths"](lib["parent_array"](t)))
    if h > 11:
        return False
    for _ in range(11 - h):
        t = (t,)
    for _ in range(4):
        if len(t) != 1:
            return False
        t = t[0]
    for _ in range(3):
        nonleaves = [v for v in t if v]
        if len(nonleaves) != 1:
            return False
        t = nonleaves[0]
    layer = [t]
    for _ in range(3):
        layer = [u for v in layer for u in v]
    return layer == [((), ())]


def independent(parents):
    paths = [()]
    for i, j in enumerate(parents, 1):
        paths.append(paths[j] + (i,))
    h = max(map(len, paths))

    def one(d, reach):
        return d <= 0 or len({p[:d] for p in paths if len(p) >= reach}) == 1

    return (
        h <= 11
        and sum(len(p) == h for p in paths) == 2
        and one(h - 1, h - 1)
        and all(one(d, d) for d in range(1, h - 6))
        and all(one(d, d + 1) for d in range(h - 6, h - 3))
    )


def check():
    if not __debug__:
        raise RuntimeError("enable assertions")
    twin["arc"]["stem"]["tr"]["constants"]()
    T = twin["T"]
    assert 20 * twin["C"](5, twin["PI"]) < 7 * T
    assert twin["cuts"][:7] == crown["f"]["cuts"][:7]
    boxes = twin["run"](5, (4,))
    assert boxes == 300
    print("Fifth crossing boxes", boxes)
    trees = lib["trees_N"](13)
    hits = {i for i, t in enumerate(trees) if applies(t)}
    assert hits == {
        i for i, t in enumerate(trees) if independent(lib["parent_array"](t))
    }
    print("Padded shapes", len(hits))
    assert len(hits) == 372 and 12051 in hits


if __name__ == "__main__":
    check()
