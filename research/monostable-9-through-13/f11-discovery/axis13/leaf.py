"""Extra leaves at the fifth and sixth ancestors. Run after arc.py."""

from pathlib import Path
import runpy

here = Path(__file__).resolve().parent
arc = runpy.run_path(str(here / "arc.py"))
stem = arc["stem"]


def applies(t):
    # The first five rows are unique. At depths six and seven ignore leaves.
    for _ in range(5):
        if len(t) != 1:
            return False
        t = t[0]
    for _ in range(2):
        nonleaves = [u for u in t if u]
        if len(nonleaves) != 1:
            return False
        t = nonleaves[0]
    layer = [t]
    for _ in range(4):
        layer = [v for u in layer for v in u]
    return layer == [()]


def main():
    if not __debug__:
        raise RuntimeError("enable assertions")
    T, PI, C = (arc[k] for k in ("T", "PI", "C"))
    stem["tr"]["constants"]()
    cuts = [v * T // 100 for v in [100, 10, 16, 5, 13, 35, 55, 80]]
    assert arc["H"] == 11
    assert arc["cuts"][:7] == cuts[:7]
    assert 3 * min(cuts[5:7]) > T and 5 * cuts[7] == 4 * T
    assert 4 * C(7, 3 * PI // 4) < 3 * T
    assert 2 * C(5, PI) < T
    counts = [arc["run"](i, 11, cuts, (5, 6)) for i in (6, 7)]
    assert counts == [92, 106]
    print("Additional late crossing boxes", counts)
    lib = runpy.run_path(str(here.parents[1] / "ace-v4/multiratio/replay.py"))
    trees = lib["trees_N"](13)
    hits = [i for i, t in enumerate(trees) if applies(t)]
    assert hits == [12418, 12457, 12474, 12480, 12483]
    print("Thirteen-label tree IDs", hits)


if __name__ == "__main__":
    main()
