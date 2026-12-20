"""One depth-two pivot, arbitrary branching and six levels."""

from pathlib import Path
import runpy

s = runpy.run_path(str(Path(__file__).resolve().parent.parent / "height5-new/stage.py"))
T, PI, C, compare, up, rec, coshi, coslo = (
    s[k] for k in ("T", "PI", "C", "compare", "up", "rec", "coshi", "coslo")
)
G = 26 * T // 100


def first(a, b):
    return compare("pivot", a, b, up(T + coshi(a), 2), 3 * C(5, PI - b), lambda d: 0, 0)


def second(a, b):
    def extra(d):
        return max(C(5, PI - abs(d)), up(C(4, PI - abs(d) - G) * 100, 92))

    return compare("last", a, b, coshi(a), 3 * C(4, PI - b), extra, 0)


def check():
    if not __debug__:
        raise RuntimeError("assertions required")
    s["tr"]["constants"]()
    assert 3 * C(4, PI - G) < coslo(G)
    assert 100 * coslo(G) > 3 * 92 * C(5, PI)
    assert 3 * coshi(13 * T // 10) < T
    n = rec(first, G, 2 * T), rec(second, T // 4, 13 * T // 10)
    assert n == (30, 16)
    print(n)


if __name__ == "__main__":
    check()
