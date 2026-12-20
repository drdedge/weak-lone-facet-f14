"""Constants and census for the sixth-level stopping argument."""

from pathlib import Path
import runpy

where = Path(__file__).resolve().parent
axis = runpy.run_path(str(where / "check.py"))
arc = runpy.run_path(str(where / "arc.py"))


def applies(depths):
    return max(depths) == 11 and all(
        depths.count(j) == 1 for j in (1, 2, 3, 4, 5, 6, 10, 11)
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    axis["constants"]()
    assert arc["C"](7, arc["PI"]) < arc["cuts"][6]
    lib = runpy.run_path(str(where.parents[1] / "ace-v4/multiratio/replay.py"))
    hits = [
        i
        for i, t in enumerate(lib["trees_N"](13))
        if applies(lib["depths"](lib["parent_array"](t)))
    ]
    assert hits == [12457, 12474, 12480]
    print("Thirteen-label tree IDs", hits)
