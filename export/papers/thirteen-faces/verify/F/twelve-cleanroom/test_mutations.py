"""Negative tests run on in-memory copies, never editing input files."""

import runpy
from pathlib import Path


def rejects(fn, *args):
    try:
        fn(*args)
    except ArithmeticError:
        return
    raise ArithmeticError("mutation accepted")


def main():
    root = Path(__file__).resolve().parent
    first = runpy.run_path(str(root / "verify_twelve.py"))
    other = runpy.run_path(str(root / "independent_audit.py"))
    stream = first["load"]("spines.json")["4_402_0"]

    def replay1(data):
        first["spine"]("4_402_0", data)

    def replay2(data):
        other["stream"](data, other["cuts"](4), (4, 0, 2), 0)

    for replay in [replay1, replay2]:
        replay(stream)
        rejects(replay, stream[:-1])
        rejects(replay, stream + [0])
        rejects(replay, [0])
        # Negating tilt changes the height on the very same fan.
        altered = [
            ([n, -s, t] if isinstance(x, list) else x)
            for x in stream
            for n, s, t in [x if isinstance(x, list) else (0, 0, 0)]
        ]
        rejects(replay, altered)
    # Regression for the old radius search beyond the maximum projection.
    box = (13184, 13312, 71874998, 72916665)
    D = (0, 0, 0, 7)
    probe = [14, 13, 0]
    if first["test"](3, other["cuts"](10), D, 0, box, probe) is not None:
        raise ArithmeticError("stale parent bound accepted")
    rejects(other["verify_box"], box, other["cuts"](10), D, 0, probe)
    print("Both readers rejected the superseded parent-radius probe.")
    menu, code = first["load"]("forks.json")["55"]
    for replay in [first["replay_pair"], other["fork"]]:
        rejects(replay, "55", (menu, code[1:]))
        rejects(replay, "55", (menu, code[: code.index("#")] + "#"))
        rejects(replay, "55", (menu, "#"))
        rejects(replay, "55", (menu, code[:10]))
    # An insufficient radius interval cannot replace the full domain
    # at the root. Shrink the permitted norm of an advanced ancestor.
    for reader, entry in [(first, "moves"), (other, "shifts")]:
        tab = reader["old_caps" if reader is first else "exterior_rules"]
        before = tab[2]
        try:
            tab[2] = (100,) + before[1:]
            rejects(reader[entry])
        finally:
            tab[2] = before
    print(
        "Both readers rejected dropped leaves, extra data, wrong signs, false discards and a shrunken exterior bound."
    )


if __name__ == "__main__":
    main()
