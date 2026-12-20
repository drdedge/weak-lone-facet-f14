"""Trace both corrected #171 radius guards. Pass the twelve-cleanroom path.

Use a trusted private checkout and replay both full readers separately.
See PROOF.md at equation (3) for the relaxed angle.
"""

import sys
from collections import Counter
from contextlib import redirect_stdout
from hashlib import sha256
from io import StringIO
from pathlib import Path

T, P = 10**8, 16384


def cosine(index, upper):
    x = min(index, 2 * P - index)
    num = (1 if index <= P else -1) * T * (P * P - x * x)
    den = P * P + x * x
    return -(-num // den) if upper else num // den


def rising(b, c):
    # At c<0 the acute-angle guard would not apply.
    return c >= 0 and (4 * b <= 3 * T or b * (4 * b - 3 * T) ** 2 <= T * c**2)


def trace(directory, primary):
    if primary:
        name = "verify_twelve.py"
        jobs = ("inventory", "moves")
        args = "box, m, cuts[2], left, mid, c, C, Z"
        updates = ("left = mid", "right = mid")
    else:
        name = "independent_audit.py"
        jobs = ("books", "additional", "shifts")
        args = "box, r, floor[2], lower, a, c, C, z"
        updates = ("lower = a", "upper = a")

    def observe(advance, box, m, cutoff, left, b, c, C, z):
        assert cosine(box[0], True) == c and cosine(box[1], False) == C
        assert T // 2 < m <= left <= b <= T and 0 <= c <= T
        sharp = rising(b, c)
        # Keep the unconditional b <= 3/4 clause in both tests.
        disputed = sharp and not rising(b, max(0, C))
        counts["trials"] += 1
        counts["disagreements"] += disputed
        if not advance:
            return
        counts["advances"] += 1
        counts["flagged"] += disputed
        # For the rising envelope, use its endpoint at b. If the
        # fixed cutoff dominates, or for a non-rising slab, use a
        # uniform floor. Work at scale T^2 without rounding the floor.
        p = b if sharp else left
        Z = max(T * cutoff, p * (2 * p - T))
        assert z == Z // T
        if Z > b * T:
            return
        # A ball of radius b with axial floor Z/T. Its support in the
        # relaxed direction must be strictly smaller than m.
        assert Z > b * c
        gap = m * T**2 - c * Z
        assert gap > 0 and gap**2 > ((b * T) ** 2 - Z**2) * (T**2 - c**2)

    path = directory / name
    src = path.read_text(encoding="utf-8")
    # The corrected and historical readers respectively, LF bytes.
    pins = {
        "verify_twelve.py": {
            "76be5c5f19a6545a523b5b81b23b88054f99e791ac8710879847add0a9185fb7",
            "b54cbea8007684d39ee8fe1e9539c1c16e122e4c15a235f46ed188e53a041399",
            "bf01c63bb936b2bf0127342a29f13344d38eff9d92fdf7a7a435203bba6288dd",
        },
        "independent_audit.py": {
            "8ee2749fd983412812843482d99a82492d09dd5640226729bf3035f45f57c0da",
            "9747177018254a251051dccaccbdbd4a68d77549793d9a53099ee99bc41d19a8",
            "4cbd764307c25dd31616ff145e1697d9cda0f7e607f1dd97bdc4073dd3e3e92c",
        },
    }
    assert sha256(src.encode()).hexdigest() in pins[name]
    for advance, update in zip((True, False), updates):
        marker = " " * 16 + update + "\n"
        assert src.count(marker) == 1, (name, update)
        src = src.replace(marker, " " * 16 + f"observe({advance}, {args})\n" + marker)
    # This diagnostic omits expensive fan calculations after the bisection.
    # Full unmodified readers must be replayed separately.
    mark = "    def fan(N, h, arc):" if primary else "    times = []"
    assert src.count(mark) == 1
    src = src.replace(mark, "    return 0\n" + mark)
    env = {"__file__": str(path), "__name__": "guard_probe", "observe": observe}
    exec(compile(src, str(path), "exec"), env)  # noqa: S102 - instrument pinned local readers
    total = Counter()
    for job in jobs:
        counts = Counter()
        with redirect_stdout(StringIO()):
            env[job]()
        print(name, job, dict(counts))
        total.update(counts)
    return total


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("assertions required")
    folder = Path(sys.argv[1]).resolve()
    first = trace(folder, True)
    other = trace(folder, False)
    print("Total per reader", dict(first))
    assert (
        first
        == other
        == Counter(trials=111645, disagreements=860, advances=40780, flagged=226)
    )
