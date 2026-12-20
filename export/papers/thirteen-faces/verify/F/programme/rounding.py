"""Separate tests of tangent intercepts, integer angular coverage, joins and mutations."""

from pathlib import Path
from fractions import Fraction as Q
from runpy import run_path
from unittest.mock import patch
from contextlib import redirect_stdout
import io

here = Path(__file__).resolve().parent
base = here.parent / "twelve-cleanroom"
one = run_path(str(base / "verify_twelve.py"))
two = run_path(str(base / "independent_audit.py"))
T = 10**8
P = 16384


def require(valid, *msg):
    if not valid:
        raise ArithmeticError(msg)


def check_lines(k):
    # Minimize a+b*T_k(w)-T*w**k on the last Chebyshev branch.
    # Derivative sign is that of b*U_{k-1}(w)-T*w**(k-1).
    # If b*k >= T the only possible interior minimum solves this equation.
    D = 10**13
    DD = D**2

    def safe(a, b):
        if b < 0 or a + b < T:
            return False
        if b * k <= T:
            return True
        lo, hi = 0, D
        while hi - lo > 1:
            m = (lo + hi) // 2
            c, u = 0, 1
            for _ in range(k - 1):
                c, u = u, 2 * m * u - DD * c
                if u <= 0:
                    break
            if u > 0 and b * u >= T * m ** (k - 1):
                hi = m
            else:
                lo = m
        # At the upper rational endpoint the derivative magnitude on
        # the bracket is <= k^2*b + k*T by |sin(kx)| <= k sin x.
        v, w = 1, hi
        for _ in range(k - 1):
            v, w = w, 2 * hi * w - DD * v
        return a * D**k + b * w - T * hi**k >= (k * k * b + k * T) * D ** (k - 1)

    for j in range(-4095, 4097):
        h = one["tangent"](k, j)
        g = two["pencil"](k, j)
        require(safe(*h) and (h == g or safe(*g)), k, j, h, g)
    require(not safe(0, T // k), "understated intercept")
    print("degree", k, "8192 bins passed", flush=True)


def require_rejection(fn):
    try:
        with redirect_stdout(io.StringIO()):
            fn()
    except ArithmeticError:
        return
    raise ArithmeticError("mutation survived")


def mutations():
    first = run_path(str(here / "general" / "verify.py"))
    second = run_path(str(here / "dp-audit" / "replay.py"))
    for code, f, key in ((first, "check_domain", "BANDS"), (second, "replay", "FIVE")):
        fn = code[f]
        (a, m, h, i), (b, n, g, j) = code[key]
        for altered in [((a, m, h, 1), (b, n, g, j)), ((a, m, h, i), (b, n, g, j - 5))]:
            with patch.dict(fn.__globals__, {key: altered}):
                require_rejection(lambda: fn() if code is first else fn(5))
    f = run_path(str(here / "central" / "verify.py"))["visit"]
    g = run_path(str(here / "central" / "audit.py"))["fringe"]
    for data in ("", chr(49), chr(48), chr(46) + chr(49)):
        with patch.object(Path, "read_text", return_value=data):
            require_rejection(lambda: f(6))
            require_rejection(g)
    print(
        "Both 5+6 readers rejected inclination gaps, a shortened endpoint and four bad streams"
    )


def joins():
    fan = run_path(str(here / "split38" / "proof47.py"))
    low = run_path(str(here / "low" / "separate.py"))
    for h, d, q in ((2, 0, 556), (2, 1, 560), (3, 1, 596)):
        fan["setup"](h, d, q)
        low["gauge"](h, d)
        H = fan["setup"].__globals__
        L = low["gauge"].__globals__
        require(
            H["RR"] == L["RR"] and H["A"] == L["A"] and H["Q"] == -(-L["A"] * q // 1000)
        )
        for i, (x, y) in enumerate(zip(H["B"], L["B"], strict=True)):
            require(x >= y > 0)
            if x != y:
                require(all(r[1] < 0 for r in H["RR"][max(0, i - 1) : i + 2]))
    for i in range(2 * P + 1):
        c, s, b = one["angle"](i)
        require((c, s, b) == two["circle"](i) and s >= 0 and c * c + s * s == b * b)
        if i:
            require(prev[0] * s > prev[1] * c)
        prev = c, s
    require(one["angle"](0) == (P * P, 0, P * P) and prev == (-P * P, 0))
    for i in range(2, 12):
        require([(*row,tab) for row,tab in one["grids"](i)] == two["inverse"](i), i)
    print(
        "4+7 shared rays, quotas and tightened sectors agree. 32769 chart points and 30 inverse systems agree"
    )


if __name__ == "__main__":
    joins()
    mutations()
    # Include the longer products used by the F13 transfer readers.
    # Degree one is the identity and does not use the tangent table.
    for degree in range(2, 17):
        check_lines(degree)
