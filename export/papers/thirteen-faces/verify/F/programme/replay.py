"""Complete proof from raw subdivision hints. No saved output is an input."""

import os, sys, subprocess, runpy, json
from pathlib import Path

here = Path(__file__).resolve().parent
old = here.parent / "twelve-cleanroom"


def require(ok, *msg):
    if not ok:
        raise ArithmeticError(msg)


def run(cmd):
    print("BEGIN", cmd, flush=True)
    path, *args = cmd.split()
    file = here / path
    result = subprocess.run(
        [sys.executable, "-IBS", file.name, *args],
        cwd=file.parent,
        stdout=subprocess.PIPE,
        text=True,
    )
    print(result.stdout, end="", flush=True)
    require(result.returncode == 0, "reader failed", cmd)
    return result.stdout.splitlines()


def templates(second):
    lib = runpy.run_path(
        str(old / ("independent_audit.py" if second else "verify_twelve.py"))
    )
    catalogue = lib["ordered" if second else "trees"](12)
    require(len(catalogue) == len(set(catalogue)) == 4766)
    for short, tid in [(3, 2551), (4, 2743), (5, 2923)]:
        if second:
            arms = lib["chains"](catalogue[tid])
            require(
                sorted(map(len, arms))
                == sorted([0, *range(1, short + 1), *range(1, 12 - short)])
            )
            x, y = (
                sorted(arms, key=len)[-1],
                max((p for p in arms if p and p[0] != max(arms, key=len)[0]), key=len),
            )
            require(
                len(y) == short
                and all(x[: len(p)] == p or y[: len(p)] == p for p in arms)
            )
        else:

            def path(length):
                return () if length == 1 else (path(length - 1),)

            require(catalogue[tid] == (path(short), path(11 - short)))
    print("4766 rooted multisets. Residual arm lengths verified", flush=True)


def small(second):
    base = here / "smallnorm"
    code = runpy.run_path(str(base / ("audit.py" if second else "cover.py")))

    def reject(x):
        raise ArithmeticError(x)

    def data(name):
        return json.loads(
            (base / name).read_bytes(), parse_float=reject, parse_constant=reject
        )

    patch = data("extra.json")
    require(set(patch) == {"1", "2", "5"})
    for j in (1, 2, 5):
        menu, stream = data(f"range{j}.json")
        new, changes = patch[str(j)]
        require(all(str(int(i)) == i and 0 <= int(i) < len(stream) for i in changes))
        stream = "".join(changes.get(str(i), c) for i, c in enumerate(stream))
        code["replay" if second else "run"](j, (menu + new, stream), True)


def full(second):
    templates(second)
    lines = run(
        "../twelve-cleanroom/"
        + ("independent_audit.py" if second else "verify_twelve.py")
    )
    require([l for l in lines if l.startswith("open ")] == ["open [2551, 2743, 2923]"])
    for c in ["halfturn14 stable [0]"]:
        require(c in lines, c)
    run("audit38/audit.py main" if second else "split38/verify.py")
    print("T2551 excluded", flush=True)
    run("central/check_low.py" if second else "low/separate.py")
    small(second)
    run("audit38/audit47.py" if second else "split38/proof47.py")
    print("T2743 excluded", flush=True)
    run("central/audit.py" if second else "central/verify.py")
    run("dp-audit/replay.py 5" if second else "general/verify.py")
    print("T2923 excluded", flush=True)
    print("PASS 4766/4766. F_min >= 13")


if __name__ == "__main__":
    require(
        sys.version_info[:2] == (3, 12)
        and sys.flags.isolated
        and sys.flags.dont_write_bytecode
        and sys.flags.no_site
    )
    require(
        all(os.getenv(k + "_NUM_THREADS") == "1" for k in ("OPENBLAS", "OMP", "MKL"))
    )
    require(sys.argv[1:] in (["primary"], ["audit"]))
    try:
        full(sys.argv[1] == "audit")
    except (
        KeyError,
        TypeError,
        ValueError,
        IndexError,
        RecursionError,
        OSError,
    ) as exc:
        raise ArithmeticError("invalid proof input") from exc
