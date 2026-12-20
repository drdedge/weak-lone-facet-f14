"""Rebuild and audit the F14 Lean library in an isolated temporary directory.

Run:  python3 -IBS verify.py            Std layer (Lean 4.36.0 on PATH, no Mathlib, no download)
      python3 -IBS verify.py --real     also the Mathlib wrapper real/F14Real.lean, against an
                                        existing Mathlib v4.36.0 cache (never downloads)
      python3 -IBS verify.py --tamper   inject faults into copies and check each is rejected

Any other argument: exit 2. Exit 1 on any failed check.

Checks (Std layer): sources are copied to a fresh temp dir; forbidden tokens are rejected
(sorry, admit, native_decide, axiom, unsafe, implemented_by, extern, set_option, custom
syntax/macros, Mathlib); every module is compiled with `lean -j1` in DAG order and must print
no warning and no error; `#print axioms` of every public theorem must be a subset of
{propext, Classical.choice, Quot.sound}; every theorem in MAIN must exist.
"""
from pathlib import Path
import os
import re
import shutil
import subprocess
import sys
import tempfile
import time

ROOT = Path(__file__).resolve().parent
MODULES = ("F14.Basic", "F14.Defs", "F14.Cone", "F14.Thin", "F14.L4", "F14.Chain", "F14.Top",
           "F14.Variant", "F14.UpCert", "F14.UpWitness14", "F14.UpBridge", "F14.Example", "F14")
MAIN = ("F14.lemma_C2", "F14.not_witness_of_thin", "F14.cone_dichotomy", "F14.orbit_dichotomy",
        "F14.exists_flat_iff", "F14.rank_two_perturb", "F14.thin_of_thin2",
        "F14.exists_flat_of_thinMetric", "F14.inflate", "F14.thin_of_no_witness",
        "F14.thin_of_nonthin", "F14.inner_pos", "F14.L4.dual", "F14.not_witness_of_L4",
        "F14.hasWitness_of_rows", "F14.allLinks_iff", "F14.hasWitness_iff",
        "F14.flattenable_iff_cpp", "F14.flattenable_iff_not_witnessKind",
        "F14.flattenable_of_thinMetric", "F14.flattenable_iff_not_thin", "F14.thin_of_x13",
        "F14.x13_iff", "F14.x13_of_thin", "F14.x13_of_nonthin",
        "F14.lower_of_x13", "F14.fmin_eq_of_x13", "F14.fmin_eq_14", "F14.fmin_eq_14_of_thin",
        "F14.fmin_eq_14_of_L4",
        "F14.fmin_eq_14_of_x13", "F14.fmin_eq_14_of_no13", "F14.fmin_eq_14_either",
        "UP.Witness14.cert", "UP.Witness14.certStrict", "UP.Witness14.residual_spec",
        "F14.up_of_cert", "F14.setting_of_cert", "F14.fmin_eq_14_of_x13_cert",
        "F14.fmin_eq_14_of_no13_cert", "F14.fmin_eq_14_either_cert", "F14.fmin_eq_14_cert",
        "F14.Example.ex1_witness", "F14.Example.ex1_flattenable", "F14.Example.ex1_thinMetric",
        "F14.Example.ex1_not_witnessKind", "F14.Example.ex2_L4", "F14.Example.ex2_flattenable",
        "F14.Example.fmin_hypotheses_consistent")
REAL_MAIN = ("F14.complete_real", "F14.lemma_C2_real", "F14.x13_iff_real", "F14.fmin_eq_14_real",
             "F14.fmin_eq_14_of_thin_real")
STANDARD = {"propext", "Classical.choice", "Quot.sound"}
FORBIDDEN = re.compile(r"\b(?:sorry|admit|native_decide|axiom|unsafe|implemented_by|extern|"
                       r"set_option|Mathlib)\b|^\s*(?:macro|macro_rules|syntax|elab|elab_rules)\b",
                       re.M)
FORBIDDEN_REAL = re.compile(r"\b(?:sorry|admit|native_decide|axiom|unsafe|implemented_by|extern|"
                            r"set_option)\b|^\s*(?:macro|macro_rules|syntax|elab|elab_rules)\b", re.M)
# Lake's advisory about Mathlib's module system; not a diagnostic of our proofs.
MODULE_NOTE = re.compile(r"warning: F14Real\.lean: imports `Mathlib[^`]*` from package `mathlib`, "
                         r"which is designed for use with the module system[^\n]*\n")


class Fail(Exception):
    pass


def sources():
    """Module name -> source text, read from this folder."""
    return {m: (ROOT / (m.replace(".", "/") + ".lean")).read_text(encoding="utf-8")
            for m in MODULES}


def run(cmd, cwd, env):
    r = subprocess.run(cmd, cwd=cwd, env=env, capture_output=True, encoding="utf-8",
                       errors="replace")
    return r.returncode, r.stdout + r.stderr


def public_theorems(src):
    """Fully qualified names of the non-private theorems of one file (one namespace per file)."""
    src = re.sub(r"--[^\n]*", "", re.sub(r"/-.*?-/", "", src, flags=re.S))
    ns = re.search(r"^namespace (\S+)", src, re.M)
    prefix = ns.group(1) + "." if ns else ""
    return [prefix + n for n in re.findall(r"^theorem (\S+)", src, re.M)]


def check_axioms(report, names):
    for t in names:
        m = re.search(rf"'{re.escape(t)}' depends on axioms:\s*\[([^\]]*)\]", report)
        if m:
            used = set(map(str.strip, m.group(1).split(",")))
            if used - STANDARD:
                raise Fail(f"{t} uses non-standard axioms {sorted(used - STANDARD)}")
        elif f"'{t}' does not depend on any axioms" not in report:
            raise Fail(f"no axiom report for {t}")


def check_std(src, scan=True, quiet=False):
    """Build and audit the Std layer from the given sources. Returns per-module timings."""
    say = (lambda *a: None) if quiet else (lambda *a: print(*a, flush=True))
    if scan:
        for m, text in src.items():
            hit = FORBIDDEN.search(text)
            if hit:
                raise Fail(f"forbidden token {hit.group(0).strip()!r} in {m}")
    with tempfile.TemporaryDirectory(prefix="f14lean-") as d:
        tmp = Path(d)
        env = dict(os.environ, LEAN_PATH=d)
        (tmp / "F14").mkdir()
        for m, text in src.items():
            (tmp / (m.replace(".", "/") + ".lean")).write_text(text, encoding="utf-8")
        shutil.copyfile(ROOT / "lean-toolchain", tmp / "lean-toolchain")
        code, version = run(["lean", "--version"], tmp, env)
        if code or "version 4.36.0" not in version:
            raise Fail(f"expected Lean 4.36.0, got {version.strip()}")
        times = {}
        for m in MODULES:
            path = m.replace(".", "/")
            start = time.perf_counter()
            code, out = run(["lean", "-j1", "-R", d, "-o", path + ".olean", path + ".lean"], tmp, env)
            times[m] = time.perf_counter() - start
            if code or re.search(r"\b(?:warning|error)\b", out):
                raise Fail(f"{m}: build failed or produced diagnostics\n{out}")
            say(f"PASS build {m:12s} {times[m]:6.2f}s")
        names = sorted({t for m in MODULES for t in public_theorems(src[m])} | set(MAIN))
        (tmp / "Axioms.lean").write_text("import F14\n" + "".join(f"#print axioms {t}\n" for t in names),
                                         encoding="utf-8")
        code, out = run(["lean", "-j1", "Axioms.lean"], tmp, env)
        if code or "error" in out:
            raise Fail(f"axiom report failed (missing theorem?)\n{out}")
        check_axioms(out, names)
        say(f"PASS axioms: {len(names)} theorems use only {sorted(STANDARD)}")
        return times


def cache_packages():
    for c in (ROOT / "real" / ".lake" / "packages", ROOT.parent / "cpp_lean" / "real" / ".lake" / "packages"):
        if (c / "mathlib" / ".lake" / "build").is_dir():
            return c.resolve()
    raise Fail("no Mathlib v4.36.0 cache found (expected ../cpp_lean/real/.lake/packages); "
               "this script never downloads Mathlib")


def check_real(src):
    real = ROOT / "real"
    text = (real / "F14Real.lean").read_text(encoding="utf-8")
    hit = FORBIDDEN_REAL.search(text)
    if hit:
        raise Fail(f"forbidden token {hit.group(0).strip()!r} in real/F14Real.lean")
    packages = cache_packages()
    with tempfile.TemporaryDirectory(prefix="f14lean-real-") as d:
        tmp = Path(d)
        (tmp / "F14").mkdir()
        for m, t in src.items():
            (tmp / (m.replace(".", "/") + ".lean")).write_text(t, encoding="utf-8")
        (tmp / "real" / ".lake").mkdir(parents=True)
        for f in ("lakefile.toml", "lake-manifest.json", "lean-toolchain", "F14Real.lean"):
            shutil.copyfile(real / f, tmp / "real" / f)
        (tmp / "real" / ".lake" / "packages").symlink_to(packages, target_is_directory=True)
        env = dict(os.environ, LEAN_NUM_THREADS="1")
        env.pop("LEAN_PATH", None)
        start = time.perf_counter()
        code, out = run(["lake", "build", "--no-cache"], tmp / "real", env)
        took = time.perf_counter() - start
        rest = MODULE_NOTE.sub("", out)
        if code or re.search(r"\b(?:warning|error)\b", rest):
            raise Fail(f"Mathlib wrapper failed or produced diagnostics\n{out}")
        print(f"PASS build real/F14Real (lake, Mathlib cache) {took:6.2f}s", flush=True)
        (tmp / "real" / "AxiomsReal.lean").write_text(
            "import F14Real\n" + "".join(f"#print axioms {t}\n" for t in REAL_MAIN), encoding="utf-8")
        code, out = run(["lake", "env", "lean", "AxiomsReal.lean"], tmp / "real", env)
        if code or "error" in out:
            raise Fail(f"real axiom report failed\n{out}")
        check_axioms(out, REAL_MAIN)
        print(f"PASS axioms real: {len(REAL_MAIN)} theorems use only {sorted(STANDARD)}", flush=True)


# Each tamper: (description, module, old text, new text, run the token scan?)
TAMPERS = (
    ("sorry in a proof", "F14.Chain", "(x13_iff hlub).mpr ⟨thin_of_thin2 hTH, hRES⟩",
     "sorry", True),
    ("sorry in a proof, token scan off", "F14.Chain",
     "(x13_iff hlub).mpr ⟨thin_of_thin2 hTH, hRES⟩", "sorry", False),
    ("new axiom used by a theorem, token scan off", "F14.Top", "\nend F14",
     "\naxiom cheat : False\n\ntheorem one_eq_two : (1 : Nat) = 2 := cheat.elim\n\nend F14", False),
    ("unused hypothesis", "F14.Chain", "(hTH : Thin2 (ch b) (pa b p))",
     "(hTH : Thin2 (ch b) (pa b p)) (hjunk : 1 = 1)", True),
    ("main theorem removed", "F14.Top", "theorem fmin_eq_14_of_L4", "theorem fmin_eq_14_of_L4'", True),
    ("maxHeartbeats 0", "F14.Basic", "namespace F14", "set_option maxHeartbeats 0\nnamespace F14", True),
)


def tamper():
    base = sources()
    for desc, mod, old, new, scan in TAMPERS:
        src = dict(base)
        if old not in src[mod]:
            raise Fail(f"tamper anchor not found for {desc!r}")
        src[mod] = src[mod].replace(old, new, 1)
        try:
            check_std(src, scan=scan, quiet=True)
        except Fail as e:
            print(f"PASS tamper rejected: {desc}: {str(e).splitlines()[0][:100]}", flush=True)
        else:
            raise Fail(f"tamper NOT rejected: {desc}")


def main(args):
    if args not in ([], ["--real"], ["--tamper"]):
        print(__doc__, file=sys.stderr)
        return 2
    try:
        if args == ["--tamper"]:
            tamper()
            print("PASS F14 tamper tests")
            return 0
        src = sources()
        times = check_std(src)
        print(f"PASS F14 Std layer ({sum(times.values()):.2f}s, {len(times)} modules, one worker)")
        if args == ["--real"]:
            check_real(src)
            print("PASS F14 over the reals")
    except Fail as e:
        print(f"FAIL {e}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
