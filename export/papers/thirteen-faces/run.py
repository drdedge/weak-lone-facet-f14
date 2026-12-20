"""One-command verification for 'A homogeneous polyhedron with one stable face has at least thirteen faces'.

    python3 -I run.py            quick mode (default): checksums, 14-facet witness, a sample of certificate checks
    python3 -I run.py --full     full mode: replays the complete finite lower-bound proof (about 40 minutes, one core)

Standard library only; no network; exits non-zero on any failure. Does not write into this folder.
The finite part of the proof (route F) requires CPython 3.12 (its own scripts check this);
if the interpreter running this file is not 3.12, python3.12 is looked up on PATH.
"""
import hashlib
import os
import platform
import shutil
import subprocess
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parent
VERIFY = ROOT / "verify"
FPKG = VERIFY / "F"
T0 = time.monotonic()


def fail(msg):
    print("FAIL:", msg, flush=True)
    sys.exit(1)


def cpu_model():
    try:
        for line in Path("/proc/cpuinfo").read_text().splitlines():
            if line.startswith("model name"):
                return line.split(":", 1)[1].strip()
    except OSError:
        pass
    return platform.processor() or "unknown CPU"


def py312():
    if sys.version_info[:2] == (3, 12):
        return sys.executable
    for name in ("python3.12", "python3.12.exe"):
        p = shutil.which(name)
        if p:
            return p
    return None


def checksums():
    listed = {}
    for line in (ROOT / "SHA256SUMS.txt").read_text().splitlines():
        digest, name = line.split("  ", 1)
        listed[name] = digest
    actual = {}
    for p in ROOT.rglob("*"):
        if p.is_file() and p.name != "SHA256SUMS.txt":
            actual[p.relative_to(ROOT).as_posix()] = hashlib.sha256(p.read_bytes()).hexdigest()
    if actual != listed:
        bad = sorted(set(actual) ^ set(listed)) + [k for k in actual if k in listed and actual[k] != listed[k]]
        fail("checksum mismatch: " + ", ".join(bad[:5]))
    print(f"PASS checksums: {len(listed)} files match SHA256SUMS.txt", flush=True)


def run(cmd, cwd, env=None):
    e = dict(os.environ)
    e.update({"OPENBLAS_NUM_THREADS": "1", "OMP_NUM_THREADS": "1", "MKL_NUM_THREADS": "1"})
    r = subprocess.run(cmd, cwd=cwd, env=e, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    if r.returncode:
        print(r.stdout[-3000:])
        fail("command failed: " + " ".join(map(str, cmd)))
    return r.stdout


def main():
    full = "--full" in sys.argv[1:]
    if sys.argv[1:] not in ([], ["--full"]):
        sys.exit("usage: python3 -I run.py [--full]")
    print(f"mode: {'FULL' if full else 'QUICK'} | CPU: {cpu_model()} | Python {platform.python_version()} "
          f"| {platform.platform()} | one thread", flush=True)
    checksums()
    # 1. the 14-facet witness (exact rational arithmetic)
    out = run([sys.executable, "-I", "witness.py"], VERIFY)
    if "14 facets, 24 vertices, 36 edges, only root 0 stable" not in out or "Rejected truncated" not in out:
        fail("witness output unexpected")
    print("PASS witness:", out.splitlines()[0], flush=True)
    rep = run([sys.executable, "-I", "witness_report.py"], VERIFY)
    if rep != (VERIFY / "witness_report.expected.txt").read_text():
        fail("witness_report differs from recorded receipt")
    print("PASS witness_report: exact vertices, centroid, volume and link ratios equal the recorded receipt", flush=True)
    # 2. finite lower-bound proof (route F, bundled with one control removed: see verify/F_PATCH.md)
    py = py312()
    if py is None:
        fail("CPython 3.12 is required for the finite lower-bound scripts and was not found (try: python3.12 -I run.py)")
    flags = ["-IBS"]
    if full:
        t = time.monotonic()
        out = run([py, *flags, "verify.py"], FPKG)
        print(out, end="")
        if "FULL F" not in out:
            fail("route F did not report FULL")
        print(f"PASS route F full replay in {time.monotonic() - t:.0f} s", flush=True)
    else:
        for job in ("guard", "mutations"):
            out = run([py, *flags, "verify.py", job], FPKG)
            print(out.splitlines()[0], flush=True)
        sample = ("import runpy\n"
                  "m = runpy.run_path('programme/replay.py')\n"
                  "m['templates'](False); m['templates'](True)\n"
                  "a = runpy.run_path('twelve-cleanroom/verify_twelve.py'); a['controls']()\n"
                  "b = runpy.run_path('twelve-cleanroom/independent_audit.py'); b['fixtures']()\n")
        out = run([py, *flags, "-c", sample], FPKG)
        print("PASS sample: both readers enumerate the 4,766 rooted trees on twelve labels; 16 control bodies pass in both readers", flush=True)
        print("NOT RE-CHECKED in quick mode: the 4,766 exclusions themselves (use --full).", flush=True)
    secs = time.monotonic() - T0
    print(f"PASS {'FULL' if full else 'QUICK'}")
    print(f"`python3 -I run.py{' --full' if full else ''}` completed in {secs:.1f} seconds on {cpu_model()}, "
          f"one thread, Python {platform.python_version()}, {platform.system()} {platform.release()}.")


if __name__ == "__main__":
    main()
