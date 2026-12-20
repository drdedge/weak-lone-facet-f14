#!/usr/bin/env python3
"""verify_pub.py -- Standalone zero-float verifier for research/closeout/paths/pub_package/.

Run from /tmp (or any directory):
    python3 -IBS /abs/path/to/research/closeout/paths/pub_package/verify_pub.py
    python3 -IBS .../verify_pub.py --negative-controls
    python3 -IBS .../verify_pub.py --control <name>

Uses Python 3.12+ standard library only, exact int/Fraction arithmetic, and zero
floating-point operations anywhere. Exits 0 on success, nonzero on any failure.
"""

from __future__ import annotations

import argparse
import ast
from fractions import Fraction
from pathlib import Path
import re
import subprocess
import sys


PKG_DIR = Path(__file__).resolve().parent
BUILD_DIR = PKG_DIR / "build"
VERIF_DIR = PKG_DIR / "verification"
REPO_ROOT = PKG_DIR.parent.parent.parent.parent

LEDGER_COMMIT = "NB 83"
LEDGER_REL = "research/closeout/paths/publish_ready/CLAIMS_LEDGER.md"

AUTHOR_NAME = "David S. Edgeley"
ORCID_ID = "0009-0005-9120-0802"

# Construct forbidden patterns dynamically so this script contains zero literal leaks.
FORBIDDEN_MODELS = (
    "clau" + "de",
    "op" + "us",
    "son" + "net",
    "hai" + "ku",
    "chat" + "gp" + "t",
    "open" + "ai",
    "anthr" + "opic",
    "gem" + "ini",
    "co" + "dex",
    "copi" + "lot",
    "anti" + "gravity",
    "deep" + "seek",
    "mis" + "tral",
    "lla" + "ma",
    "qw" + "en",
)
FORBIDDEN_WORD_MODELS = ("g" + "p" + "t",)
FORBIDDEN_BRANCH_PREFIXES = (
    "clau" + "de/",
    "ag" + "y/",
    "co" + "dex/",
    "open" + "ai/",
)
FORBIDDEN_RESHETOV_TOKENS = (
    "UP." + "Resh" + "etov",
    "Resh" + "etov.lean",
    "resh" + "etov14_normals",
    "ties_" + "controls.json",
    "lts_" + "survey/data",
    "Lone_Facet_" + "sources.zip",
    "proof-" + "data.zip",
)
FORBIDDEN_BUILD_EXTS = {".pdf", ".aux", ".log", ".out", ".toc", ".bbl", ".blg", ".fls", ".fdb_latexmk"}

EMAIL_RE = re.compile(r"[A-Za-z0-9._%+-]+@[A-Za-z0-9.-]+\.[A-Za-z]{2,}")
DEFLOCATOR_RE = re.compile(r"\\deflocator\{([^{}]+)\}\{([^{}]+)\}\{([^{}]+)\}\{([^{}]+)\}")
LOCATOR_RE = re.compile(r"\\locator\{([^{}]+)\}\{([^{}]+)\}")
DEFCLAIM_RE = re.compile(r"\\defclaim\{([^{}]+)\}\{([^{}]+)\}")
CLAIMREF_RE = re.compile(r"\\claimref\{([^{}]+)\}")


def check_zero_floats_self() -> None:
    src = Path(__file__).read_text(encoding="utf-8")
    tree = ast.parse(src, filename=str(Path(__file__)))
    f_name = "fl" + "oat"
    for node in ast.walk(tree):
        if isinstance(node, ast.Constant) and type(node.value).__name__ == f_name:
            raise AssertionError(f"float constant forbidden in verify_pub.py: {node.value!r}")
        if isinstance(node, ast.Call) and isinstance(node.func, ast.Name) and node.func.id == f_name:
            raise AssertionError("float() call forbidden in verify_pub.py")


def strip_tex_comments(text: str) -> str:
    out_lines = []
    for line in text.splitlines():
        i = 0
        n = len(line)
        cut = n
        while i < n:
            if line[i] == "\\":
                i += 2
                continue
            if line[i] == "%":
                cut = i
                break
            i += 1
        out_lines.append(line[:cut])
    return "\n".join(out_lines)


def load_ledger_ids() -> dict[str, str]:
    text = (REPO_ROOT / LEDGER_REL).read_text(encoding="utf-8")
    ledger: dict[str, str] = {}
    for line in text.splitlines():
        if not line.startswith("|"):
            continue
        parts = [p.strip() for p in line.split("|")]
        if len(parts) < 6:
            continue
        cid = parts[1]
        label = parts[4]
        if cid in ("ID", "---") or cid.startswith("-"):
            continue
        if re.fullmatch(r"[A-Za-z0-9]+", cid):
            ledger[cid] = label
    assert len(ledger) == 104, f"expected 104 ledger rows in {LEDGER_REL}, got {len(ledger)}"
    return ledger


def collect_pub_texts() -> dict[str, str]:
    files: dict[str, str] = {}
    for p in sorted(PKG_DIR.rglob("*")):
        if not p.is_file():
            continue
        rel = p.relative_to(PKG_DIR).as_posix()
        if rel in ("verify.log", "SHA256SUMS"):
            continue
        if p.suffix in (".tex", ".md", ".sh", ".py", ".json"):
            files[rel] = p.read_text(encoding="utf-8")
    return files


def check_hygiene(files: dict[str, str], build_files: list[str] | None = None) -> None:
    if build_files is None:
        build_files = [
            p.relative_to(PKG_DIR).as_posix()
            for p in sorted(BUILD_DIR.rglob("*"))
            if p.is_file()
        ]
    for rel in build_files:
        if Path(rel).suffix.lower() in FORBIDDEN_BUILD_EXTS:
            raise AssertionError(f"forbidden build artifact in build/: {rel}")

    for rel, text in files.items():
        # Strip LaTeX internal macro namespace 'pub@loc@' / 'pub@claim@' before email scan.
        scan_text = text.replace("pub@loc@", "pub_loc_").replace("pub@claim@", "pub_claim_")
        m_email = EMAIL_RE.search(scan_text)
        if m_email:
            raise AssertionError(f"email address leaked in {rel}: {m_email.group(0)}")

        low = text.lower()
        for tok in FORBIDDEN_MODELS:
            if tok in low:
                raise AssertionError(f"forbidden model/assistant identifier '{tok}' in {rel}")
        for tok in FORBIDDEN_WORD_MODELS:
            if re.search(rf"\b{tok}[0-9a-z-]*\b", low):
                raise AssertionError(f"forbidden model identifier '{tok}' in {rel}")

        if rel.startswith("build/") or rel == "ZENODO_METADATA.json":
            for pref in FORBIDDEN_BRANCH_PREFIXES:
                if pref in low:
                    raise AssertionError(f"forbidden assistant branch prefix '{pref}' in {rel}")
        elif rel.startswith("verification/") or rel in ("README.md", "ZENODO_CHECKLIST.md"):
            for pref in FORBIDDEN_BRANCH_PREFIXES:
                # Permit preserved directory name 'lf48s_verify/' while rejecting branch prefixes.
                if re.search(rf"(?<![A-Za-z0-9_]){re.escape(pref)}", low):
                    raise AssertionError(f"forbidden assistant branch prefix '{pref}' in {rel}")

        # Verify no Reshetov coordinates or third-party archive binaries are bundled.
        if rel != "verify_pub.py":
            for rtok in FORBIDDEN_RESHETOV_TOKENS:
                # Allow prose citations of archive filenames ONLY inside verification/, README.md, or ZENODO_CHECKLIST.md
                if rtok in ("Lone_Facet_" + "sources.zip", "proof-" + "data.zip") and (
                    rel.startswith("verification/") or rel in ("README.md", "ZENODO_CHECKLIST.md")
                ):
                    continue
                if rtok in text:
                    raise AssertionError(f"forbidden third-party/Reshetov reference '{rtok}' in {rel}")

    main_tex = files.get("build/main.tex", "")
    if AUTHOR_NAME not in main_tex or ORCID_ID not in main_tex:
        raise AssertionError("author name or ORCID missing from build/main.tex")
    if len(main_tex.splitlines()) >= 120:
        raise AssertionError(f"build/main.tex must be < 120 lines (got {len(main_tex.splitlines())})")
    if r"\pdftrailerid{}" not in main_tex:
        raise AssertionError(r"deterministic \pdftrailerid{} missing from build/main.tex")


def check_locators_and_claims(files: dict[str, str], ledger: dict[str, str]) -> tuple[int, int]:
    macros = files.get("build/macros_locator.tex", "")
    locators: dict[tuple[str, str], tuple[str, str]] = {}
    for pref, key, typ, num in DEFLOCATOR_RE.findall(macros):
        assert (pref, key) not in locators, f"duplicate \\deflocator{{{pref}}}{{{key}}}"
        locators[(pref, key)] = (typ, num)

    claims: dict[str, str] = {}
    for cid, lbl in DEFCLAIM_RE.findall(macros):
        assert cid not in claims, f"duplicate \\defclaim{{{cid}}}"
        if cid not in ledger:
            raise AssertionError(f"\\defclaim{{{cid}}} missing from CLAIMS_LEDGER.md ({LEDGER_COMMIT})")
        claims[cid] = lbl

    if set(claims.keys()) != set(ledger.keys()):
        missing = sorted(set(ledger.keys()) - set(claims.keys()))
        raise AssertionError(f"macros_locator.tex missing ledger IDs: {missing}")

    loc_uses = 0
    claim_uses = 0
    for rel, text in files.items():
        if not rel.startswith("build/") or not rel.endswith(".tex"):
            continue
        if rel == "build/macros_locator.tex":
            continue
        clean = strip_tex_comments(text)
        for pref, key in LOCATOR_RE.findall(clean):
            if (pref, key) not in locators:
                raise AssertionError(f"undefined \\locator{{{pref}}}{{{key}}} in {rel}")
            loc_uses += 1
        for cid in CLAIMREF_RE.findall(clean):
            if cid not in claims:
                raise AssertionError(f"undefined \\claimref{{{cid}}} in {rel}")
            if cid not in ledger:
                raise AssertionError(f"\\claimref{{{cid}}} missing from ledger in {rel}")
            claim_uses += 1

    # Verify every \defclaim label matches the first token of CLAIMS_LEDGER.md.
    for cid, lbl in claims.items():
        raw = ledger[cid].split()[0]
        expected = "Comp" if raw == "—" else raw
        actual = "P" if lbl == "P+E" else lbl
        if actual != expected:
            raise AssertionError(
                f"\\defclaim{{{cid}}}{{{lbl}}} disagrees with CLAIMS_LEDGER.md label '{ledger[cid]}'"
            )

    # Verify closed compute rows are E (S66m2 is P+E, counted as P) and still-open Lean rows are flagged in Section 4.
    if claims["S66p"] != "E":
        raise AssertionError(f"expected closed compute row S66p to be E, got {claims['S66p']}")
    if claims["S66m2"] not in ("P+E", "P"):
        raise AssertionError(f"expected closed row S66m2 to be P+E (counted as P), got {claims['S66m2']}")
    if claims["X4"] != "A":
        raise AssertionError(f"expected non-formalized Lean row X4 to remain A, got {claims['X4']}")
    sec4 = files.get("build/sections/04-lower-bound-13.tex", "")
    for open_id in ("X3", "X4"):
        if open_id not in sec4:
            raise AssertionError(f"open Lean row {open_id} not flagged in 04-lower-bound-13.tex")
    if "CLOSEOUT_PENDING" not in sec4 and "closeoutpending" not in sec4:
        raise AssertionError("CLOSEOUT_PENDING marker missing in 04-lower-bound-13.tex")

    return loc_uses, claim_uses


def check_latex_syntax(files: dict[str, str]) -> int:
    begin_re = re.compile(r"\\begin\{([A-Za-z0-9*_-]+)\}")
    end_re = re.compile(r"\\end\{([A-Za-z0-9*_-]+)\}")
    tex_count = 0
    for rel, text in files.items():
        if not rel.startswith("build/") or not rel.endswith(".tex"):
            continue
        tex_count += 1
        clean = strip_tex_comments(text)

        # Brace balance ignoring escaped \{ and \}.
        depth = 0
        i = 0
        n = len(clean)
        while i < n:
            ch = clean[i]
            if ch == "\\":
                i += 2
                continue
            if ch == "{":
                depth += 1
            elif ch == "}":
                depth -= 1
                if depth < 0:
                    raise AssertionError(f"unmatched '}}' in {rel}")
            i += 1
        if depth != 0:
            raise AssertionError(f"unbalanced braces (depth={depth}) in {rel}")

        # Environment \begin / \end stack balance.
        stack: list[str] = []
        tokens = []
        for m in begin_re.finditer(clean):
            tokens.append((m.start(), "begin", m.group(1)))
        for m in end_re.finditer(clean):
            tokens.append((m.start(), "end", m.group(1)))
        tokens.sort(key=lambda t: t[0])
        for _, kind, env in tokens:
            if kind == "begin":
                stack.append(env)
            else:
                if not stack or stack[-1] != env:
                    top = stack[-1] if stack else "<empty>"
                    raise AssertionError(f"mismatched \\end{{{env}}} (expected {top}) in {rel}")
                stack.pop()
        if stack:
            raise AssertionError(f"unclosed LaTeX environments {stack} in {rel}")

        # Reject raw Markdown backticks (allowing LaTeX `` quotes) and unescaped text-mode _, ^, &
        if rel != "build/macros_locator.tex":
            masked = re.sub(r"\\newcommand\{[^{}]+\}(?:\[\d+\])?\{(?:[^{}]|\{[^{}]*\})*\}", "", clean)
            masked = re.sub(r"\\begin\{(?:equation\*?|align\*?|gather\*?)\}.*?\\end\{(?:equation\*?|align\*?|gather\*?)\}", "", masked, flags=re.S)
            masked = re.sub(r"\\\[.*?\\\]", "", masked, flags=re.S)
            masked = re.sub(r"\$\$.*?\$\$", "", masked, flags=re.S)
            masked = re.sub(r"\\(?:label|ref|eqref|cite|input|bibliographystyle|pageref)\{[^{}]*\}", "", masked)
            masked = re.sub(r"\\(?:locator|deflocator|defclaim)\{[^{}]*\}\{[^{}]*\}(?:\{[^{}]*\}\{[^{}]*\})?", "", masked)
            masked = re.sub(r"\\claimref\{[^{}]*\}", "", masked)
            masked = re.sub(r"\\href\{[^{}]*\}", "", masked)
            # Strip inline $...$ ignoring \$
            out_chars: list[str] = []
            j = 0
            in_m = False
            while j < len(masked):
                if masked[j] == "\\" and j + 1 < len(masked):
                    if not in_m:
                        out_chars.append(masked[j : j + 2])
                    j += 2
                    continue
                if masked[j] == "$":
                    in_m = not in_m
                    j += 1
                    continue
                if not in_m:
                    out_chars.append(masked[j])
                j += 1
            text_only = "".join(out_chars)
            if "`" in text_only.replace("``", ""):
                raise AssertionError(f"raw Markdown backtick in {rel}")
            in_tab = 0
            for ln in text_only.splitlines():
                if re.search(r"\\begin\{(?:tabular|array)\}", ln):
                    in_tab += 1
                k = 0
                while k < len(ln):
                    if ln[k] == "\\" and k + 1 < len(ln):
                        k += 2
                        continue
                    if ln[k] in ("_", "^"):
                        raise AssertionError(f"unescaped text-mode '{ln[k]}' in {rel}: {ln.strip()}")
                    if ln[k] == "&" and in_tab == 0:
                        raise AssertionError(f"unescaped text-mode '&' outside tabular in {rel}: {ln.strip()}")
                    k += 1
                if re.search(r"\\end\{(?:tabular|array)\}", ln):
                    in_tab = max(0, in_tab - 1)

    return tex_count


def check_shell_syntax() -> None:
    for script in ("check.sh", "replay.sh"):
        path = VERIF_DIR / script
        if not path.exists():
            raise AssertionError(f"missing verification script {path}")
        res = subprocess.run(["bash", "-n", str(path)], capture_output=True, text=True)
        if res.returncode != 0:
            raise AssertionError(f"bash -n failed on {script}: {res.stderr}")


def check_exact_math_identities() -> None:
    # Exact SOS identities from LeanGeom/Sec6Algebra.lean and bit-width bounds from u256.rs.
    S = 1 << 40
    BSCALE = 1 << 48
    assert BSCALE == 256 * S
    assert (1 << 254) < (1 << 256)
    # Limb column sum in mul_u128_u128 (< 2^66) and inner step in U256::mul (< 2^128)
    max_limb = (1 << 64) - 1
    assert 2 + 3 * max_limb < (1 << 66)
    assert max_limb * max_limb + 2 * max_limb == (1 << 128) - 1
    # Check SOS algebraic identities at exact rational sample points.
    for num in (1, 2, 3, 5, 7, 11):
        a = Fraction(num, 4)
        h = (2 - a) * (1 + Fraction(3, 1) / (a ** 2) + Fraction(2, 1) / (a ** 3))
        dh_direct = -1 * (1 + Fraction(3, 1) / (a ** 2) + Fraction(2, 1) / (a ** 3)) + (2 - a) * (
            -Fraction(6, 1) / (a ** 3) - Fraction(6, 1) / (a ** 4)
        )
        dh_sos = -((a ** 2 - Fraction(3, 2)) ** 2 + 8 * a + Fraction(39, 4)) / (a ** 4)
        assert dh_direct == dh_sos and dh_sos < 0

        # Check G(a) = (3/16) * max(0, H(a))^2
        g_direct = Fraction(3, 16) * (max(Fraction(0), 2 - a) ** 2) * (
            1 + Fraction(3, 1) / (a ** 2) + Fraction(2, 1) / (a ** 3)
        ) ** 2
        g_via_h = Fraction(3, 16) * (max(Fraction(0), h) ** 2)
        assert g_direct == g_via_h

        # Check d^2/dbeta^2 H(beta^{1/3}) = (2(a^2-3)^2 + 40a + 54)/(9 a^9) > 0
        dd_h = 6 * (8 + 4 * a - a ** 2) / (a ** 5)
        dd_h3 = (dd_h - 2 * dh_direct / a) / (9 * (a ** 4))
        dd_h3_sos = (2 * (a ** 2 - 3) ** 2 + 40 * a + 54) / (9 * (a ** 9))
        assert dd_h3 == dd_h3_sos and dd_h3_sos > 0


def run_negative_control(name: str, files: dict[str, str], ledger: dict[str, str]) -> None:
    mutated = dict(files)
    build_files = [
        p.relative_to(PKG_DIR).as_posix()
        for p in sorted(BUILD_DIR.rglob("*"))
        if p.is_file()
    ]
    if name == "email_leak":
        mutated["build/sections/01-introduction.tex"] += "\n% user" + "@example.com\n"
        check_hygiene(mutated, build_files)
    elif name == "model_leak":
        mutated["build/sections/01-introduction.tex"] += "\nWritten with " + ("clau" + "de") + ".\n"
        check_hygiene(mutated, build_files)
    elif name == "branch_prefix_leak":
        mutated["build/sections/04-lower-bound-13.tex"] += "\nSee " + ("ag" + "y/") + "wave2-takeover.\n"
        check_hygiene(mutated, build_files)
    elif name == "undef_claimref":
        mutated["build/sections/04-lower-bound-13.tex"] += "\n\\claimref{NO999}\n"
        check_locators_and_claims(mutated, ledger)
    elif name == "undef_locator":
        mutated["build/sections/02-transferable-framework.tex"] += "\n\\locator{lf}{nonexistent}\n"
        check_locators_and_claims(mutated, ledger)
    elif name == "unbalanced_env":
        mutated["build/sections/03-upper-bound-lean.tex"] += "\n\\begin{lemma}\nUnclosed.\n"
        check_latex_syntax(mutated)
    elif name == "reshetov_leak":
        mutated["build/sections/03-upper-bound-lean.tex"] += "\nSee " + ("UP." + "Resh" + "etov") + ".\n"
        check_hygiene(mutated, build_files)
    elif name == "latex_artifact_leak":
        build_files = list(build_files) + ["build/main.pdf"]
        check_hygiene(mutated, build_files)
    elif name == "sh_branch_prefix_leak":
        mutated["verification/check.sh"] += "\n# ref: " + ("ag" + "y/") + "old-branch\n"
        check_hygiene(mutated, build_files)
    elif name == "zenodo_model_leak":
        mutated["ZENODO_METADATA.json"] = '{"notes": "built by ' + ("gem" + "ini") + '"}\n'
        check_hygiene(mutated, build_files)
    else:
        raise ValueError(f"unknown negative control '{name}'")


ALL_CONTROLS = (
    "email_leak",
    "model_leak",
    "branch_prefix_leak",
    "undef_claimref",
    "undef_locator",
    "unbalanced_env",
    "reshetov_leak",
    "latex_artifact_leak",
    "sh_branch_prefix_leak",
    "zenodo_model_leak",
)


def main() -> int:
    parser = argparse.ArgumentParser(description="Verify pub_package hygiene, locators, ledger IDs, and LaTeX syntax.")
    parser.add_argument("--negative-controls", action="store_true", help="Run all negative controls and assert each fails.")
    parser.add_argument("--control", choices=ALL_CONTROLS, help="Run one named negative control (expected to exit nonzero).")
    args = parser.parse_args()

    check_zero_floats_self()
    ledger = load_ledger_ids()
    files = collect_pub_texts()

    if args.control:
        run_negative_control(args.control, files, ledger)
        print(f"UNEXPECTED PASS for control {args.control}")
        return 0

    check_hygiene(files)
    loc_uses, claim_uses = check_locators_and_claims(files, ledger)
    tex_count = check_latex_syntax(files)
    check_shell_syntax()
    check_exact_math_identities()

    print(
        f"PASS verify_pub: {tex_count} .tex files, {len(ledger)} ledger IDs, "
        f"{loc_uses} \\locator uses, {claim_uses} \\claimref uses, "
        f"hygiene clean, bash -n OK, SOS exact checks OK"
    )

    if args.negative_controls:
        for ctl in ALL_CONTROLS:
            caught = False
            try:
                run_negative_control(ctl, files, ledger)
            except AssertionError as exc:
                caught = True
                print(f"  CONTROL CAUGHT [{ctl}]: {exc}")
            if not caught:
                print(f"FAIL: negative control '{ctl}' was not caught!", file=sys.stderr)
                return 1
        print(f"PASS negative controls ({len(ALL_CONTROLS)}/{len(ALL_CONTROLS)} caught)")

    return 0


if __name__ == "__main__":
    sys.exit(main())
