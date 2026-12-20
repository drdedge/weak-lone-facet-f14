"""Audit and verify the LeanGeom library against the prebuilt Mathlib v4.36.0 cache.

Run:  python3 -IBS verify.py            build LeanGeom, scan tokens, check Spec imports, axioms, & registries
      python3 -IBS verify.py --tamper   inject faults into isolated copies and confirm rejection

Never downloads or compiles Mathlib; requires the existing cache at
../cpp_lean/real/.lake/packages (symlinked at .lake/packages).
Exit 2 on bad arguments; exit 1 on any failed check.
"""
from pathlib import Path
import json
import os
import re
import shutil
import subprocess
import sys
import tempfile
import time

ROOT = Path(__file__).resolve().parent
MODULES = (
    "LeanGeom.Polytope",
    "LeanGeom.SimplexIntegral",
    "LeanGeom.FanPartition",
    "LeanGeom.CertBridge",
    "LeanGeom.BRBridge",
    "LeanGeom.TopConcrete",
    "LeanGeom.Sec6Algebra",
    "LeanGeom.MonoUnstableTransfer",
    "LeanGeom.Spec",
    "LeanGeom.SpecBridge",
    "LeanGeom.IntervalCert",
    "LeanGeom.WeakCenterpiece",
    "LeanGeom.LowerBound12",
    "LeanGeom",
)
MAIN = (
    "LeanGeom.hyperplane_volume_zero",
    "LeanGeom.HPoly.numFacets_eq_of_irredundant",
    "LeanGeom.HPoly.stableFacet_iff_polar",
    "LeanGeom.HPoly.mono_iff_polar",
    "LeanGeom.HPoly.exists_irredundant_of_vol_pos",
    "LeanGeom.Polytope.exists_irredundant",
    "LeanGeom.Polytope.numFacets_eq",
    "LeanGeom.polyVol_stdSimplex",
    "LeanGeom.setIntegral_stdSimplex_id",
    "LeanGeom.polyVol_tet",
    "LeanGeom.setIntegral_tet",
    "LeanGeom.polyVol_biUnion_ae_disjoint",
    "LeanGeom.setIntegral_biUnion_ae_disjoint",
    "LeanGeom.cert_toSet_eq_union",
    "LeanGeom.cert_cones_ae_disjoint",
    "LeanGeom.cert_polyVol_eq",
    "LeanGeom.cert_integral_eq",
    "LeanGeom.cert_centroid_eq",
    "LeanGeom.cert_irredundant",
    "LeanGeom.polytopeOfCert_numFacets",
    "LeanGeom.polytopeOfCert_mono",
    "LeanGeom.certBridge_concrete",
    "LeanGeom.exists_monostable_14",
    "LeanGeom.parent_acyclic",
    "LeanGeom.br_of_mono",
    "LeanGeom.exists_posDef_sqrt",
    "LeanGeom.nonthin_of_body_nonthin",
    "LeanGeom.setting_concrete",
    "LeanGeom.fmin_eq_14_of_x13_concrete",
    "LeanGeom.fmin_eq_14_concrete",
    "LeanGeom.fmin_eq_14_body_concrete",
    "LeanGeom.secF_antitone_left",
    "LeanGeom.secF_antitone_right",
    "LeanGeom.secF_mono",
    "LeanGeom.secF_convexOn",
    "LeanGeom.secG_nonneg",
    "LeanGeom.secG_eq_zero_of_ge_two",
    "LeanGeom.secG_eq_secH",
    "LeanGeom.secG_antitoneOn",
    "LeanGeom.secG_convexOn",
    "LeanGeom.secG3_nonneg",
    "LeanGeom.secG3_eq_zero_of_ge_eight",
    "LeanGeom.secG3_antitoneOn",
    "LeanGeom.secG3_convexOn",
    "LeanGeom.score5_homog",
    "LeanGeom.score5_mono",
    "LeanGeom.score5_r11_jensen",
    "LeanGeom.score5_r11_neg",
    "LeanGeom.r11_all_16_assignments",
    "LeanGeom.r11_transfer_eq_own_minus_other",
    "LeanGeom.weak_blocker_cos_step",
    "LeanGeom.r3Angle_triangle",
    "LeanGeom.log_cos_concaveOn",
    "LeanGeom.prod_cos_le_cos_sum_div_pow",
    "LeanGeom.chain_cap_cos_pow",
    "LeanGeom.lemma_W_wall_bound",
    "LeanGeom.unstableVertex_iff_finset",
    "LeanGeom.blocker_strict_lt_one_iff",
    "LeanGeom.h6_weak_tie_hazard",
    "LeanGeom.regTet_centroid_eq_zero",
    "LeanGeom.regTet_all_facets_stable_and_all_vertices_unstable",
    # SpecBridge theorems
    "LeanGeom.toSpecPolytope_ofSpec",
    "LeanGeom.ofSpecPolytope_toSpec",
    "LeanGeom.spec_numFacets_eq",
    "LeanGeom.spec_mono_iff",
    "LeanGeom.specFMin_iff_f14",
    "LeanGeom.exists_monostable_14_frozen",
    "LeanGeom.fmin_eq_14_of_no13_frozen",
    "LeanGeom.fmin_eq_14_of_x13_frozen",
    "LeanGeom.fmin_eq_14_body_frozen",
    "LeanGeom.br_of_mono_frozen",
    "LeanGeom.nonthin_of_body_nonthin_frozen",
    "LeanGeom.secG_convexOn_frozen",
    "LeanGeom.lemma_W_wall_bound_frozen",
    "LeanGeom.h6_weak_tie_hazard_frozen",
    "LeanGeom.regTet_all_facets_stable_and_all_vertices_unstable_frozen",
    # IntervalCert theorems
    "LeanGeom.Q.toReal_add",
    "LeanGeom.Q.toReal_sub",
    "LeanGeom.Q.toReal_mul",
    "LeanGeom.Q.toReal_div",
    "LeanGeom.Q.toReal_pow",
    "LeanGeom.Q.le_of_ble",
    "LeanGeom.Q.lt_of_blt",
    "LeanGeom.Q.eq_of_beq",
    "LeanGeom.Iv.mem_add",
    "LeanGeom.Iv.mem_sub",
    "LeanGeom.Iv.mem_mul",
    "LeanGeom.Iv.mem_pow",
    "LeanGeom.Iv.sqrt_mem",
    "LeanGeom.Iv.sqrt_mem_of_iv",
    "LeanGeom.nonthin_sq_eq",
    "LeanGeom.wall_cutoff_lt_235741",
    "LeanGeom.secGRat_toReal",
    "LeanGeom.secG_iv_of_Icc",
    "LeanGeom.secG_3_2_enclosure",
    "LeanGeom.secG_interval_3_2_to_7_4",
    "LeanGeom.secG3_interval_27_8_to_343_64",
    "LeanGeom.lemma_W_wall_iv_bound",
    "LeanGeom.lemma_W_concrete_bound_sample",
    # WeakCenterpiece theorems (18)
    "LeanGeom.reaches_iff_exists_nat",
    "LeanGeom.existsUnique_root_child_of_tree",
    "LeanGeom.isLiveTwoArm13_of_children_sizes",
    "LeanGeom.adm13_isCentredRows",
    "LeanGeom.adm13_isRootedTree13",
    "LeanGeom.adm13_linksGeOne",
    "LeanGeom.fmin_eq_14_of_adm13",
    "LeanGeom.zero_row_wall_time_diverge",
    "LeanGeom.continuousAt_secF",
    "LeanGeom.continuousAt_secG",
    "LeanGeom.continuousAt_secG3",
    "LeanGeom.tendsto_score5",
    "LeanGeom.score5_limit_contradiction",
    "LeanGeom.height_le_3_chain_cap_lt_one_third",
    "LeanGeom.weak_blocker_step_norm2_lt",
    "LeanGeom.weak_blocker_chain_norm_lt",
    "LeanGeom.weak_blocker_chain_norm_lt_root",
    "LeanGeom.lemma_A_affine_no_y_bonus",
    # LowerBound12 theorems (21)
    "LeanGeom.f14_dot_smul_left",
    "LeanGeom.f14_dot_smul_right",
    "LeanGeom.f14_norm2_smul",
    "LeanGeom.f14_nonzero_smul",
    "LeanGeom.linksGeOne_of_validWeakTree",
    "LeanGeom.pad_weak_blocker_tree",
    "LeanGeom.one_le_numFacets_of_mono",
    "LeanGeom.exists_valid_tree12_of_mono_le_12",
    "LeanGeom.polar_contraction_iff",
    "LeanGeom.polar_contraction_dual_support",
    "LeanGeom.validWeakTree_of_centredPaddedTree12",
    "LeanGeom.hLow_of_tree12_excluded",
    "LeanGeom.fmin_ge_13_of_tree12_excluded",
    "LeanGeom.fmin_eq_14_of_tree12_and_x13",
    "LeanGeom.section_ratio_eight_contradiction",
    "LeanGeom.section_ratio_eight_sub_contradiction",
    "LeanGeom.chain_depth_cos_bound",
    "LeanGeom.chain_depth_cos_bound_one",
    "LeanGeom.chain_depth_cos_bound_two",
    "LeanGeom.chain_depth_cos_bound_three",
    "LeanGeom.chain_depth_cos_bound_four",
)
STANDARD = {"propext", "Classical.choice", "Quot.sound"}
FORBIDDEN = re.compile(
    r"\b(?:sorry|admit|native_decide|axiom|unsafe|implemented_by|extern|set_option)\b"
    r"|^\s*(?:macro|macro_rules|syntax|elab|elab_rules)\b",
    re.M,
)
# Lake's advisory about Mathlib's module system; not a diagnostic of our proofs.
MODULE_NOTE = re.compile(
    r"warning: [^\n]+: imports `(?:Mathlib|F14)[^`]*` from package `mathlib`, "
    r"which is designed for use with the module system[^\n]*\n"
)


class Fail(Exception):
    pass


def sources():
    return {m: (ROOT / (m.replace(".", "/") + ".lean")).read_text(encoding="utf-8")
            for m in MODULES}


def run(cmd, cwd, env):
    r = subprocess.run(cmd, cwd=cwd, env=env, capture_output=True, encoding="utf-8",
                       errors="replace")
    return r.returncode, r.stdout + r.stderr


def cache_packages():
    for c in (ROOT / ".lake" / "packages", ROOT.parent / "cpp_lean" / "real" / ".lake" / "packages"):
        if (c / "mathlib" / ".lake" / "build").is_dir():
            return c.resolve()
    raise Fail("no Mathlib v4.36.0 cache found (expected ../cpp_lean/real/.lake/packages); "
               "this script never downloads Mathlib")


def strip_lean_comments(text):
    out = []
    i = 0
    n = len(text)
    depth = 0
    while i < n:
        if depth == 0 and text[i:i + 2] == "--":
            while i < n and text[i] != "\n":
                i += 1
        elif text[i:i + 2] == "/-":
            depth += 1
            i += 2
        elif depth > 0 and text[i:i + 2] == "-/":
            depth -= 1
            i += 2
        else:
            if depth == 0:
                out.append(text[i])
            i += 1
    return "".join(out)


def check_spec_imports(spec_text, allowed_prefixes=("Mathlib",)):
    clean = strip_lean_comments(spec_text)
    imports = []
    for raw_line in clean.splitlines():
        line = raw_line.strip()
        if not line:
            continue
        if line.startswith("import "):
            mod = line[len("import "):].strip()
            if not mod:
                raise Fail("empty import in LeanGeom.Spec")
            imports.append(mod)
        elif re.match(r"^(?:namespace|section|open|def|abbrev|structure|theorem|lemma|inductive)\b", line):
            break
    if not imports:
        raise Fail("LeanGeom.Spec has no imports (expected Mathlib)")
    for imp in imports:
        if not any(imp == p or imp.startswith(p + ".") for p in allowed_prefixes):
            raise Fail(f"non-Mathlib import in LeanGeom.Spec: {imp}")
    return imports


def parse_yaml_scalar(val):
    val = val.strip()
    if val == "null" or val == "~":
        return None
    if val.startswith("[") and val.endswith("]"):
        inner = val[1:-1].strip()
        if not inner:
            return []
        return [parse_yaml_scalar(part) for part in inner.split(",")]
    if (val.startswith('"') and val.endswith('"')) or (val.startswith("'") and val.endswith("'")):
        return val[1:-1]
    if re.fullmatch(r"-?\d+", val):
        return int(val)
    return val


def parse_formalization_yaml(text):
    """Deterministic stdlib-only parser for formalization.yaml."""
    doc = {}
    claims = []
    in_claims = False
    cur = None
    for lineno, raw in enumerate(text.splitlines(), 1):
        line = raw.split("#", 1)[0].rstrip()
        if not line.strip():
            continue
        if not in_claims:
            if line == "claims:":
                in_claims = True
                doc["claims"] = claims
                continue
            m = re.match(r"^([A-Za-z_][A-Za-z0-9_]*):\s*(.*)$", line)
            if not m:
                raise Fail(f"formalization.yaml:{lineno}: unexpected top-level line {raw!r}")
            doc[m.group(1)] = parse_yaml_scalar(m.group(2))
        else:
            m_item = re.match(r"^\s*-\s+([A-Za-z_][A-Za-z0-9_]*):\s*(.*)$", line)
            if m_item:
                cur = {m_item.group(1): parse_yaml_scalar(m_item.group(2))}
                claims.append(cur)
                continue
            m_kv = re.match(r"^\s+([A-Za-z_][A-Za-z0-9_]*):\s*(.*)$", line)
            if m_kv and cur is not None:
                cur[m_kv.group(1)] = parse_yaml_scalar(m_kv.group(2))
                continue
            raise Fail(f"formalization.yaml:{lineno}: unexpected claim line {raw!r}")
    return doc


def check_registry_metadata(src):
    spec_path = ROOT / "comparator_spec.json"
    yaml_path = ROOT / "formalization.yaml"
    if not spec_path.is_file():
        raise Fail("missing comparator_spec.json")
    if not yaml_path.is_file():
        raise Fail("missing formalization.yaml")
    try:
        comp = json.loads(spec_path.read_text(encoding="utf-8"))
    except json.JSONDecodeError as e:
        raise Fail(f"invalid comparator_spec.json: {e}") from e
    for req in ("spec_module", "bridge_module", "theorem_names", "spec_targets",
                "permitted_axioms", "lean_toolchain", "spec_allowed_import_prefixes"):
        if req not in comp:
            raise Fail(f"comparator_spec.json missing key {req!r}")
    if comp["spec_module"] != "LeanGeom.Spec":
        raise Fail(f"unexpected spec_module: {comp['spec_module']!r}")
    if comp["bridge_module"] != "LeanGeom.SpecBridge":
        raise Fail(f"unexpected bridge_module: {comp['bridge_module']!r}")
    if set(comp["permitted_axioms"]) != STANDARD:
        raise Fail(f"unexpected permitted_axioms: {comp['permitted_axioms']!r}")
    tc = (ROOT / "lean-toolchain").read_text(encoding="utf-8").strip()
    if comp["lean_toolchain"] != tc:
        raise Fail(f"toolchain mismatch: {comp['lean_toolchain']!r} != {tc!r}")
    if comp.get("enable_nanoda", False):
        raise Fail("enable_nanoda must be false (nanoda is not installed)")

    fdoc = parse_formalization_yaml(yaml_path.read_text(encoding="utf-8"))
    if fdoc.get("toolchain") != tc:
        raise Fail(f"formalization.yaml toolchain mismatch: {fdoc.get('toolchain')!r} != {tc!r}")
    if set(fdoc.get("permitted_axioms") or []) != STANDARD:
        raise Fail("formalization.yaml permitted_axioms mismatch")
    claims = fdoc.get("claims")
    if not isinstance(claims, list) or not claims:
        raise Fail("formalization.yaml has no claims")

    valid_statuses = {
        "kernel_checked",
        "conditional_in_lean",
        "rust_or_python_outside_lean",
        "paper_only",
    }
    cited_theorems = list(comp["theorem_names"])
    for c in claims:
        cid = c.get("id")
        status = c.get("status")
        thms = c.get("theorems")
        mod = c.get("lean_module")
        lr = c.get("line_range")
        if not cid or status not in valid_statuses or not isinstance(thms, list):
            raise Fail(f"invalid claim entry in formalization.yaml: {c!r}")
        if mod is not None:
            mkey = mod[:-5].replace("/", ".") if mod.endswith(".lean") else mod
            if mkey not in src:
                raise Fail(f"claim {cid} cites unknown module {mod!r}")
            lines = src[mkey].splitlines()
            if lr is not None:
                m_lr = re.fullmatch(r"(\d+)-(\d+)", str(lr))
                if not m_lr:
                    raise Fail(f"claim {cid} has invalid line_range {lr!r}")
                lo, hi = int(m_lr.group(1)), int(m_lr.group(2))
                if not (1 <= lo <= hi <= len(lines)):
                    raise Fail(f"claim {cid} line_range {lr!r} out of bounds (1..{len(lines)})")
        for t in thms:
            cited_theorems.append(t)

    # Verify every cited theorem/spec target appears as a declaration in our Lean sources.
    all_lean = "\n".join(src.values())
    for sym in list(comp["spec_targets"]) + cited_theorems:
        short = sym.split(".")[-1]
        if not re.search(rf"^\s*(?:theorem|def|abbrev|structure)\s+{re.escape(short)}\b", all_lean, re.M):
            raise Fail(f"registry symbol {sym!r} (decl {short!r}) not found in LeanGeom sources")

    return comp, fdoc, sorted(set(cited_theorems)), list(comp["spec_targets"])


def check_axioms(report, names):
    lines = []
    for t in names:
        m = re.search(rf"'{re.escape(t)}' depends on axioms:\s*\[([^\]]*)\]", report)
        if m:
            used = {x.strip() for x in m.group(1).split(",") if x.strip()}
            if used - STANDARD:
                raise Fail(f"{t} uses non-standard axioms {sorted(used - STANDARD)}")
            lines.append(f"  {t}: {sorted(used)}")
        elif f"'{t}' does not depend on any axioms" in report:
            lines.append(f"  {t}: []")
        else:
            raise Fail(f"no axiom report for {t}")
    return lines


def check_all(src, scan=True, quiet=False, target=None, reuse_build=False):
    say = (lambda *a: None) if quiet else (lambda *a: print(*a, flush=True))
    if scan:
        for m, text in src.items():
            # Strip line/block comments before scanning? Wait: keep strict raw scan like f14lean.
            hit = FORBIDDEN.search(text)
            if hit:
                raise Fail(f"forbidden token {hit.group(0).strip()!r} in {m}")
    comp, fdoc, cited_theorems, spec_targets = check_registry_metadata(src)
    spec_imports = check_spec_imports(
        src["LeanGeom.Spec"], tuple(comp["spec_allowed_import_prefixes"])
    )
    say(f"PASS Spec import purity: {spec_imports}")
    packages = cache_packages()
    f14_dir = (ROOT.parent / "f14lean").resolve()
    with tempfile.TemporaryDirectory(prefix="lean-geom-") as d:
        tmp = Path(d)
        proj = tmp / "lean_geom"
        (proj / "LeanGeom").mkdir(parents=True)
        (proj / ".lake").mkdir(parents=True)
        for m, text in src.items():
            (proj / (m.replace(".", "/") + ".lean")).write_text(text, encoding="utf-8")
        for f in ("lakefile.toml", "lake-manifest.json", "lean-toolchain"):
            shutil.copyfile(ROOT / f, proj / f)
        # Rewrite relative srcDir to point at the real f14lean directory.
        lf = (proj / "lakefile.toml").read_text(encoding="utf-8")
        lf = lf.replace('srcDir = "../f14lean"', f'srcDir = "{f14_dir}"')
        lf = lf.replace('srcDir = "../f14lean/real"', f'srcDir = "{f14_dir / "real"}"')
        (proj / "lakefile.toml").write_text(lf, encoding="utf-8")
        (proj / ".lake" / "packages").symlink_to(packages, target_is_directory=True)
        if reuse_build and (ROOT / ".lake" / "build").is_dir():
            shutil.copytree(ROOT / ".lake" / "build", proj / ".lake" / "build")
        env = dict(os.environ, LEAN_NUM_THREADS="1")
        env.pop("LEAN_PATH", None)
        cmd = ["lake", "build", "--no-cache"] + ([target] if target else ["LeanGeom"])
        start = time.perf_counter()
        code, out = run(cmd, proj, env)
        took = time.perf_counter() - start
        rest = MODULE_NOTE.sub("", out)
        if code or re.search(r"\b(?:warning|error)\b", rest):
            raise Fail(f"build failed or produced diagnostics ({took:.2f}s)\n{out}")
        say(f"PASS build {target or 'LeanGeom'} (lake, Mathlib cache) {took:6.2f}s")
        # Also confirm LeanGeom/Spec.lean passes standalone with -DautoImplicit=false.
        code_spec, out_spec = run(
            ["lake", "env", "lean", "-DautoImplicit=false", "LeanGeom/Spec.lean"], proj, env
        )
        rest_spec = MODULE_NOTE.sub("", out_spec)
        if code_spec or re.search(r"\b(?:warning|error)\b", rest_spec):
            raise Fail(f"LeanGeom/Spec.lean failed standalone -DautoImplicit=false check:\n{out_spec}")
        ax_names = list(dict.fromkeys(list(MAIN) + cited_theorems))
        checks = "".join(f"#check @{s}\n" for s in spec_targets)
        prints = "".join(f"#print axioms {t}\n" for t in ax_names)
        (proj / "Axioms.lean").write_text("import LeanGeom\n" + checks + prints, encoding="utf-8")
        code, out = run(["lake", "env", "lean", "Axioms.lean"], proj, env)
        if code or re.search(r"\berror\b", out):
            raise Fail(f"axiom report failed (missing theorem?)\n{out}")
        ax_lines = check_axioms(out, ax_names)
        say(f"PASS axioms: {len(MAIN)} main theorems (+ {len(ax_names) - len(MAIN)} registry-extra) "
            f"use only {sorted(STANDARD)}")
        say(f"PASS registry: comparator_spec.json ({len(comp['theorem_names'])} theorems, "
            f"{len(spec_targets)} spec targets) & formalization.yaml ({len(fdoc['claims'])} claims) verified")
        for line in ax_lines:
            say(line)
        return took


TAMPERS = (
    ("sorry in proof (scan on)", "LeanGeom.CertBridge",
     "fun d hc => ⟨polytopeOfCert d hc, polytopeOfCert_mono hc, polytopeOfCert_numFacets hc⟩",
     "sorry", True, "LeanGeom.CertBridge"),
    ("sorry in proof (scan off)", "LeanGeom.CertBridge",
     "fun d hc => ⟨polytopeOfCert d hc, polytopeOfCert_mono hc, polytopeOfCert_numFacets hc⟩",
     "sorry", False, "LeanGeom.CertBridge"),
    ("new axiom used by main theorem (scan off)", "LeanGeom.CertBridge",
     "theorem exists_monostable_14 : ∃ K : Polytope, Polytope.Mono K ∧ K.numFacets = 14 :=\n  F14.up_of_cert certBridge_concrete",
     "axiom cheat : ∃ K : Polytope, Polytope.Mono K ∧ K.numFacets = 14\ntheorem exists_monostable_14 : ∃ K : Polytope, Polytope.Mono K ∧ K.numFacets = 14 := cheat",
     False, "LeanGeom.CertBridge"),
    ("main theorem renamed", "LeanGeom.CertBridge",
     "theorem exists_monostable_14",
     "theorem exists_monostable_14'",
     True, "LeanGeom.CertBridge"),
    ("broken theorem body", "LeanGeom.CertBridge",
     "F14.up_of_cert certBridge_concrete",
     "rfl",
     True, "LeanGeom.CertBridge"),
    ("set_option maxHeartbeats 0", "LeanGeom.CertBridge",
     "namespace LeanGeom",
     "set_option maxHeartbeats 0\nnamespace LeanGeom",
     True, "LeanGeom.CertBridge"),
    ("non-Mathlib import in Spec.lean", "LeanGeom.Spec",
     "import Mathlib.Data.Set.Card",
     "import Mathlib.Data.Set.Card\nimport LeanGeom.Polytope",
     True, "LeanGeom"),
    ("sorry in IntervalCert (scan off)", "LeanGeom.IntervalCert",
     "by decide +kernel",
     "by sorry",
     False, "LeanGeom"),
)


def tamper():
    base = sources()
    for desc, mod, old, new, scan, _tgt in TAMPERS:
        src = dict(base)
        if old not in src[mod]:
            raise Fail(f"tamper anchor not found for {desc!r}")
        src[mod] = src[mod].replace(old, new, 1)
        try:
            # Build full LeanGeom so Axioms.lean sees any tampered/renamed module.
            check_all(src, scan=scan, quiet=True, target="LeanGeom", reuse_build=True)
        except Fail as e:
            print(f"PASS tamper rejected: {desc}: {str(e).splitlines()[0][:100]}", flush=True)
        else:
            raise Fail(f"tamper NOT rejected: {desc}")


def main(args):
    if args not in ([], ["--tamper"]):
        print(__doc__, file=sys.stderr)
        return 2
    try:
        if args == ["--tamper"]:
            tamper()
            print(f"PASS LeanGeom tamper tests ({len(TAMPERS)}/{len(TAMPERS)} rejected)")
            return 0
        src = sources()
        took = check_all(src)
        print(f"PASS LeanGeom ({took:.2f}s, {len(MODULES)} modules, {len(MAIN)} main theorems)")
    except Fail as e:
        print(f"FAIL {e}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
