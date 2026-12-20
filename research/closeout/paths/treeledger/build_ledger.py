"""Build the 13-node rooted-tree ledger (one row per tree) for the weak (tie-allowed) convention.

Run (stdlib only, read-only on the repo, writes only into this folder):
    cd /tmp && python3 -IBS <repo>/research/closeout/paths/treeledger/build_ledger.py [--archive DIR]

Inputs, all read-only:
  * research/closeout/census/{census,caps,lemmas_facet}.py   our exact enumeration, ACE ranks, Tier A/B lemmas
  * research/monostable-9-through-13/consolidation/preparation/history.py   --all   (repo owner route per tree)
                                                                            --source (re-runs the pinned predicates)
  * research/monostable-9-through-13/f11-discovery/relay/shortcuts.py     (the repo's route predicates)
  * second implementations `direct(t)` in span13/count.py, walk13/count.py, twig13/{check,arc}.py
  * the preprint's assignment.json.gz (data only; never executed).  --archive DIR must hold it, or
    preprint_steps.tsv (derived from it by an earlier run of this script) is used.
Nothing is hand-copied: every row of ledger.tsv is computed here.
"""
import gzip
import hashlib
import json
import os
import re
import runpy
import subprocess
import sys
import time
from collections import Counter, defaultdict
from pathlib import Path

HERE = Path(__file__).resolve().parent
CLOSE = HERE.parents[1]                  # research/closeout
RES = CLOSE.parent                       # research
REPO = RES.parent
PREP = RES / "monostable-9-through-13/consolidation/preparation"
F11 = RES / "monostable-9-through-13/f11-discovery"
NS = CLOSE / "paths/nonstrict13"

sys.path.insert(0, str(CLOSE / "census"))
sys.path.insert(0, str(HERE))
import ind_rules                                 # noqa: E402  (ours: hypotheses re-implemented from the READMEs)
import census                                    # noqa: E402  (ours, read-only)
from lemmas_facet import A1_height_cap, B1_height4, B2_pair   # noqa: E402

T0 = time.time()
N = 13


def rel(p):
    return str(Path(p).resolve().relative_to(REPO))


def grep_line(path, pattern, flags=re.I):
    """First 'relpath:line' in file matching regex, else None."""
    p = Path(path)
    if not p.exists():
        return None
    rx = re.compile(pattern, flags)
    for i, line in enumerate(p.read_text(encoding="utf-8", errors="replace").splitlines(), 1):
        if rx.search(line):
            return f"{rel(p)}:{i}"
    return None


# ------------------------------------------------------------------ 1. trees (ours) and the repo's rows
ranked = census.ace_ranks(N)
assert len(ranked) == 12486
out = subprocess.run([sys.executable, "-IBS", str(PREP / "history.py"), "--all"],
                     capture_output=True, text=True, cwd="/tmp", check=True).stdout
owner, repo_par = {}, {}
for line in out.splitlines():
    f = line.split()
    if len(f) >= 15 and f[0].isdigit() and f[2] == "-1" and ("/" in f[1] or f[1] == "OPEN"):
        i = int(f[0])
        owner[i] = f[1]
        repo_par[i] = [int(x) for x in f[2:]]
assert len(repo_par) == 12486 and sorted(owner) == list(range(12486))
assert all(census.form_from_parents(repo_par[i]) == ranked[i] for i in range(12486))
OPEN = sorted(i for i in owner if owner[i] == "OPEN")
assert OPEN == [7077, 7509, 7719]
ARMS = {5888: "2+10", 6597: "3+9", 7077: "4+8", 7509: "5+7", 7719: "6+6"}
for a, b in ((2, 10), (3, 9), (4, 8), (5, 7), (6, 6)):
    assert ARMS[census.ace_id(census.two_arm(a, b))] == f"{a}+{b}"

# repo replay: history.py --source re-runs the pinned classification predicates and set arithmetic
t = time.time()
src = subprocess.run([sys.executable, "-IBS", str(PREP / "history.py"), "--source"],
                     capture_output=True, text=True, cwd="/tmp")
replay_ok = src.returncode == 0 and "Conditional assignments" in src.stdout
replay_secs = time.time() - t
assert replay_ok, src.stderr[-500:]

# per-tree tag as re-derived by the repo's predicates (relay/shortcuts.classify)
sc = runpy.run_path(str(F11 / "relay/shortcuts.py"))      # module level only: loads readers, no main
tag_replay = {}
for i, (tt, pp) in enumerate(zip(sc["trees"], sc["rows"], strict=True)):
    assert sc["shape"](pp) == ranked[i]
    tag_replay[i] = sc["classify"](tt, pp)
copies = sc["copies"]

H = json.loads((PREP / "history.json").read_text())
relay_ids = {i: k for k, v in H["relay"].items() for i in v}
assert len(relay_ids) == 12367
mism = [i for i in relay_ids if tag_replay[i] != relay_ids[i]]
n_replay_164 = sum(1 for i in relay_ids if tag_replay[i] == relay_ids[i])
assert not mism, mism[:5]
for i in range(12486):
    if i not in relay_ids:
        assert tag_replay[i] is None, i          # the predicates exclude nothing outside stage 164

# ------------------------------------------------------------------ 2. our independent re-derivation
def run_direct(path, name="direct"):
    return runpy.run_path(str(F11 / path))[name]

DIRECT = {
    "span13": run_direct("span13/count.py"),
    "walk13": run_direct("walk13/count.py"),
    "twig13/check": run_direct("twig13/check.py"),
    "twig13/arc": run_direct("twig13/arc.py"),
}


def height(t):
    return census.height(t)


indep = defaultdict(list)       # tree id -> list of methods that re-derive an exclusion
for i, tr in enumerate(ranked):
    if A1_height_cap(tr)[0] == census.EXCLUDED:
        indep[i].append("A1")
    if B1_height4(tr)[0] == census.EXCLUDED:
        indep[i].append("B1")
    if B2_pair(tr)[0] == census.EXCLUDED:
        indep[i].append("B2")
    for k, fn in DIRECT.items():
        if fn(tr):
            indep[i].append("direct2:" + k)
    if height(tr) <= 8:
        for k in ("span13", "walk13"):
            if any(DIRECT[k](c) for c in copies(tr)):
                indep[i].append("copy+direct2:" + k)
    for k, fn in ind_rules.RULES.items():
        if fn(tr):
            indep[i].append("own:" + k)
    if height(tr) <= 8:
        for k, fn in ind_rules.RULES.items():
            if any(fn(c) for c in copies(tr)):
                indep[i].append("copy+own:" + k)
# preorder numbering used by copies() is irrelevant: only shapes matter.

# agreement of our from-text implementations with the repo's own `applies` predicates (all 12,486 trees)
RKEY = {"walk13": "walk13/count", "walk8x": "walk8x/count", "switch7/count": "switch7/count",
        "switch7/siblings": "switch7/siblings", "stem9x/late": "stem9x/late",
        "deep13/advance": "deep13/advance", "deep13/general": "deep13/general"}
agree = ["rule\tours\trepo\tboth\tonly_ours\tonly_repo"]
for k, fn in ind_rules.RULES.items():
    mine = {i for i, tr in enumerate(ranked) if fn(tr)}
    theirs = {i for i, pp in enumerate(sc["rows"]) if sc["checks"][RKEY[k]](pp)}
    agree.append(f"{k}\t{len(mine)}\t{len(theirs)}\t{len(mine & theirs)}\t{len(mine - theirs)}\t{len(theirs - mine)}")
    assert mine == theirs, k
(HERE / "ind_rules_agreement.tsv").write_text("\n".join(agree) + "\n", encoding="utf-8")

# ------------------------------------------------------------------ 3. the preprint's per-tree step (data only)
arch = None
if "--archive" in sys.argv:
    arch = Path(sys.argv[sys.argv.index("--archive") + 1])
pre = {}
if arch is not None:
    A = json.loads(gzip.open(arch / "assignment.json.gz").read())
    P = json.loads(gzip.open(arch / "parents.json.gz").read())
    assert len(P) == 12486
    for i in range(12486):
        assert census.form_from_parents([-1] + P[i]) == ranked[i]       # archive index == our ACE rank
    steps = A["steps"]
    per = defaultdict(list)
    for tr, mark, orbit, pidx, step in A["claims"]:
        per[tr].append(step)
    with open(HERE / "preprint_steps.tsv", "w", encoding="utf-8", newline="\n") as fo:
        fo.write("tree\tn_orbits\tlast_step\tlast_step_name\n")
        for i in range(12486):
            if i in per:
                m = max(per[i])
                fo.write(f"{i}\t{len(per[i])}\t{m}\t{steps[m][0]}\n")
            else:
                fo.write(f"{i}\t0\t\t\n")
rows_pre = {}
for line in (HERE / "preprint_steps.tsv").read_text(encoding="utf-8").splitlines()[1:]:
    a, b, c, d = line.split("\t")
    rows_pre[int(a)] = (int(b), int(c) if c else None, d)
assert len(rows_pre) == 12486
for i, (norb, last, nm) in rows_pre.items():
    assert (norb == 0) == (height(ranked[i]) <= 3)          # no depth>=4 vertex <=> no claim

def pre_phase(last):
    if last is None:
        return "depth3"
    if last <= 65:
        return "front"
    if last <= 148:
        return "ordinary"
    if last <= 295:
        return "marked"
    return "arm"

ARM_STEP = {296: "6+6", 297: "5+7", 298: "4+8", 299: "2+10", 300: "3+9"}
for i, (norb, last, nm) in rows_pre.items():
    if last is not None and last >= 296:
        assert ARMS[i] == ARM_STEP[last], (i, last)
assert sum(1 for v in rows_pre.values() if v[1] is not None and v[1] >= 296) == 5

# ------------------------------------------------------------------ 4. tie evidence (auto-located lines)
WEAK = (r"weak blocker|weak comparison|weak (chain )?inequalit|ties (are )?allowed|weak equality|"
        r"equality is allowed|weak tree|weak blocking|weak relation|weak parent|including equality|"
        r"ties allowed|inequalities are weak|does not assume general position or strict|"
        r"weak edges|weak child|weak$|\|v\|\^2\s*\\le|weak comparisons")

def doc_ev(*docs):
    for d in docs:
        ln = grep_line(RES / d, WEAK)
        if ln:
            return ln
    return ""

F = "monostable-9-through-13/f11-discovery/"
M9 = "monostable-9-through-13/"
# route key (after stage, copy/ stripped) -> (docs, verifier scripts that were RUN here, argument group)
R164 = {
    "chain": ([F + "outer13/README.md"], ["closeout/census/lemmas_facet.py (A1, ours)"], "G0 height<=3 chain cap"),
    "two-copies/span13/pivot": ([F + "relay/SHORTCUTS.md", F + "span13/README.md"], ["span13/check.py"], "G1 span13 (heights 4,6)"),
    "span13/count": ([F + "span13/README.md"], ["span13/check.py"], "G1 span13 (heights 4,6)"),
    "focus/pair": ([F + "focus/pair.md"], ["focus/pair.py"], "G2 focus/pair (heights 5,6)"),
    "walk13/count": ([F + "walk13/README.md"], ["walk13/walk.py", "walk13/count.py"], "G3 walk/switch (heights 7,8)"),
    "walk8x/count": ([F + "walk8x/README.md"], ["walk8x/count.py", "walk8x/direct.py"], "G3 walk/switch (heights 7,8)"),
    "switch7/count": ([F + "switch7/README.md"], ["switch7/count.py", "switch7/switch.py"], "G3 walk/switch (heights 7,8)"),
    "switch7/siblings": ([F + "switch7/SIBLINGS.md", F + "switch7/README.md"], ["switch7/siblings.py"], "G3 walk/switch (heights 7,8)"),
    "deep13/general": ([F + "deep13/GENERAL.md", F + "deep13/README.md"], ["deep13/general.py"], "G4 deep/stem (height 9)"),
    "deep13/advance": ([F + "deep13/ADVANCE.md", F + "deep13/README.md"], ["deep13/advance.py"], "G4 deep/stem (height 9)"),
    "stem9x/late": ([F + "stem9x/LATE.md", F + "stem9x/README.md"], ["stem9x/late.py", "stem9x/check.py"], "G4 deep/stem (height 9)"),
    "twig13/check": ([F + "twig13/README.md"], ["twig13/check.py"], "G5 twig (height 10)"),
    "twig13/arc": ([F + "twig13/ARC.md", F + "twig13/README.md"], ["twig13/arc.py"], "G5 twig (height 10)"),
    "axis13/crown": ([F + "axis13/crown.md", F + "axis13/README.md"], ["axis13/crown.py"], "G6 axis13 (height<=11)"),
    "axis13/six": ([F + "axis13/six.md", F + "axis13/README.md"], ["axis13/six.py"], "G6 axis13 (height<=11)"),
    "axis13/twin": ([F + "axis13/twin.md", F + "axis13/README.md"], ["axis13/twin.py"], "G6 axis13 (height<=11)"),
    "axis13/double": ([F + "axis13/double.md", F + "axis13/README.md"], ["axis13/double.py"], "G6 axis13 (height<=11)"),
    "axis13/early": ([F + "axis13/early.md", F + "axis13/README.md"], ["axis13/early.py"], "G6 axis13 (height<=11)"),
}
RUN_OK = {}                       # script -> (rc, seconds) from the shell runs recorded in verifier_runs.tsv
vr = HERE / "verifier_runs.tsv"
if vr.exists():
    for line in vr.read_text(encoding="utf-8").splitlines()[1:]:
        s, rc, sec = line.split("\t")
        RUN_OK[s] = (int(rc), int(sec))


def route_info(route):
    """-> dict(doc_ref, verifiers, group, ours_text, ours_code, basis)."""
    if route == "OPEN":
        return dict(doc_ref="", verifiers="", group="G9 live arm (ours open)", text="NO", code="NO", basis="open")
    stage, rest = route.split("/", 1)
    copy = False
    if rest.startswith("copy/"):
        rest, copy = rest[5:], True
    if stage == "164":
        docs, ver, grp = R164[rest]
        ev = doc_ev(*docs)
        if rest == "chain":
            ev = (grep_line(CLOSE / "census/lemmas_facet.py", r"weak links") or "") + "; " + \
                 (grep_line(CLOSE / "census/lemmas_facet.py", r"def A1_height_cap") or "")
            return dict(doc_ref=ev, verifiers=";".join(ver), group=grp, text="YES", code="YES", basis="A1 exact integer test, run")
        ran = [v for v in ver if v.endswith(".py") and not v.startswith("closeout") and RUN_OK.get(v, (1, 0))[0] == 0]
        text = "YES" if ev else "UNKNOWN"
        basis = ("W+C: text weak, verifier run, no pole comparison in code" if ran and ev else
                 "W: text weak, verifier not run" if ev else "none")
        if copy:
            grp = grp + " via one root-side copy"
        return dict(doc_ref=ev or ";".join(rel(RES / d) for d in docs), verifiers=";".join(ver), group=grp,
                    text=text, code="UNKNOWN", basis=basis)
    if stage == "171":
        docs = [M9 + "twelve-cleanroom/PROOF.md", M9 + "twelve-cleanroom/README.md"]
        ev = doc_ev(*docs)
        return dict(doc_ref=ev, verifiers="twelve-cleanroom/verify_twelve.py (not run)", group="G7 stage 171 (#171 clean, 47)",
                    text="YES" if ev else "UNKNOWN", code="UNKNOWN", basis="W: text weak, verifier not run")
    if stage == "177":
        ev = doc_ev(M9 + "consolidation/CANDIDATE_177.md", M9 + "consolidation/REVIEW_178_179.md")
        return dict(doc_ref=ev, verifiers="(none run)", group="G8 stage 177 (#177/#189, 29)",
                    text="YES" if ev else "UNKNOWN", code="UNKNOWN", basis="W: text weak, verifier not run")
    if stage == "185":
        sub = "siblings" if rest.startswith("siblings") else "transfer"
        ev = doc_ev(M9 + f"minimum13/{sub}/README.md")
        return dict(doc_ref=ev, verifiers="(none run)", group="G8b stage 185 (#185, 18)",
                    text="YES" if ev else "UNKNOWN", code="UNKNOWN", basis="W: text weak, verifier not run")
    if stage == "192":
        note = rest
        ff = RES / "f13_final"
        cands = [ff / note] + [p for p in ff.rglob(Path(note).name) if p != ff / note] + \
                [ff / "FIVE.md", ff / Path(note).parent / "README.md", ff / "README.md"]   # hypotheses inherited by reference
        ev = ""
        used = ""
        for c in cands:
            if c.exists():
                e = grep_line(c, WEAK)
                used = rel(c)
                if e:
                    ev = e
                    break
        grp = "G10 whole-tree #192"
        if note in ("ROOT2.md", "THREE.md"):
            grp = "G11 2+10 / 3+9 (ours #192 vs preprint arm)"
        return dict(doc_ref=ev or used, verifiers="(none run)", group=grp,
                    text="YES" if ev else "UNKNOWN", code="UNKNOWN", basis="W: text weak, verifier not run" if ev else "none")
    raise AssertionError(route)


# preprint side
NSf = lambda n: rel(NS / n)
PRE_REF = {
    "depth3": (NSf("STRICT_core.md") + ":" + str((grep_line(NS / "STRICT_core.md", r"After the replacements no step") or ":0").split(":")[-1]), "YES"),
    "front": (NSf("STRICT_front_ordinary.md") + ":9", "YES"),
    "ordinary": (NSf("STRICT_front_ordinary.md") + ":9", "YES"),
    "marked": (NSf("STRICT_marked.md") + ":7", "YES"),
}
ARM_REF = {
    "4+8": (grep_line(NS / "STRICT_arms48.md", r"^Target: no 13-facet body with weak arms"), "YES"),
    "5+7": (grep_line(NS / "STRICT_arms57_66.md", r"^## Headline"), "YES"),
    "6+6": (grep_line(NS / "STRICT_arms57_66.md", r"^## Headline"), "YES"),
    "2+10": (grep_line(NS / "STRICT_core.md", r"\*\*O2\*\*") + "; " + grep_line(NS / "README.md", r"2\+10 and 3\+9"), "NO"),
    "3+9": (grep_line(NS / "STRICT_core.md", r"\*\*O9\*\*") + "; " + grep_line(NS / "README.md", r"2\+10 and 3\+9"), "NO"),
}

# ------------------------------------------------------------------ 5. ledger rows
HEAD = ["tree_id", "parents", "height", "class", "arm", "ours_route", "ours_step_ref", "pre_step", "pre_step_name",
        "pre_phase", "pre_step_ref", "excluding_step", "proves", "tie_text_ours", "tie_text_pre", "tie_status_ours",
        "tie_status_pre", "tie_status", "tie_basis", "tie_evidence", "reproduced_indep", "repro_method",
        "repo_code_replay", "argument_group"]
rows = []
for i in range(12486):
    r = owner[i]
    info = route_info(r)
    norb, last, nm = rows_pre[i]
    ph = pre_phase(last)
    arm = ARMS.get(i, "")
    if ph == "arm":
        pref, ptext = ARM_REF[ARMS[i]]
    else:
        pref, ptext = PRE_REF[ph]
    cls = "live-arm" if r == "OPEN" else ("arm-closed" if arm else "census-excluded")
    proves = "preprint" if r == "OPEN" else "both"
    # code status: ours YES only for A1 (run); preprint code never run here -> UNKNOWN (NO for the 2+10/3+9 arms)
    pcode = "NO" if ptext == "NO" else "UNKNOWN"
    ocode = info["code"]
    if ocode == "YES" or pcode == "YES":
        ts = "YES"
    elif ocode == "NO" and pcode == "NO":
        ts = "NO"
    else:
        ts = "UNKNOWN"
    # the live arms: ours is open, so only the preprint counts
    if cls == "live-arm":
        ts = pcode
    meth = indep.get(i, [])
    if meth:
        rep = "YES"
    else:
        rep = "NO"
    if r == "OPEN":
        rep = "NO"
    if r == "OPEN":
        replay = "NO"
    elif r.startswith("164/"):
        replay = "YES"             # tag re-derived by relay/shortcuts.classify (asserted above)
    else:
        replay = "SETS"            # set arithmetic only (history.py --source verify)
    exc = (r + " :: " + info["doc_ref"]) if r != "OPEN" else ("OPEN; preprint " + ARMS[i] + " arm :: " + pref)
    evid = info["doc_ref"] if r != "OPEN" else pref
    rows.append([
        i, ",".join(map(str, repo_par[i])), height(ranked[i]), cls, arm, r, info["doc_ref"],
        "" if last is None else last, nm, ph, pref, exc, proves, info["text"], ptext, ocode, pcode, ts,
        info["basis"], evid, rep, "|".join(meth) if meth else "", replay, info["group"],
    ])

with open(HERE / "ledger.tsv", "w", encoding="utf-8", newline="\n") as fo:
    fo.write("\t".join(HEAD) + "\n")
    for row in rows:
        fo.write("\t".join(str(x) for x in row) + "\n")

# ------------------------------------------------------------------ 6. tables
col = {h: k for k, h in enumerate(HEAD)}


def cnt(keys):
    return Counter(tuple(r[col[k]] for k in keys) for r in rows)


with open(HERE / "summary.tsv", "w", encoding="utf-8", newline="\n") as fo:
    fo.write("class\tproves\ttie_status\ttie_text_ours\ttie_text_pre\treproduced_indep\tn\n")
    for k, v in sorted(cnt(["class", "proves", "tie_status", "tie_text_ours", "tie_text_pre", "reproduced_indep"]).items()):
        fo.write("\t".join(k) + f"\t{v}\n")
with open(HERE / "groups.tsv", "w", encoding="utf-8", newline="\n") as fo:
    fo.write("argument_group\tn_trees\ttie_status\tn_reproduced_indep\tn_in_4090\n")
    unrep = {int(l.split("\t")[0]) for l in (CLOSE / "census/f13_unreproduced.tsv").read_text().splitlines()[1:]}
    g = defaultdict(lambda: [0, Counter(), 0, 0])
    for r in rows:
        x = g[r[col["argument_group"]]]
        x[0] += 1
        x[1][r[col["tie_status"]]] += 1
        x[2] += r[col["reproduced_indep"]] == "YES"
        x[3] += r[col["tree_id"]] in unrep
    for k, (n, ts, a, b) in sorted(g.items()):
        fo.write(f"{k}\t{n}\t{dict(ts)}\t{a}\t{b}\n")

# the 4,090
unrep_rows = [l.split("\t") for l in (CLOSE / "census/f13_unreproduced.tsv").read_text().splitlines()[1:]]
assert len(unrep_rows) == 4090
byid = {r[0]: r for r in rows}
methods_hit = Counter()
fam = Counter()
famrep = Counter()
with open(HERE / "unreproduced_4090.tsv", "w", encoding="utf-8", newline="\n") as fo:
    fo.write("tree_id\theight\trepo_route\tcensus_rule\tindep_methods\tre_derived_here\trepo_code_replay\ttie_text_ours\n")
    for rk, h, route in unrep_rows:
        i = int(rk)
        assert owner[i] == route
        rule = re.sub(r"^(164|171|177|185|192)/(copy/)?", lambda m: m.group(1) + "/" + ("copy/" if m.group(2) else ""), route)
        meth = indep.get(i, [])
        for m_ in set(x.split(":")[0] if x.startswith("copy") else x for x in meth):
            methods_hit[m_] += 1
        fam[rule] += 1
        famrep[rule] += bool(meth)
        fo.write(f"{i}\t{h}\t{route}\t{rule}\t{'|'.join(meth)}\t{'YES' if meth else 'NO'}\t{byid[i][col['repo_code_replay']]}\t{byid[i][col['tie_text_ours']]}\n")
n_unrep_derived = sum(1 for rk, h, route in unrep_rows if indep.get(int(rk)))
n_unrep_replayed = sum(1 for rk, h, route in unrep_rows if byid[int(rk)][col["repo_code_replay"]] == "YES")
with open(HERE / "unreproduced_by_rule.tsv", "w", encoding="utf-8", newline="\n") as fo:
    fo.write("census_rule\tn_unreproduced\tn_re_derived_here\n")
    for k in sorted(fam, key=lambda k: -fam[k]):
        fo.write(f"{k}\t{fam[k]}\t{famrep[k]}\n")


# verifier scan: do the route verifiers ever form a pole dot product or a strict foot comparison?
scan = ["script\tlines\tpole_dot_hits\tstrict_kw_hits"]
seen_s = set()
for key, (docs, ver, grp) in R164.items():
    for v in ver:
        if not v.endswith(".py") or v.startswith("closeout") or v in seen_s:
            continue
        seen_s.add(v)
        txt = (F11 / v).read_text(encoding="utf-8").splitlines()
        dots = sum(bool(re.search(r"dot\(|inner|numpy|\snp\.|\s@\s", l)) for l in txt)
        strict_kw = sum(bool(re.search(r"strict(?!=)|tie", l, re.I)) for l in txt)
        scan.append(f"{v}\t{len(txt)}\t{dots}\t{strict_kw}")
(HERE / "verifier_scan.tsv").write_text("\n".join(scan) + "\n", encoding="utf-8")

# run log
print("rows:", len(rows), " seconds:", round(time.time() - T0, 1))
print("history.py --source replay ok:", replay_ok, "in", round(replay_secs, 2), "s")
print("stage-164 tags re-derived by relay/shortcuts.classify: ", n_replay_164, "of", len(relay_ids))
print("class counts:", dict(cnt(["class"])))
print("tie_status counts:", dict(cnt(["tie_status"])))
print("independently re-derived (ours): ", sum(r[col['reproduced_indep']] == 'YES' for r in rows))
print("4,090: re-derived here:", n_unrep_derived, " repo-predicate replay:", n_unrep_replayed)
print("method hits among the 4,090:", dict(methods_hit))
print("verifier runs recorded:", len(RUN_OK))
