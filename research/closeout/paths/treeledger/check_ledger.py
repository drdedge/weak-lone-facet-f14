"""Replay check of ledger.tsv.  Standard library only; reads the ledger and, if present, the repo.

    cd /tmp && python3 -IBS <repo>/research/closeout/paths/treeledger/check_ledger.py

Re-derives the list of 12,486 rooted trees on 13 nodes (own enumeration, own ACE ranking, own Otter
recursion), then checks the structure of the ledger:
  * exactly 12,486 data rows, ids 0..12485 once each, no duplicate tree shape, each parents array a rooted tree
  * tree_id equals the ACE rank of the shape given by the parents column
  * every row has exactly one class from {census-excluded, arm-closed, live-arm}; class counts and the five
    two-arm trees (2+10 .. 6+6) are re-derived from the shapes
  * column values lie in their allowed sets and derived columns are consistent with their inputs
  * route/stage counts equal the repo's 12,367 / 47 / 29 / 18 / 22 / 3 (history.json), when the repo is there
  * preprint step columns reproduce the printed Table 4 cardinalities (trees remaining after each step)
Prints OK lines and exits non-zero on the first failure.  Runtime: about 5 s.
"""
import csv
import json
import subprocess
import sys
from collections import Counter
from pathlib import Path

HERE = Path(__file__).resolve().parent
RES = HERE.parents[2]
N = 13
fails = []


def check(cond, msg):
    if not cond:
        fails.append(msg)
        print("FAIL:", msg)
        return False
    print("ok:  ", msg)
    return True


# ---------------------------------------------------------------- own enumeration and ACE ranks
def otter(n):
    t = [0, 1]
    for m in range(2, n + 1):
        s = sum(t[m - k] * sum(j * t[j] for j in range(1, k + 1) if k % j == 0) for k in range(1, m))
        assert s % (m - 1) == 0
        t.append(s // (m - 1))
    return t


T = otter(N)
check(T[N] == 12486, f"Otter recursion: t_13 = {T[N]}")

# forms of size n as sorted tuples of child forms, built bottom-up from multisets of smaller forms
forms = {1: [()]}
for n in range(2, N + 1):
    acc = set()

    def build(rem, bound, cur):
        if rem == 0:
            acc.add(tuple(sorted(cur)))
            return
        for k in range(min(rem, n - 1), 0, -1):
            for f in forms[k]:
                key = (k, f)
                if bound is not None and key > bound:
                    continue
                build(rem - k, key, cur + [f])
    build(n - 1, None, [])
    forms[n] = sorted(acc)
    check(len(forms[n]) == T[n], f"enumerated {len(forms[n])} rooted trees on {n} nodes (t_{n} = {T[n]})") if n in (10, 13) else None
    assert len(forms[n]) == T[n]

# ACE rank: order children-tuples of tags (size, j)
rank_of = {}
ordered = {}
for n in range(1, N + 1):
    keyed = sorted((tuple(sorted(rank_of[c] for c in f)), f) for f in forms[n])
    assert len({k for k, _ in keyed}) == len(keyed)
    for j, (_, f) in enumerate(keyed):
        rank_of[f] = (n, j)
    ordered[n] = [f for _, f in keyed]


def shape(par):
    ch = [[] for _ in par]
    root = None
    for i, p in enumerate(par):
        if p < 0:
            if root is not None:
                return None
            root = i
        else:
            if not 0 <= p < len(par) or p == i:
                return None
            ch[p].append(i)
    if root is None:
        return None
    seen = set()

    def f(v):
        if v in seen:
            raise ValueError
        seen.add(v)
        return tuple(sorted(f(c) for c in ch[v]))
    try:
        s = f(root)
    except (ValueError, RecursionError):
        return None
    return s if len(seen) == len(par) else None


def height(t):
    return 1 + max(map(height, t)) if t else 0


def path(k):
    t = ()
    for _ in range(k):
        t = (t,)
    return t


# ---------------------------------------------------------------- the ledger
with open(HERE / "ledger.tsv", encoding="utf-8", newline="") as fh:
    rd = csv.reader(fh, delimiter="\t")
    head = next(rd)
    data = [dict(zip(head, r)) for r in rd]
    assert all(len(r) == len(head) for r in csv.reader(open(HERE / "ledger.tsv", encoding="utf-8"), delimiter="\t"))

check(len(data) == 12486, f"ledger has {len(data)} data rows (12486 required)")
ids = [int(r["tree_id"]) for r in data]
check(sorted(ids) == list(range(12486)) and len(set(ids)) == 12486, "tree_id = 0..12485 exactly once each, no duplicates")
check(ids == list(range(12486)), "rows are in tree_id order")

shapes = []
bad = 0
for r in data:
    par = [int(x) for x in r["parents"].split(",")]
    s = shape(par) if len(par) == N and par[0] == -1 else None
    if s is None:
        bad += 1
    shapes.append(s)
check(bad == 0, "every parents array is a valid 13-node rooted tree with root 0")
check(len(set(shapes)) == 12486, "12486 pairwise non-isomorphic shapes (no duplicate tree)")
check(set(shapes) == set(forms[N]), "ledger shapes = own enumeration of all rooted trees on 13 nodes")
check(all(rank_of[s] == (N, i) for i, s in enumerate(shapes)), "tree_id equals the independently recomputed ACE rank of its parents array")
check(all(int(r["height"]) == height(s) for r, s in zip(data, shapes)), "height column equals height of the shape")

# classes
CL = {"census-excluded", "arm-closed", "live-arm"}
check(all(r["class"] in CL for r in data), "every row has exactly one class in {census-excluded, arm-closed, live-arm}")
cc = Counter(r["class"] for r in data)
check(cc == {"census-excluded": 12481, "arm-closed": 2, "live-arm": 3}, f"class counts {dict(cc)}")
# a path arm of k nodes below the root is path(k-1) as a child form; root = tuple of the two arm forms
two = {}
for a in range(2, 7):
    f = tuple(sorted([path(a - 1), path(12 - a - 1)]))
    two[f] = f"{a}+{12 - a}"
armrows = {int(r["tree_id"]): r["arm"] for r in data if r["arm"]}
derived = {rank_of[f][1]: lab for f, lab in two.items()}
check(armrows == derived == {5888: "2+10", 6597: "3+9", 7077: "4+8", 7509: "5+7", 7719: "6+6"},
      "the five two-arm trees and their splits are re-derived from the shapes")
check({int(r["tree_id"]) for r in data if r["class"] == "live-arm"} == {7077, 7509, 7719}, "live arms are 4+8, 5+7, 6+6")
check({int(r["tree_id"]) for r in data if r["class"] == "arm-closed"} == {5888, 6597}, "arm-closed are 2+10 (T5888) and 3+9 (T6597)")
check(all((r["ours_route"] == "OPEN") == (r["class"] == "live-arm") for r in data), "ours_route is OPEN exactly for the live arms")

# allowed values and consistency
check(all(r["tie_status"] in ("YES", "NO", "UNKNOWN") for r in data), "tie_status in {YES, NO, UNKNOWN}")
check(all(r["reproduced_indep"] in ("YES", "NO") for r in data), "reproduced_indep in {YES, NO}")
check(all((r["reproduced_indep"] == "YES") == bool(r["repro_method"]) for r in data if r["class"] != "live-arm"),
      "reproduced_indep YES iff a re-derivation method is recorded")
check(all(r["proves"] == ("preprint" if r["class"] == "live-arm" else "both") for r in data), "proves column consistent with class")
check(all(r["repo_code_replay"] in ("YES", "SETS", "NO") for r in data), "repo_code_replay in {YES, SETS, NO}")
check(all((r["repo_code_replay"] == "YES") == r["ours_route"].startswith("164/") for r in data), "repo_code_replay YES exactly for stage-164 routes")
yes = [int(r["tree_id"]) for r in data if r["tie_status"] == "YES"]
check(yes == [i for i, s in enumerate(shapes) if height(s) <= 3] and len(yes) == 1001,
      "tie_status YES is exactly the 1001 trees of height <= 3 (A1 exact integer test)")
check(all(r["tie_status"] == "UNKNOWN" for r in data if r["tie_status"] != "YES"), "every other row is UNKNOWN (none is NO at the combined level)")
check(all(r["pre_phase"] == ("depth3" if int(r["height"]) <= 3 else r["pre_phase"]) for r in data), "height<=3 rows have preprint phase depth3")

# stage counts from the repo (optional)
st = Counter(r["ours_route"].split("/")[0] for r in data)
check(dict(st) == {"164": 12367, "171": 47, "177": 29, "185": 18, "192": 22, "OPEN": 3}, f"route stage counts {dict(st)}")
hist = RES / "monostable-9-through-13/consolidation/preparation/history.py"
if hist.exists():
    out = subprocess.run([sys.executable, "-IBS", str(hist), "--all"], capture_output=True, text=True, cwd="/tmp", check=True).stdout
    own = {}
    for line in out.splitlines():
        f = line.split()
        if len(f) >= 15 and f[0].isdigit() and f[2] == "-1" and ("/" in f[1] or f[1] == "OPEN"):
            own[int(f[0])] = (f[1], ",".join(f[2:]))
    check(len(own) == 12486 and all(own[int(r["tree_id"])] == (r["ours_route"], r["parents"]) for r in data),
          "ours_route and parents equal the repo's history.py --all for all 12486 trees")
unrep = RES / "closeout/census/f13_unreproduced.tsv"
if unrep.exists():
    u = [l.split("\t") for l in unrep.read_text().splitlines()[1:]]
    byid = {int(r["tree_id"]): r for r in data}
    check(len(u) == 4090 and all(byid[int(a)]["ours_route"] == c for a, b, c in u),
          "all 4090 rows of f13_unreproduced.tsv are in the ledger with the same route")
    check(all(byid[int(a)]["class"] != "live-arm" for a, b, c in u), "none of the 4090 is a live arm")

# preprint steps against the printed Table 4 (trees remaining after step j)
T4 = {16: 2533, 17: 2533, 65: 438, 77: 281, 78: 281, 94: 280, 95: 280, 148: 238, 201: 225, 285: 8, 295: 5,
      296: 4, 297: 3, 298: 2, 299: 1, 300: 0}
last = {int(r["tree_id"]): (int(r["pre_step"]) if r["pre_step"] else None) for r in data}
check(sum(v is not None for v in last.values()) == 11485, "11485 trees have a vertex at depth >= 4 (Table 4 first row)")
okT4 = all(sum(1 for v in last.values() if v is not None and v > j) == n for j, n in T4.items())
check(okT4, "preprint last-step column reproduces Table 4 'Trees' at all 16 listed steps")
check({i: last[i] for i in (7719, 7509, 7077, 5888, 6597)} == {7719: 296, 7509: 297, 7077: 298, 5888: 299, 6597: 300},
      "preprint closes 6+6, 5+7, 4+8, 2+10, 3+9 at steps 296..300")

print()
if fails:
    print(f"{len(fails)} CHECK(S) FAILED")
    sys.exit(1)
print("ALL CHECKS PASSED")
