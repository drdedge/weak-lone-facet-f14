"""Attachment map for the 19 one-leaf #177 attachments (paths/replay67).

Reads programme/ledger.json (the programme's own record of which F13 tree is the F12 template
plus one extra leaf under node `label`) and prints, for each of the 22 trees of the 3+8, 4+7 and
5+6 rows, the label, the depth of the new leaf, and whether the label is inside the profile the
reader's own text claims to cover.  Stdlib only.   Usage, from /tmp:
    python3.12 -IBS attach_map.py /tmp/r67/research/monostable-9-through-13/programme
It prints a tab-separated table and exits non-zero if the covered set differs from the
ledger's `programme_exclusions` (13) lists.
"""
import json, sys
from pathlib import Path

prog = Path(sys.argv[1])
led = json.loads((prog / "ledger.json").read_text())
tmpl = {int(k): v for k, v in led["templates"].items()}
ext = {int(k): v for k, v in led["extensions_by_parent"].items()}
excl = led["programme_exclusions"]["13"]

# What each reader's own text says it covers (label = parent of the extra leaf in the F12 template).
# 3+8 : programme/split38/README.md + rotation/check38.md table "Attachment labels | Coverage"
# 4+7 : split38/HIGH47.md  "additional rows through depth two, children of the short second row at
#       depth three, and descendants of the long second row through depth five"
# 5+6 : central/README.md:36-40 and audit38/check56.log "5+6 plus free depth two"
claimed = {
    2551: {0, 1, 2, 4, 5, 6, 7, 8, 9},
    2743: {0, 1, 2, 5, 6, 7, 8},
    2923: {0, 1, 6},
}
name = {2551: "split38", 2743: "four_seven", 2923: "five_six"}


def depth(p):
    d = [0]
    for j in p[1:]:
        d.append(d[j] + 1)
    return d


print("template\tlabel\tF13_tree\tparent_depth\tnew_leaf_depth\tinside_claimed_profile")
got = {}
for t in (2551, 2743, 2923):
    p = tmpl[t]
    d = depth(p)
    for a, tid in enumerate(ext[t]):
        inside = a in claimed[t]
        if inside:
            got.setdefault(name[t], []).append(tid)
        print(f"{t}\t{a}\t{tid}\t{d[a]}\t{d[a]+1}\t{'YES' if inside else 'no'}")
ok = all(sorted(got[k]) == sorted(excl[k]) for k in got)
print("covered sets equal ledger programme_exclusions[13] for split38/four_seven/five_six:", ok)
sys.exit(0 if ok else 1)
