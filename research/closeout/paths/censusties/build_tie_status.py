"""Build tie_status.tsv from the tree ledger (read-only). Stdlib only.

Run from anywhere: python3 -IBS build_tie_status.py
Writes tie_status.tsv next to this file. Reads ../treeledger/ledger.tsv.
"""
import csv
from pathlib import Path

HERE = Path(__file__).resolve().parent
LEDGER = HERE.parent / "treeledger" / "ledger.tsv"

# Per-route basis. Labels: P re-derived here, E replayed exactly here (margin harness), A taken as stated.
SHARED = "shared=P(outer13 centroid,-v/3,caps,triangle,BM;section 8;squared-slack;diameter ball;old rows)"
ROUTE = {
    "chain": ("YES", "unchanged G0: A1 chain cap exact integers (treeledger)"),
    "two-copies/span13/pivot": ("YES", SHARED + ";copy rule=P(SHORTCUTS.md:40-56, equality edge);span13 pivot=P/A;margin=E(span13/pivot.py via outer13/triangle.py min ratio 1.00409)"),
    "span13/count": ("YES", SHARED + ";span13 two groups/unique/switch=P/A;margin=E(focus/pair.py machinery min surplus 5.7e14 units)"),
    "copy/span13/count": ("YES", SHARED + ";copy rule=P;span13=P/A;margin=E(min surplus 5.7e14 units)"),
    "focus/pair": ("YES", SHARED + ";pair parent ball+cap=P;margin=E(focus/pair.py min surplus 3.5e14 units; eight.py ratio 1.00124; height5-new stage ratio 1.00066, fork ratio 1.0000016)"),
    "walk13/count": ("YES", SHARED + ";walk13 old root ball, parent corner, wedge=P;margin=E(walk13/walk.py min ratio 1.0000057)"),
    "copy/walk13/count": ("YES", SHARED + ";copy rule=P;walk13=P;margin=E(min ratio 1.0000057)"),
    "walk8x/count": ("YES", SHARED + ";walk8x=P/A;margin=E(walk8x/direct.py min ratio 1.0000080)"),
    "switch7/count": ("YES", SHARED + ";switch7 steps1-3=P;margin=E(switch7/switch.py: triangle 1.00055, direct 1.000026)"),
    "copy/switch7/count": ("YES", SHARED + ";copy rule=P;switch7=P;margin=E(as switch7)"),
    "switch7/siblings": ("YES", SHARED + ";siblings=P/A;margin=E(switch7/siblings.py: triangle 1.000064, direct 1.000026; outer13/branch.py 1.000064)"),
    "deep13/general": ("YES", SHARED + ";deep13 tilt reversal, three cases=P/A;margin=E(deep13/general.py 1.0032, ninth 1.0054, walk 1.000031, triangle 1.0000041)"),
    "copy/deep13/general": ("YES", SHARED + ";copy rule=P;deep13=P/A;margin=E(as deep13/general)"),
    "deep13/advance": ("YES", SHARED + ";ADVANCE sin g/n<1.15 claim=P/A;margin=E(deep13/advance.py: triangle 1.00062, direct 1.0000080)"),
    "stem9x/late": ("YES", SHARED + ";stem10 crossing/tridiagonal ball/chain tangent=A(text weak, l.126);margin=E(stem10/check.py via stem9x/late.py min integer surplus 2; stem10 min 1/22777 relative)"),
    "twig13/check": ("YES", SHARED + ";stem10 crossing=A;margin=E(twig13/check.py min integer surplus 1, relative 4.4e-5)"),
    "twig13/arc": ("YES", SHARED + ";axis13/arc shared terminal=A(arc.md:179 weak);margin=E(twig13/arc.py: arc surplus 5.1e19 units, stem10 surplus 1)"),
    "axis13/crown": ("YES", SHARED + ";crown stopping=P/A;margin=E(axis13/crown.py arc surplus 6.2e17 units)"),
    "axis13/six": ("YES", SHARED + ";0.746 pair bound=P(exact max 0.7459554, margin 4.4e-5, attained at full tie);margin=E(axis13/check.py ratio 1.00028)"),
    "axis13/early": ("YES", SHARED + ";early stopping lemma=P/A;margin=E(axis13/early.py arc surplus 6.2e17 units)"),
    "axis13/double": ("YES", SHARED + ";three-score sum<1=P;margin=E(axis13/double.py twin surplus 6.2e17 units)"),
    "axis13/twin": ("YES", SHARED + ";twin pricing=A(text weak);margin=E(axis13/twin.py surplus 6.2e17 units)"),
}
STAGE = {
    "171": ("YES", "M4: twelve-cleanroom PROOF.md:179-181 (only strict violation after outward bounds excludes), :795 closed children;margin=E(verify_twelve.py min integer surplus 23200851610 over 202369 passing tests; 13-label bonus set = ledger 171 set)"),
    "177": ("YES-A", "M4: text weak (split38/README.md:12, other/README.md:11, central/README.md:42,82-90), strict excess only;replay=E partial (programme/replay.py primary identical to logs/primary.txt; twins/verify, split38/verify_extensions, other/verify,check_angles,check_shift identical to receipts) + A (audit38 extensions, rotation checks, C++ forks not run)"),
    "185": ("YES-A", "M4: text weak (minimum13/transfer/README.md:7-8 'All estimates include equality', siblings/README.md:8);certificates not replayed=A"),
    "192": ("YES-A", "M5: note text weak + printed positive minimum surpluses;C++/Rust readers not replayed=A"),
}
SKIP192 = {"ROOT2.md", "THREE.md"}  # T5888, T6597: paths/ties5888


def classify(row):
    route = row["ours_route"]
    if route == "OPEN":
        return "UNKNOWN", "live arm, no exclusion of ours (M1)"
    stage, _, rest = route.partition("/")
    if stage == "164":
        return ROUTE[rest]
    if stage == "192" and rest in SKIP192:
        return "UNKNOWN", "M2: audited separately in paths/ties5888 (not here)"
    status, basis = STAGE[stage]
    return status, basis + ";route=" + route


def main():
    with LEDGER.open(newline="") as f:
        rows = list(csv.DictReader(f, delimiter="\t"))
    assert len(rows) == 12486
    out = []
    for r in rows:
        s, b = classify(r)
        if r["tie_status"] == "YES":
            assert s == "YES", r["tree_id"]
        out.append((int(r["tree_id"]), s, b))
    out.sort()
    with (HERE / "tie_status.tsv").open("w", newline="") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(["tree_id", "new_tie_status", "basis"])
        w.writerows(out)
    from collections import Counter
    old = Counter(r["tie_status"] for r in rows)
    new = Counter(s for _, s, _ in out)
    moved = Counter(s for (i, s, _), r in zip(out, sorted(rows, key=lambda r: int(r["tree_id"]))) if r["tie_status"] == "UNKNOWN")
    print("old", dict(old), "new", dict(new), "UNKNOWN moved to", dict(moved))


if __name__ == "__main__":
    main()
