"""Our own implementations of the combinatorial hypotheses of several repo route theorems.

Written from the theorem statements in the route READMEs (cited per function), NOT from the repo's
`applies`/`direct` code, which is only used afterwards to compare.  Standard library only.

A tree is a nested tuple (children).  A "node path" is the tuple of node ids from depth 1 down to the node,
so depth = len(path).  "All paths reaching depth d pass through one vertex at depth k" is
    len({p[:k] for p in nodes if len(p) >= d}) == 1.
"""


def node_paths(t):
    out, cnt = [], [0]

    def go(x, pre):
        for c in x:
            cnt[0] += 1
            p = pre + (cnt[0],)
            out.append(p)
            go(c, p)
    go(t, ())
    return out


def _h(nodes):
    return max((len(p) for p in nodes), default=0)


def _share(nodes, d, k):
    """all nodes at depth >= d share one ancestor at depth k"""
    return len({p[:k] for p in nodes if len(p) >= d}) == 1


def _count_at(nodes, d):
    return sum(1 for p in nodes if len(p) == d)


def walk13(t):
    """walk13/README.md:8-14.  Height 7: reach 4 via one depth-2 vertex, reach 5 via one depth-3,
    reach 7 via one depth-4.  Second case: a new root above any such tree (height 8, pairs (1,2),(3,5),(4,6),(5,8)
    = reach depth 2 via depth 1, 5 via 3, 6 via 4, 8 via 5)."""
    n = node_paths(t)
    h = _h(n)
    if h == 7:
        return _share(n, 4, 2) and _share(n, 5, 3) and _share(n, 7, 4)
    if h == 8:
        return _share(n, 2, 1) and _share(n, 5, 3) and _share(n, 6, 4) and _share(n, 8, 5)
    return False


def walk8x(t):
    """walk8x/README.md table: height 8; reach 3 via depth 2, 4 via 3, 6 via 4, 8 via 5."""
    n = node_paths(t)
    return _h(n) == 8 and _share(n, 3, 2) and _share(n, 4, 3) and _share(n, 6, 4) and _share(n, 8, 5)


def switch7(t):
    """switch7/README.md:3-9.  Height h in {7,8}, k = h-5.  Each depth 2..k has exactly one vertex, and all
    paths reaching depth h-1 go through a common vertex at depth k+1."""
    n = node_paths(t)
    h = _h(n)
    if h not in (7, 8):
        return False
    k = h - 5
    return all(_count_at(n, d) == 1 for d in range(2, k + 1)) and _share(n, h - 1, k + 1)


def switch7_siblings(t):
    """switch7/SIBLINGS.md:3-9 and the variant at 73-76.  Height 7: all paths reaching depth 2 go through one depth-1 row.  Height 8: exactly
    one depth-1 row and one depth-2 row.  Then, with k = h-5: all paths reaching depth k+1 pass through a common
    pivot at depth k, and all reaching h-1 through a common child of it."""
    n = node_paths(t)
    h = _h(n)
    if h == 8 and _count_at(n, 1) == 1 and _count_at(n, 3) == 1 and _share(n, 7, 4):
        return True     # SIBLINGS.md:73-76 "A second height-eight case": depth-one and depth-three rows unique
    if h == 7:
        pre = _share(n, 2, 1)
    elif h == 8:
        pre = _count_at(n, 1) == 1 and _count_at(n, 2) == 1
    else:
        return False
    k = h - 5
    return pre and _share(n, k + 1, k) and _share(n, h - 1, k + 1)


def stem9x_late(t):
    """stem9x/README.md:3-12 with stem9x/LATE.md:3-5.  Height 9; levels 1..5 each contain just one nonleaf row
    (any number of leaves allowed); at level six, all paths of length >= 8 go through one level-six row."""
    n = node_paths(t)
    if _h(n) != 9:
        return False
    return all(_share(n, d + 1, d) for d in range(1, 6)) and _share(n, 8, 6)


def deep13_advance(t):
    """deep13/ADVANCE.md:3-9.  Height nine, the root has just one child r, and the tree at r satisfies the
    four-anchor conditions: in original depths, paths of length 4,5,7,9 share a vertex at depth 3,4,5,6."""
    n = node_paths(t)
    return (_h(n) == 9 and len(t) == 1 and _share(n, 4, 3) and _share(n, 5, 4)
            and _share(n, 7, 5) and _share(n, 9, 6))


def deep13_general(t):
    """deep13/GENERAL.md:3-9 (with deep13/README.md:5-12).  Root has one child r, r has one child p; below p the
    height is seven; relative to p, paths reaching depth 4 share a depth-2 vertex, depth 5 share depth 3,
    depth 7 share depth 4.  In original depths (p at depth 2): reach 6 via depth 4, 7 via 5, 9 via 6."""
    n = node_paths(t)
    if not (_h(n) == 9 and len(t) == 1 and len(t[0]) == 1):
        return False
    return _share(n, 6, 4) and _share(n, 7, 5) and _share(n, 9, 6)


RULES = {
    "walk13": walk13,
    "walk8x": walk8x,
    "switch7/count": switch7,
    "switch7/siblings": switch7_siblings,
    "stem9x/late": stem9x_late,
    "deep13/advance": deep13_advance,
    "deep13/general": deep13_general,
}
