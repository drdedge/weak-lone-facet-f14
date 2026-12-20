"""Print exact data of the 14-facet witness: vertices, centroid, volume, polar rows, link ratios.
Independent of witness.py except for reading the same table. Standard library only."""
from fractions import Fraction as Q
from itertools import combinations
from pathlib import Path
import runpy, sys

here = Path(__file__).resolve().parent
rows = runpy.run_path(str(here / 'witness.py'))['table']()
dot = lambda x, y: sum(a*b for a, b in zip(x, y))
cross = lambda x, y: tuple(x[i-2]*y[i-1]-x[i-1]*y[i-2] for i in range(3))
N = [r[:3] for r in rows]
verts = {}
for t in combinations(range(14), 3):
    a, b, c = (N[i] for i in t)
    det = dot(a, cross(b, c))
    if not det:
        continue
    bas = (cross(b, c), cross(c, a), cross(a, b))
    p = tuple(Q(sum(rows[n][3]*v[k] for n, v in zip(t, bas)), det) for k in range(3))
    if all(dot(r[:3], p) <= r[3] for r in rows):
        verts.setdefault(p, set()).update(t)
V = sorted(verts)
assert len(V) == 24
# volume and centroid by coning each facet polygon (vertices sorted by angle, exact via cross products)
def face_tris(i):
    pts = [v for v in V if i in verts[v]]
    n = N[i]
    c = tuple(sum(p[k] for p in pts)/len(pts) for k in range(3))
    # order around c: sort using an exact comparator
    from functools import cmp_to_key
    def cmp(p, q):
        s = dot(n, cross(tuple(a-b for a, b in zip(p, c)), tuple(a-b for a, b in zip(q, c))))
        return -1 if s > 0 else (1 if s < 0 else 0)
    # half-plane split to keep comparator transitive
    ref = tuple(a-b for a, b in zip(pts[0], c))
    def half(p):
        d = tuple(a-b for a, b in zip(p, c))
        s = dot(n, cross(ref, d))
        return 0 if (s > 0 or (s == 0 and dot(ref, d) > 0)) else 1
    pts.sort(key=cmp_to_key(lambda p, q: (half(p)-half(q)) or cmp(p, q)))
    return [(c, pts[j], pts[(j+1) % len(pts)]) for j in range(len(pts))]
vol6 = Q(0); mom = [Q(0)]*3
for i in range(14):
    for tri in face_tris(i):
        w = abs(dot(tri[0], cross(tri[1], tri[2])))
        vol6 += w
        mom = [m + w*sum(p[k] for p in tri) for k, m in enumerate(mom)]
centre = tuple(m/(4*vol6) for m in mom)
volume = vol6/6
polar = []
for *a, d in rows:
    gap = d-dot(a, centre)
    assert gap > 0
    polar.append(tuple(x/gap for x in a))
parent = [0, 1, 2, 3, 4, 5, 0, 7, 8, 9, 10, 11, 12]
ratios = [dot(x, polar[j])/dot(x, x) for x, j in zip(polar[1:], parent)]
stable = [i for i, x in enumerate(polar) if all(dot(x, y) < dot(x, x) for j, y in enumerate(polar) if j != i)]
assert stable == [0]
mx = [max(dot(x, y)/dot(x, x)-1 for j, y in enumerate(polar) if j != i) for i, x in enumerate(polar)]
fl = lambda q: f"{float(q):.7g}"
print("vertices (24):")
for v in V:
    print("  ", ", ".join(str(c) for c in v))
print("volume =", volume, "=", fl(volume))
print("centroid =", [str(c) for c in centre])
print("centroid (decimal) =", [fl(c) for c in centre])
print("bit lengths of centroid numerators/denominators:", [(c.numerator.bit_length(), c.denominator.bit_length()) for c in centre])
print("stable facets:", stable)
print("link ratios b_i.b_p(i)/|b_i|^2 for i=1..13 (parent list 0,1,2,3,4,5 | 0,7,8,...,12):")
for i, r in enumerate(ratios, 1):
    print(f"   i={i:2d} parent={parent[i-1]:2d}  ratio-1 = {fl(r-1)}")
print("smallest link ratio - 1 =", fl(min(ratios)-1), "at i =", ratios.index(min(ratios))+1)
print("for every i != 0: max_j b_j.b_i/|b_i|^2 - 1 >", fl(min(mx[1:])), "(i =", mx.index(min(mx[1:])), ")")
print("root: max_j b_j.b_0/|b_0|^2 =", fl(mx[0]+1), "< 1 (stable)")
print("root margin 1 - max_j b_0.b_j/|b_0|^2 =", fl(1-max(dot(polar[0], y)/dot(polar[0], polar[0]) for y in polar[1:])))
