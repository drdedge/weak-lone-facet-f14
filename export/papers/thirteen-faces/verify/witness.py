"""Verify only the printed table. No other research data or software needed."""
from fractions import Fraction as Q
from itertools import combinations
from pathlib import Path
import re
import sys


def dot(x, y):
    return sum(a*b for a, b in zip(x, y, strict=True))


def cross(x, y):
    return tuple(x[i-2]*y[i-1] - x[i-1]*y[i-2] for i in range(3))


def solve(rows):
    assert len(rows) == 14 and all(len(v) == 4 and v[-1] > 0 for v in rows)
    normals = [v[:3] for v in rows]
    for x, y in combinations(normals, 2):
        d = cross(x, y)
        if any(d):
            assert min(dot(d, z) for z in normals) < 0 < max(dot(d, z) for z in normals)
    faces = [[] for _ in rows]
    pts = set()
    for triple in combinations(range(14), 3):
        a, b, c = [normals[i] for i in triple]
        det = dot(a, cross(b, c))
        if not det:
            continue
        basis = (cross(b, c), cross(c, a), cross(a, b))
        p = tuple(Q(sum(rows[n][3]*v[k] for n, v in zip(triple, basis)), det) for k in range(3))
        if any(dot(a, p) > d for (*a, d) in rows):
            continue
        assert p not in pts  # simple vertex
        pts.add(p)
        for i in triple:
            faces[i].append(p)
    assert len(pts) == 24
    edges = set()
    volume6 = 0
    moment24 = [0]*3
    for a, face in zip(normals, faces, strict=True):
        # Identify oriented boundary edges by strict side tests inside the plane.
        assert len(face) >= 3
        z = min(face)
        count = 0
        for x, y in combinations(face, 2):
            v = cross(a, tuple(s-t for s, t in zip(y, x)))
            signs = [dot(v, p)-dot(v, x) for p in face if p != x and p != y]
            assert 0 not in signs
            if min(signs) < 0 < max(signs):
                continue
            if min(signs) < 0:
                x, y = y, x
            assert (x, y) not in edges
            edges.add((x, y))
            count += 1
            w = dot(z, cross(x, y))
            assert w >= 0 and (w == 0) == (z in (x, y))
            volume6 += w
            for k in range(3):
                moment24[k] += w*(x[k]+y[k]+z[k])
        assert count == len(face)
    assert len(edges) == 72 and all((y, x) in edges for x, y in edges)
    centre = [m/(4*volume6) for m in moment24]
    polar = []
    for *a, d in rows:
        gap = d-dot(a, centre)
        assert gap > 0
        polar.append(tuple(v/gap for v in a))
    assert all(dot(polar[0], y) < dot(polar[0], polar[0]) for y in polar[1:])
    parent = [0, 1, 2, 3, 4, 5, 0, 7, 8, 9, 10, 11, 12]
    ratios = [dot(x, polar[j])/dot(x, x) for x, j in zip(polar[1:], parent, strict=True)]
    assert min(ratios) > Q(1001, 1000)
    return ratios.index(min(ratios))+1, int(min(ratios)*10**8)


def table():
    tex = Path(__file__).with_name('certificates.tex').read_text(encoding='utf-8')
    result = {}
    for line in tex.splitlines():
        if re.match(r'^\d+&', line):
            row = list(map(int, line.rstrip('\\').split('&')))
            assert len(row) == 10
            for i in (0, 5):
                assert row[i] not in result
                result[row[i]] = row[i+1:i+5]
    assert sorted(result) == list(range(14))
    return [result[i] for i in range(14)]


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('enable assertions')
    data = table()
    print('14 facets, 24 vertices, 36 edges, only root 0 stable. Limiting child and ratio floor at 1e8', solve(data))
    for broken in [data[:-1], data[:-1]+[data[1]], [data[1],data[0],*data[2:]]]:
        try:
            solve(broken)
        except AssertionError:
            continue
        raise RuntimeError('accepted damaged table')
    print('Rejected truncated, repeated and relabelled inputs')
