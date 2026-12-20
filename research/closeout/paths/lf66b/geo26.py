"""geo26: rows and entries of the 6+6 a26 range (pivot 2, 1 <= b2 <= 1.4), our own code.

A parametrised copy of ../lfread/proto66.py (which is left unchanged).  The a26 range differs from
a24 only in (re-typed from the archive's TEXT, tmp/a25grid.py [see README] and tmp/a26lines.py):
  * the fourth-cotangent grid X (26 nodes, -.55 .. .80) and the b-nodes B = 1.00 .. 1.40 (step .05);
  * the two reference chords of pole 6 run from (0, u0) to (1.20, 1.08) (constant 1.08 instead of
    the stored pole-6 ordinate at t = 1.20);
  * the fifth-pole tie node is y = .645 (instead of .52)   [used by rec26.py];
  * the tables/tails/records are tmp/a25z<s>.npz, tmp/a25tailcert.json, tmp/a26neg<s>.json.
Everything else (scale, third(), common rows, chords) is the same formula as proto66.
"""
from fractions import Fraction as F
from math import isqrt, ceil, floor
import numpy as np

G = 10 ** 6
X = [-550, -520, -490, -450, -405, -360, -315, -270, -225, -180, -140, -100, -60, -20, 20, 60, 100, 145,
     190, 240, 300, 380, 480, 585, 690, 800]
Y = [0, 90, 170, 240, 305, 360, 400, 430, 460, 490, 520, 545, *range(570, 851, 25), 890, 930, 985, 1050, 1125, 1200]
T = [0, 120, 155, 170, 180, 186, 191, 195, 199, 203, 207, 211, 215, 219, 223, 227, 230, 232]
S = [0, 50, 80, 105, 125, 145, 160, 175, 190, 200, 210, 220, 230, 240]
B = list(range(1000, 1401, 50))
K = [1000, 1018, 1255]
BETA = F('.36')
ZK = [0, 10, 20, 30, 40, 50, 65, 80, 100, 125, 155, 190, 215, 232]
TIE = 645
REF = 1080000
NEG, TAB, TAIL, POS = 'tmp/a26neg{}.json', 'tmp/a25z{}.npz', 'tmp/a25tailcert.json', 'tmp/a26pos.json'


def scale(b):
    d = 10 ** 6 + b * b
    return 2 * d * 10 ** 9 // (isqrt(d * 10 ** 12) + b * 10 ** 6 + 1) - 1876


def down(z):
    return F(isqrt((z.numerator << 96) // z.denominator), 1 << 48)


def up(z):
    return down(z) + F(1, 1 << 48)


_third = {}


def third(s, t):
    if (s, t) in _third:
        return _third[s, t]
    a = F(s, 1000); d = F(t, 1000)
    c = up(1 - a * a); e = 1 + BETA * BETA * d * d
    H = {}
    for j in ZK:
        r = F(j, 100); h = []
        for i in B:
            b = F(i, 1000); g = up(1 + b * b)
            v = 2 * F(scale(i), G) + (b + BETA * a * a) * r
            p = (v * v - g * g * e * r * r) / (c * v + g * up(v * v - (g * g - c * c) * e * r * r))
            h.append(floor(G * p) - 2)
        Lc = [0] * len(B)
        for i in range(len(B) - 1):
            diff = up(1 + F(B[i + 1], 1000) ** 2) - down(1 + F(B[i], 1000) ** 2)
            z = ceil(diff * abs(h[i + 1] - h[i]) / 4)
            Lc[i] = max(Lc[i], z); Lc[i + 1] = max(Lc[i + 1], z)
        for i, b in enumerate(B):
            H[b, j] = h[i] - Lc[i] - 3
    _third[s, t] = H
    return H


def common_rows(s, t, b, k):
    A = [(1990000, 700000), (k * scale(b) // 1000, b * 1000), (2040000, -100000)]
    h = third(s, t)
    for i, j in zip(ZK, ZK[1:]):
        u = h[b, i]; v = h[b, j]
        A.append((k * (u * j - v * i) // (1000 * (j - i)), 100 * (v - u) // (j - i)))
    return A


def chord(z, u):
    a = z[:, :-1]; b = z[:, 1:]
    l = np.array(u[:-1], dtype=np.int64); r = np.array(u[1:], dtype=np.int64)
    return np.stack([(a * r - b * l) // (r - l), 100 * (b - a) // (r - l)], axis=-1)


def entries(z, t, b0, tails, k, ref=REF):
    p = z[:, :, 2:].reshape(-1, 22).astype(np.int64)
    for row in tails:
        tmp = z[:, 0, 2:].astype(np.int64).copy()
        tmp[:, 2:] = np.array(row, dtype=np.int64)
        p = np.vstack([p, tmp])
    u = chord(p[:, 4:], T)
    v = chord(p[:, :2], [0, T[-1]])
    r = chord(p[:, 2:4], [0, T[-1]])
    H = ceil(scale(b0) / down(1 - F(t, 1000) ** 2))
    for u0 in [np.minimum(p[:, 4], H), H + 0 * p[:, 4]]:
        second = p[:, 5] if ref is None else ref + 0 * u0
        u = np.concatenate([u, chord(np.stack([u0, second], axis=1), [0, T[1]])], axis=1)
    out = np.stack([v + 0 * u, r + 0 * u, u], axis=2).reshape(-1, 3, 2)
    out[:, :, 0] = out[:, :, 0] * k // 1000
    return out
