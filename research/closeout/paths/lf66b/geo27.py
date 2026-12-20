"""geo27: rows and entries of the 6+6 a27 range (pivot 3, b3 in [-.02, 1.30], s in [0, .24] as one
band), our own code.  Re-typed by hand from the archive's TEXT (tmp/e27scale.py: the scale P(b);
tmp/a27lines.py: the common rows and the fourth-pole chords; tmp/a27support.py: the strip grid);
nothing is imported from the archive.  Interface as geo26 (common_rows, entries, scale, ...).
"""
from fractions import Fraction as F
from math import isqrt, ceil, floor
import numpy as np

G = 10 ** 6
B = list(range(-20, 261, 20)) + list(range(300, 1301, 40))
K = [1000, 1255]
T = [0, 120, 155, 170, 180, 186, 191, 195, 199, 203, 207, 211, 215, 219, 223, 227, 230, 232]
Y = [None, -100, 0, 100, 200, 300, 400, 450, 500, 550, 600, 650, 700, 780, 880, 1000, 1200, 1500, None]
S = [0, 240]
BETA = F('.36')
ZK = [0, 10, 20, 30, 40, 50, 65, 80, 100, 125, 155, 190, 215, 232]
TIE = 400                   # strips with left end >= .40 may assign pole 5 (no node is shared)
NEG, SUP = 'tmp/a27neg.json', 'tmp/a27support.json'
L = F(7, 5); DD = 10 ** 16; U = 10 ** 6


def m_of_k(k):
    return 35000000 + 85000 * (k - 1000)


def roots(x):
    z = isqrt(x.numerator * DD * DD // x.denominator)
    return F(z, DD), F(z + 1, DD)


def cap_interval():                     # enclosure of C = 2(1+L^2)/(sqrt(1+L^2)+L)
    a = 1 + L * L; v, w = roots(a)
    return 2 * a / (w + L), 2 * a / (v + L)


_ex = {}


def exact(b):
    """enclosure of H = g / cos^3(theta/3), theta = arccot b; also z = cos(theta/3) in [v, w]."""
    if b in _ex:
        return _ex[b]
    g, Gu = roots(1 + b * b)
    x = min(b / g, b / Gu); y = max(b / g, b / Gu)

    def inv(q):                          # bisection for 4z^3 - 3z = q on [1/2, 1] (integers, scale DD)
        m, n = DD // 2, DD
        while m + 1 < n:
            z = (m + n) // 2
            if q.denominator * z * (4 * z * z - 3 * DD * DD) <= q.numerator * DD ** 3:
                m = z
            else:
                n = z
        return m, n
    v, w = F(inv(x)[0], DD), F(inv(y)[1], DD)
    assert v >= F(1, 2) and w <= 1 and 4 * v ** 3 - 3 * v <= x <= y <= 4 * w ** 3 - 3 * w
    _ex[b] = (g / w ** 3, Gu / v ** 3, v, w)
    return _ex[b]


def target(i):
    """enclosure (lo, hi) of H_*(b): C(1+b^2)/(1+Lb) for b <= .74, else g/z^3."""
    b = F(i, 1000)
    if i <= 740:
        C, E = cap_interval(); a = (1 + b * b) / (1 + L * b)
        return a * C, a * E
    return exact(b)[:2]


def scale(i):
    lo, hi = target(i)
    m = lo * U // 1
    assert m + 1 > hi * U
    return int(m) - 1000


def down(z):
    return F(isqrt((z.numerator << 96) // z.denominator), 1 << 48)


def up(z):
    return down(z) + F(1, 1 << 48)


_four = {}


def fourth(s, t):
    if (s, t) in _four:
        return _four[s, t]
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
            z = ceil(F(B[i + 1] - B[i], 1000) * abs(h[i + 1] - h[i]) / 4)
            Lc[i] = max(Lc[i], z); Lc[i + 1] = max(Lc[i + 1], z)
        for i, b in enumerate(B):
            H[b, j] = h[i] - Lc[i] - 3
    _four[s, t] = H
    return H


third = fourth                       # the chord rows of the pole after the pivot (here pole 4)


def common_rows(s, t, b, k):
    A = [(1990000, 700000), (1890000, 1310000), (k * scale(b) // 1000, b * 1000), (2040000, -100000)]
    h = fourth(s, t)
    for i, j in zip(ZK, ZK[1:]):
        u = h[b, i]; v = h[b, j]
        A.append((k * (u * j - v * i) // (1000 * (j - i)), 100 * (v - u) // (j - i)))
    return A


def chord(z, u):
    a = z[:, :-1]; b = z[:, 1:]
    l = np.array(u[:-1], dtype=np.int64); r = np.array(u[1:], dtype=np.int64)
    return np.stack([(a * r - b * l) // (r - l), 100 * (b - a) // (r - l)], axis=-1)


def entries(z, t, b0, k):
    """z: the stored heights of one b-node, shape (18 strips, 20): pole 5 at t = 0, 2.32; pole 6 at T."""
    z = np.asarray(z, dtype=np.int64)
    assert z.shape == (len(Y) - 1, 20)
    u = chord(z[:, 2:], T)
    r = chord(z[:, :2], [0, T[-1]])
    H = ceil(scale(b0) / down(1 - F(t, 1000) ** 2))
    for u0 in [np.minimum(z[:, 2], H), H + 0 * z[:, 2]]:
        u = np.concatenate([u, chord(np.stack([u0, z[:, 3]], axis=1), [0, T[1]])], axis=1)
    out = np.stack([np.array([1990000, 700000]) + 0 * u, r + 0 * u, u], axis=2).reshape(-1, 3, 2)
    out[:, :, 0] = out[:, :, 0] * k // 1000
    return out


def ids():
    return np.array([(i, y if y is not None else -1000, j) for i, y in enumerate(Y[:-1]) for j in range(19)],
                    dtype=np.int64)
