"""Permutation and induced modules on the twelve points."""
from functools import lru_cache
from f11 import M, P, ID

N = range(12)
V = [(j, 1) for j in range(11)]+[(1, 0)]


@lru_cache(None)
def chi(p):
    w = next(a for a in range(2, p) if pow(a, 10, p) == 1
             and pow(a, 5, p) != 1 and pow(a, 2, p) != 1)
    return {0: 0, **{pow(2, i, 11): pow(w, i, p) for i in range(10)}}


@lru_cache(None)
def image(g, d, p):
    f = P[ID[g]]
    if d == 11:
        return [(int(f[j] == i)-int(f[11] == i)) % p
                for i in range(11) for j in range(11)]
    assert d == 12
    a, b, c, e = g
    weights = []
    for x, y in V:
        t = (c*x+e*y) % 11 or (a*x+b*y) % 11
        weights.append(chi(p)[t])
    return [int(f[j] == i)*weights[j] for i in N for j in N]


def gram(d, p):
    if d == 11:
        return [1+int(i == j) for i in range(11) for j in range(11)]
    assert d == 12
    return [chi(p)[(i*y-j*x) % 11] for i, j in V for x, y in V]


