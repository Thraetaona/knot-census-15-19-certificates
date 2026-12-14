"""Two representations of SL(2,F8), including the induced one."""
from itertools import product
from functools import lru_cache


def mul(a, b):
    y = 0
    while b:
        if b & 1:
            y ^= a
        b //= 2
        a <<= 1
        if a >= 8:
            a ^= 11
    return y


def coord(x):
    return (1, 0) if x == 8 else (x, 1)


def matrix(g):
    a, b, c, d = g
    move = []
    scale = []
    for i in range(9):
        x, y = coord(i)
        r = mul(a, x) ^ mul(b, y)
        s = mul(c, x) ^ mul(d, y)
        assert r or s
        if s:
            r = next(j for j in range(8) if mul(j, s) == r)
            move.append(r)
            scale.append(s)
        else:
            move.append(8)
            scale.append(r)
    return tuple(move), tuple(scale)


G = sorted(matrix((a, b, c, d))
           for a, b, c, d in product(range(8), repeat=4)
           if mul(a, d) ^ mul(b, c) == 1)
ID = tuple(range(9))
P = [u for u, v in G]
assert len(set(P)) == len(G) == 504 and P[0] == ID
INDEX = {x: i for i, x in enumerate(P)}


def times(a, b):
    return INDEX[tuple(P[a][i] for i in P[b])]


def inv(a):
    return INDEX[tuple(P[a].index(i) for i in ID)]


def power(a, m):
    y = 0
    for _ in range(m):
        y = times(y, a)
    return y


def order(a):
    return next(j for j in range(1, 10) if not power(a, j))


@lru_cache(None)
def character(p):
    w = next(j for j in range(2, p) if pow(j, 7, p) == 1)
    a = {0: 0}
    x = 1
    for i in range(7):
        a[x] = pow(w, i, p)
        x = mul(x, 2)
    assert len(a) == 8
    for i, j in product(a, repeat=2):
        assert a[i]*a[j] % p == a[mul(i, j)]
    return a


@lru_cache(None)
def image(g, d, p):
    y, c = G[g]
    if d == 8:
        return [(int(y[j] == i)-int(y[8] == i)) % p
                for i in range(8) for j in range(8)]
    assert d == 9
    chi = character(p)
    return [int(y[j] == i)*chi[c[j]] for i in ID for j in ID]


def gram(d, p):
    if d == 8:
        return [1+int(i == j) for i, j in product(range(8), repeat=2)]
    assert d == 9
    chi = character(p)
    out = []
    for i, j in product(ID, repeat=2):
        a, b = coord(i)
        c, e = coord(j)
        out.append(chi[mul(a, e) ^ mul(b, c)])
    return out


