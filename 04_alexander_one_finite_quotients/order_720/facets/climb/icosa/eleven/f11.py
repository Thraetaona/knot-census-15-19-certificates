"""SL(2,11), projective indices and symmetric powers."""
from itertools import product
from functools import lru_cache
from math import comb

one = 1, 0, 0, 1


def mul(g, h):
    a, b, c, d = g
    r, s, t, u = h
    return ((a*r+b*t) % 11, (a*s+b*u) % 11,
            (c*r+d*t) % 11, (c*s+d*u) % 11)


def opp(g):
    return tuple(-u % 11 for u in g)


def back(g):
    a, b, c, d = g
    return d, -b % 11, -c % 11, a


def point(x, y):
    return x*pow(y, -1, 11) % 11 if y % 11 else 11


def move(g):
    a, b, c, d = g
    return tuple(point(a*i+b, c*i+d) for i in range(11))+(point(a, c),)


M = sorted((move(g), g) for g in product(range(11), repeat=4)
           if (g[0]*g[3]-g[1]*g[2]) % 11 == 1)
assert len(M) == 1320
P = [p for p, g in M[::2]]
G = [g for p, g in M[::2]]
assert all((p, opp(g)) == t for (p, g), t in zip(M[::2], M[1::2]))
assert P[0] == tuple(range(12)) and G[0] == one
INDEX = {p: i for i, p in enumerate(P)}
assert len(INDEX) == 660
ID = {g: i//2 for i, (_, g) in enumerate(M)}


def times(a, b):
    return ID[mul(G[a], G[b])]


def inv(a):
    return ID[back(G[a])]


def power(a, m):
    y = 0
    for _ in range(m):
        y = times(y, a)
    return y


@lru_cache(None)
def order(a):
    return next(j for j in range(1, 13) if not power(a, j))


def lift(arcs, y):
    v = [G[y[0]]]
    w = 0
    for i, (j, s) in enumerate(arcs):
        assert ID[v[i]] == y[i]
        h = G[y[j]] if s == 1 else back(G[y[j]])
        v.append(mul(mul(h, v[i]), back(h)))
        w += s
    assert v.pop() == v[0]
    z = one
    for j, s in arcs:
        z = mul(v[j] if s == 1 else back(v[j]), z)
    t = back(v[0]) if w > 0 else v[0]
    for _ in range(abs(w)):
        z = mul(z, t)
    assert mul(z, v[0]) == mul(v[0], z)
    return v, z


@lru_cache(None)
def image(g, d, p=11):
    assert p == 11 and 2 <= d <= 11
    # Column j gives (aX+cY)^(r-j) (bX+dY)^j.
    a, b, c, e = g
    r = d-1
    z = [0]*(d*d)
    for j in range(d):
        for k in range(r-j+1):
            x = comb(r-j, k)*a**(r-j-k)*c**k
            for h in range(j+1):
                y = comb(j, h)*b**(j-h)*e**h
                i = (h+k)*d+j
                z[i] = (z[i]+x*y) % p
    return z


def gram(d, p=11):
    r = d-1
    return [(-1)**i*pow(comb(r, i), -1, p) % p if i+j == r
            else 0 for i, j in product(range(d), repeat=2)]


