"""Explicit projective group and compulsory central lift."""
from itertools import product
from math import lcm

I = (1, 0, 0, 1)


def det(x):
    a, b, c, d = x
    return (a*d-b*c) % 7


def scale(x, s):
    return tuple(a*s % 7 for a in x)


def norm(x):
    return scale(x, pow(next(a for a in x if a), -1, 7))


def inv(x):
    a, b, c, d = x
    return scale((d, -b, -c, a), pow(det(x), -1, 7))


def mul(x, y):
    a, b, c, d = x
    i, j, k, l = y
    return ((a*i+b*k) % 7, (a*j+b*l) % 7,
            (c*i+d*k) % 7, (c*j+d*l) % 7)


def conjugate(x, y):
    return mul(mul(x, y), inv(x))


def image(x):
    a, b, c, d = x
    y = []
    for j in range(8):
        f, g = (a, c) if j == 7 else (a*j+b, c*j+d)
        y.append(f*pow(g, -1, 7) % 7 if g % 7 else 7)
    assert sorted(y) == list(range(8))
    return tuple(y)


def action():
    words = {image(x): norm(x) for x in product(range(7), repeat=4)
             if det(x)}
    assert len(words) == len(set(words.values())) == 336
    g = sorted(words)
    return g, [words[y] for y in g]


G, M = action()


def period(g):
    out = 1
    for u in range(8):
        j, k = G[g][u], 1
        while j != u:
            j = G[g][j]
            k += 1
        out = lcm(out, k)
    return out


def lift(arcs, perm):
    first = M[perm[0]]
    x = [first]
    for i, (h, s) in enumerate(arcs):
        g = M[perm[h]]
        x.append(conjugate(g if s == 1 else inv(g), x[-1]))
        assert norm(x[-1]) == M[perm[(i+1) % len(perm)]]
    assert x.pop() == first
    t = I
    for i, (h, s) in enumerate(arcs):
        j = (i+1) % len(perm)
        b, c = (x[i], x[j]) if s == 1 else (x[j], x[i])
        assert conjugate(x[h], b) == c
        t = mul(x[h] if s == 1 else inv(x[h]), t)
        t = mul(t, inv(first) if s == 1 else first)
    assert det(t) == 1
    return x, t


def standard(h):
    g = G[h]
    return [(int(g[j] == i)-int(g[7] == i)) % 521
            for i in range(7) for j in range(7)]
