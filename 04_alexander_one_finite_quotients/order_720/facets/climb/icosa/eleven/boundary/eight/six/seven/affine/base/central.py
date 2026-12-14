"""Identify PGL(2,5) with S5 by the five Klein groups."""
from itertools import permutations, product
from math import lcm

G = list(permutations(range(5)))
I = (1, 0, 0, 1)


def det(x):
    a, b, c, d = x
    return (a*d-b*c) % 5


def scale(x, s):
    return tuple(a*s % 5 for a in x)


def norm(x):
    return scale(x, pow(next(a for a in x if a), -1, 5))


def inv(x):
    a, b, c, d = x
    return scale((d, -b, -c, a), pow(det(x), -1, 5))


def mul(x, y):
    a, b, c, d = x
    i, j, k, l = y
    return ((a*i+b*k) % 5, (a*j+b*l) % 5,
            (c*i+d*k) % 5, (c*j+d*l) % 5)


def conjugate(x, y):
    return mul(mul(x, y), inv(x))


def action():
    a = sorted({norm(x) for x in product(range(5), repeat=4)
                if det(x)})
    assert len(a) == 120
    small = [x for x in a if det(x) in [1, 4]]
    assert len(small) == 60
    klein = set()
    for x in small:
        if x == I or norm(mul(x, x)) != I:
            continue
        centralizer = tuple(y for y in small
                            if norm(conjugate(x, y)) == y)
        assert len(centralizer) == 4
        klein.add(centralizer)
    sets = sorted(klein)
    assert len(sets) == 5

    def tr(x, s):
        image = tuple(sorted(norm(conjugate(x, u)) for u in s))
        return sets.index(image)

    words = {tuple(tr(x, s) for s in sets): x for x in a}
    assert len(words) == 120
    return [words[g] for g in G]


M = action()


def period(g):
    out = 1
    for u in range(5):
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
    return t


def standard(h):
    g = G[h]
    return [(int(g[j] == i)-int(g[4] == i)) % 257
            for i in range(4) for j in range(4)]
