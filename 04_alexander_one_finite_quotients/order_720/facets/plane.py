"""Projective semilinear permutations on ten points."""
from itertools import product
from functools import lru_cache
from collections import Counter

I = tuple(range(10))
E = range(9)


def add(x, y):
    return (x+y) % 3+3*((x//3+y//3) % 3)


def mul(x, y):
    a, b = x % 3, x//3
    c, d = y % 3, y//3
    return (a*c-b*d) % 3+3*((a*d+b*c) % 3)


def cube(x):
    return mul(mul(x, x), x)


def inv(x):
    return next(y for y in E if mul(x, y) == 1)


def divide(x, y):
    assert x or y
    return mul(x, inv(y)) if y else 9


def det(a, b, c, d):
    return add(mul(a, d), mul(2, mul(b, c)))


def act(m, e):
    a, b, c, d = m
    x = [cube(i) if e else i for i in E]
    return tuple(divide(add(mul(a, i), b), add(mul(c, i), d))
                 for i in x)+(divide(a, c),)


def prod(a, b):
    return tuple(a[i] for i in b)


def inverse(a):
    return tuple(a.index(j) for j in I)


@lru_cache(None)
def group():
    data = {}
    sq = {mul(x, x) for x in E}
    for m in product(E, repeat=4):
        t = det(*m)
        if not t or next(x for x in m if x) != 1:
            continue
        for e in range(2):
            g = act(m, e)
            assert g not in data
            data[g] = (int(t not in sq)+2*e, m)
    assert len(data) == 1440
    return data


@lru_cache(None)
def side(j):
    return sorted(x for x, (a, m) in group().items() if a in (0, j))


def classes(j):
    points = group()
    G = side(j)
    todo = {g for g in G if points[g][0]}
    assert len(todo) == 360
    cls = []
    while todo:
        a = min(todo)
        orbit = {prod(prod(g, a), inverse(g)) for g in G}
        assert orbit <= todo
        v = a
        o = 1
        while v != I:
            v = prod(v, a)
            o += 1
        cls.append((G.index(a), len(orbit), o))
        todo -= orbit
    return cls


if __name__ == '__main__':
    for j in (1, 2, 3):
        print(j, classes(j))
