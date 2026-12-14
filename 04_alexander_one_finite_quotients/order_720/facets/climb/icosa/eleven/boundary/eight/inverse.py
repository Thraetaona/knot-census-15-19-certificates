"""Permutation construction and recovery of projective scalars."""
from functools import lru_cache
from itertools import product

T = [1, 2, 4, 3, 6, 7, 5]
P = 337
I = tuple(range(9))
R = [i ^ 1 for i in range(8)]+[8]
S = [0]+[T[(T.index(i)+1) % 7] for i in range(1, 8)]+[8]
W = [8]+[T[-T.index(i)] for i in range(1, 8)]+[0]
F = (0,)+tuple(T[2*T.index(i) % 7] for i in range(1, 8))+(8,)


def compose(a, b):
    return tuple(a[j] for j in b)


def invert(u):
    return tuple(u.index(i) for i in I)


def elements():
    todo = [I]
    seen = {I}
    while todo:
        v = todo.pop()
        for u in (R, S, W):
            a = compose(v, u)
            if a not in seen:
                seen.add(a)
                todo.append(a)
    return sorted(seen)


G = elements()
ID = {g: i for i, g in enumerate(G)}
assert len(G) == 504
A = next(k for k in range(2, P) if pow(k, 7, P) == 1)


def log(i, j):
    assert i != j
    return 0 if 8 in (i, j) else T.index(i ^ j)


@lru_cache(None)
def exps(t):
    a = G[t]

    def pair(i, j):
        return log(i, j)-log(a[i], a[j])

    v = []
    for i in I:
        j, k = (i+1) % 9, (i+2) % 9
        u = 4*(pair(i, j)+pair(i, k)-pair(j, k)) % 7
        v.append(u)
    for i, j in product(I, repeat=2):
        if i != j:
            assert not (v[i]+v[j]-pair(i, j)) % 7
    return v


def image(t, d):
    g = G[t]
    if d == 8:
        return [(int(g[j] == i)-int(g[j] == 0)) % P
                for i in range(1, 9) for j in range(1, 9)]
    assert d == 9
    a = exps(t)
    return [int(g[j] == i)*pow(A, -a[j], P) for i in I for j in I]


def automorphism(h):
    z = invert(h)
    return [ID[compose(h, compose(a, z))] for a in G]


@lru_cache(None)
def conjugators():
    return [automorphism(g) for g in G]


@lru_cache(None)
def filters(t):
    x = min(a[t] for a in conjugators())
    return [a for a in conjugators() if a[t] == x]


def canonical(v):
    return min(tuple(c[x] for x in v) for c in filters(v[0]))


def closer(data):
    phi = automorphism(F)
    assert all(phi[phi[phi[i]]] == i for i in range(504))
    seen = set()
    for y in sorted(data):
        if y in seen:
            continue
        part = []
        a = y
        for _ in range(3):
            assert a not in seen and a in data
            seen.add(a)
            part.append(a)
            a = canonical(tuple(phi[x] for x in a))
        assert a == y
        assert any(data[v] for v in part)
        yield part
    assert len(seen) == len(data)
