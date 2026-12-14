"""Exact permutations.  Multiplication by four images only."""
from functools import lru_cache
from itertools import product
from core import fundamental, quotient
import json


def compose(x, y):
    return tuple(x[i] for i in y)


def generate(a, b):
    todo = [tuple(range(11))]
    used = set(todo)
    for g in todo:
        for t in a, b:
            y = compose(g, t)
            if y not in used:
                todo.append(y)
                used.add(y)
    assert len(used) == 7920
    return sorted(used)


G = generate((0, 9, 2, 10, 6, 5, 4, 8, 7, 1, 3),
             (3, 4, 7, 2, 5, 8, 6, 0, 1, 9, 10))
ix = {x[:4]: i for i, x in enumerate(G)}
assert len(ix) == len(G)


class Row:
    __slots__ = ('x',)

    def __init__(self, x):
        self.x = x

    def __getitem__(self, i):
        y = G[i]
        x = self.x
        return ix[x[y[0]], x[y[1]], x[y[2]], x[y[3]]]


M = [Row(x) for x in G]
I = [ix[tuple(x.index(j) for j in range(4))] for x in G]
assert all(not M[i][t] for i, t in enumerate(I))


def conj(a, b):
    return M[M[a][b]][I[a]]


def classes():
    rest = set(range(1, len(G)))
    while rest:
        x = min(rest)
        O = [conj(g, x) for g in range(len(G))]
        H = [i for i, y in enumerate(O) if y == x]
        v = set(O)
        assert v <= rest and len(v)*len(H) == 7920
        rest -= v
        yield x, v, H


C = list(classes())
assert len(C) == 9
cost = [0]*5
CENT = {}
for x, orb, hs in C:
    size = len(orb)
    reps = sum(all(conj(h, u) >= u for h in hs) for u in orb)
    CENT[x] = hs
    for d in range(2, 5):
        cost[d] += reps*size**(d-2)
assert cost[2:] == [1100, 1292100, 1642275120]
# No nontrivial proper union of classes has subgroup order.
L = {1}
for _, v, _ in C:
    L |= {u+len(v) for u in L}
assert {x for x in L if not 7920 % x} == {1, 7920}


def inspect(t, y, target):
    n = len(y)
    assert len(t) == n and len(set(y)) > 1
    assert min(y) > 0 and max(y) < len(G)
    z = w = 0
    for i, (j, sign) in enumerate(t):
        h = y[j] if sign == 1 else I[y[j]]
        assert M[h][y[i]] == M[y[(i+1) % n]][h]
        z = M[h][z]
        w += sign
    a = y[0]
    for _ in range(abs(w)):
        z = M[z][I[a] if w > 0 else a]
    assert z == target and M[z][a] == M[a][z]
    for s in CENT[a]:
        if not s:
            continue
        for u in y[1:]:
            v = conj(s, u)
            if v != u:
                assert v > u
                break


def coset_action():
    gens = (9, 80, 153, 4769, 5513, 5959, 2870, 2844,
            1994, 2269, 6935, 2889, 89)
    h = [0]
    seen = {0}
    for g in h:
        for u in gens:
            t = M[u][g]
            if t not in seen:
                h.append(t)
                seen.add(t)
    assert len(h) == 660
    reps, idx = [], {}
    for g, row in enumerate(M):
        if g not in idx:
            for j in h:
                assert row[j] not in idx
                idx[row[j]] = len(reps)
            reps.append(g)
    assert len(reps) == 12 and len(idx) == 7920
    a = [tuple(idx[row[u]] for u in reps) for row in M]
    assert len(set(a)) == 7920
    assert all(sorted(v) == list(range(12)) for v in a)
    return a


A = {11: G, 12: coset_action()}


def bar_cocycle(h, steps, vec):
    from cochains import table, subgroup
    m = table(h, M)
    n = len(m)
    r = range(n)
    w = {}
    z = iter(vec)
    for a, b, c in product(r, r, steps):
        w[a, b, c] = next(z) if a and b else 0
    assert not list(z)
    for a, b in product(r, r):
        w[a, b, 0] = 0
    known = {0, *steps}
    for a in subgroup(steps, m):
        for b in steps:
            c = m[a][b]
            if c in known:
                continue
            known.add(c)
            for i, j in product(r, r):
                x = w[j, a, b]-w[m[i][j], a, b]
                y = w[i, m[j][a], b]+w[i, j, a]
                w[i, j, c] = (x+y) % n
    assert len(known) == n and len(w) == n**3
    for i, j, k in product(r, repeat=3):
        u = w[i, j, k]
        assert 0 <= u < n and (i*j*k or not u)
        for b in r:
            e = w[j, k, b]-w[m[i][j], k, b]
            f = w[i, m[j][k], b]-w[i, j, m[k][b]]
            assert (e+f+u) % n == 0
    return w


def detector():
    p, h, steps, bank = json.load(open('hom2.bank'))
    assert p == 2 and len(h) == 16 and len(bank) == 90
    assert h[0] == 0 and len(set(h)) == len(h)
    r, loc = quotient(range(7920), h, M)
    pos = {x: i for i, x in enumerate(h)}

    @lru_cache(750)
    def trans(g):
        return [(j, pos[x]) for i in r for j, x in [loc[M[i][g]]]]

    @lru_cache(None)
    def coc(i):
        assert 0 <= i < len(bank)
        return bar_cocycle(h, steps, bank[i])

    def probe(path, t, y, i):
        f = coc(i)
        s = 0
        for (a, b, c), k in fundamental(path, t, y, M, I).items():
            u, v, w = trans(a), trans(b), trans(c)
            for j, x in u:
                if x:
                    q, z = v[j]
                    s += k*f[x, z, w[q][1]]
        return s % len(h)
    return probe
