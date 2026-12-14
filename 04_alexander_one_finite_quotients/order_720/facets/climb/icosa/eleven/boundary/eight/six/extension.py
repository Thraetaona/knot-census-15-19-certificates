"""Transfer of central extensions to Alt(6), via right cosets."""
from itertools import permutations, product
from collections import Counter

I = tuple(range(6))


def even(g):
    return sum(x > g[j] for i, x in enumerate(g)
               for j in range(i+1, 6)) % 2 == 0


def comp(x, y):
    return tuple(x[u] for u in y)


def pw(a, k):
    v = I
    for _ in range(k):
        v = comp(v, a)
    return v


G = [x for x in permutations(I) if even(x)]
assert len(G) == 360
pos = {x: i for i, x in enumerate(G)}
M = [[pos[comp(x, y)] for y in G] for x in G]
INV = [r.index(0) for r in M]


def sylow(p):
    if p == 2:
        r = (1, 2, 3, 0, 5, 4)
        s = (0, 3, 2, 1, 5, 4)
        # Q16 -> D8 with lift R^i S^j.
        coords = list(product(range(4), range(2)))

        def rule(i, j, u, v):
            w = i+(-1)**j*u
            return (w % 4, j ^ v), (w//4+j*v) % 2
    else:
        assert p == 3
        r = (1, 2, 0, 3, 4, 5)
        s = (0, 1, 2, 4, 5, 3)
        coords = list(product(range(3), repeat=2))

        def rule(i, j, u, v):
            return ((i+u) % 3, (j+v) % 3), i*v % 3
    el = [pos[comp(pw(r, i), pw(s, j))] for i, j in coords]
    assert len(set(el)) == len(coords) and el[0] == 0
    c = []
    for t, x in enumerate(coords):
        row = []
        for h, y in enumerate(coords):
            z, e = rule(*x, *y)
            assert el[coords.index(z)] == M[el[t]][el[h]]
            row.append(e)
        c.append(row)
    for i, j, k in product(range(len(el)), repeat=3):
        u = el.index(M[el[i]][el[j]])
        v = el.index(M[el[j]][el[k]])
        assert (c[i][j]+c[u][k]-c[i][v]-c[j][k]) % p == 0
    return el, c


def transfer(p, reverse=False):
    el, b = sylow(p)
    info, reps = {}, []
    for t in range(360)[::-1 if reverse else 1]:
        if t in info:
            continue
        for j, g in enumerate(el):
            info[M[g][t]] = len(reps), j
        reps.append(t)
    assert len(reps)*len(el) == len(info) == 360
    moves = [[info[M[t][g]] for t in reps] for g in range(360)]
    for row in moves:
        assert sorted(j for j, k in row) == list(range(len(reps)))
    table = [[sum(b[x][v[j][1]] for j, x in u) % p for v in moves]
             for u in moves]
    assert not any(table[0]) and not any(t[0] for t in table)
    return table


def center():
    a = transfer(2)
    b = transfer(3)
    return [[(3*i+4*j) % 6 for i, j in zip(x, y)]
            for x, y in zip(a, b)]


def solve(c, a, g):
    def mul(x, y):
        h, u = x
        j, v = y
        return M[h][j], (u+v+c[h][j]) % 6

    def inv(x):
        h, u = x
        j = INV[h]
        return j, (-u-c[h][j]) % 6
    z = [(g[0], 0)]
    for i, (h, s) in enumerate(a):
        x = g[h], 0
        if s < 0:
            x = inv(x)
        y = mul(x, mul(z[-1], inv(x)))
        assert y[0] == g[(i+1) % len(g)]
        z.append(y)
    assert z.pop() == z[0]
    lam = (0, 0)
    for h, s in a:
        x = z[h] if s > 0 else inv(z[h])
        lam = mul(x, mul(lam, inv(z[0]) if s > 0 else z[0]))
    return z, lam
