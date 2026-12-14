"""A normalized bar 3-cycle from a zero longitude coloring."""
from collections import defaultdict, Counter
from functools import lru_cache
from itertools import permutations, product


def word(pd):
    edges = defaultdict(list)
    for j, row in enumerate(pd):
        for k, x in enumerate(row):
            edges[x].append(4*j+k)
    nb = {}
    for x, y in edges.values():
        nb[x], nb[y] = y, x
    path = []
    x = 0
    while x not in path:
        path.append(x)
        x = nb[x ^ 2]
    assert not x and len(path) == 2*len(pd)
    under = [u for u in path if u % 2 == 0]
    order = {u//4: j for j, u in enumerate(under)}
    tags = [(x % 2, order[x//4]) for x in path]
    signed = [0]*len(pd)
    j = 0
    for x, (over, i) in zip(path, tags):
        if over:
            s = 1 if (x-under[i]) % 4 == 3 else -1
            signed[i] = s*(1+j % len(pd))
        else:
            j += 1
    return tags, signed


def comp(x, y):
    return tuple(x[j] for j in y)


def group(k):
    if k == 's5':
        return list(permutations(range(5)))
    if k == 'a6':
        def good(u):
            n = sum(x > y for j, x in enumerate(u) for y in u[j+1:])
            return n % 2 == 0
        return [u for u in permutations(range(6)) if good(u)]
    assert k in ('g7', 'g11')
    p = 7 if k == 'g7' else 11
    g = set()
    for a, b, c, d in product(range(p), repeat=4):
        r = (a*d-b*c) % p
        if not r or (p == 11 and r != 1):
            continue
        z = []
        for j in range(p+1):
            u, v = (a, c) if j == p else (a*j+b, c*j+d)
            z.append(p if v % p == 0 else u*pow(v, -1, p) % p)
        g.add(tuple(z))
    return sorted(g)


@lru_cache(None)
def tables(k):
    g = group(k)
    idx = {u: i for i, u in enumerate(g)}
    m = [[idx[comp(x, y)] for y in g] for x in g]
    inv = [v.index(0) for v in m]
    return m, inv


def boundary(chain, m):
    d = Counter()
    for (a, b, c), n in chain.items():
        d[b, c] += n
        d[m[a][b], c] -= n
        d[a, m[b][c]] += n
        d[a, b] -= n
    return {u: z for u, z in d.items() if all(u) and z}


def fundamental(tags, t, v, m, inv):
    z = Counter()

    def conj(h, x):
        return m[m[h][x]][inv[h]]

    def square(a, b, x, n):
        y = conj(b, x)
        u = conj(a, y)
        z[a, b, x] += n
        z[a, y, b] -= n
        z[u, a, b] += n

    n = len(t)
    assert len(tags) == 2*n and len(v) == n
    r = 0
    seen = {}
    for over, i in tags:
        a = t[i]
        x, y = v[i], v[(i+1) % n]
        h = v[abs(a)-1]
        if a < 0:
            x, y = y, x
        assert conj(h, x) == y
        # At a positive crossing the right-hand region is
        # rh -> r under, and r -> ry over.
        step = y if over else h
        down = over == (a < 0)
        if down:
            r = m[r][inv[step]]
        assert seen.setdefault(i, r) == r, (i, r, seen[i])
        if not down:
            r = m[r][step]
        if not over:
            s = 1 if a > 0 else -1
            z[seen[i], h, x] += s
            z[seen[i], y, h] -= s
    assert r == 0 and len(seen) == n
    mu = v[0]
    u = w = 0
    for i, a in enumerate(t):
        h = v[abs(a)-1]
        if a < 0:
            square(h, inv[h], v[i], 1)
            h = inv[h]
        square(h, u, mu, -1)
        u = m[h][u]
        w += 1 if a > 0 else -1
    b = 0
    if w > 0:
        for _ in range(w):
            square(mu, b, mu, 1)
            b = m[mu][b]
    else:
        for _ in range(-w):
            b = m[inv[mu]][b]
            square(mu, b, mu, -1)
    assert u == b
    c = {t: n for t, n in z.items() if all(t) and n}
    assert not boundary(c, m)
    return c


def subgroup(gens, m):
    q = [0]
    seen = {0}
    for i in q:
        for a in gens:
            y = m[i][a]
            if y not in seen:
                seen.add(y)
                q.append(y)
    return q


def cyclic(G, m, inv):
    seen = set()
    for g in G:
        if g in seen or not g:
            continue
        X = subgroup([g], m)
        if len(X) not in (2, 3, 4, 5, 7, 8, 9, 11):
            continue
        yield X
        for u in G:
            for x in X[1:]:
                if len(subgroup([x], m)) == len(X):
                    seen.add(m[m[u][x]][inv[u]])


def quotient(G, H, m):
    rep = []
    pos = {}
    for g in G:
        if g in pos:
            continue
        j = len(rep)
        for h in H:
            assert m[h][g] not in pos
            pos[m[h][g]] = j, h
        rep.append(g)
    assert len(pos) == len(G)
    return rep, pos


def test(G, H, a, b, p, chain, m):
    r, loc = quotient(G, H, m)
    d = {g: [loc[m[v][g]] for v in r]
         for g in {v for t in chain for v in t}}
    val = 0
    for (g, h, k), n in chain.items():
        s = 0
        for j, x in d[g]:
            t, y = d[h][j]
            _, u = d[k][t]
            s += a[x]*((b[y]+b[u])//p)
        val += n*s
    return val % p
