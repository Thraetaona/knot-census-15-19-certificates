"""A double cover by lifting adjacent transpositions."""
from core import group, tables, subgroup, fundamental, word, comp
from functools import lru_cache
from cochains import detect
import json
import sys


def flip(x, j):
    # Right multiplication by 2(e_j-e_{j+1}) in Cl(n,F7).
    ans = [0]*len(x)
    for i, a in enumerate(x):
        if not a:
            continue
        for z, s in [(j, 2), (j+1, -2)]:
            k = i ^ (1 << z)
            if (i >> (z+1)).bit_count() % 2:
                s = -s
            ans[k] = (ans[k]+s*a) % 7
    return tuple(ans)


@lru_cache(None)
def cover(k):
    perms = group(k)
    n = len(perms[0])
    start = (1,)+(0,)*((1 << n)-1)
    I = tuple(range(n))
    q = [I]
    val = {I: start}
    paths = {I: ()}
    edges = {}
    for g in q:
        for j in range(n-1):
            t = list(I)
            t[j], t[j+1] = t[j+1], t[j]
            h = comp(g, t)
            v = flip(val[g], j)
            if h not in val:
                val[h] = v
                paths[h] = paths[g]+(j,)
                q.append(h)
            b = int(v != val[h])
            if b:
                assert v == tuple(-u % 7 for u in val[h])
            edges[g, j] = h, b
    idx = {u: i for i, u in enumerate(perms)}
    assert perms[0] == I
    m, inv = tables(k)
    d = 2*len(perms)
    a = [[0]*d for _ in range(d)]
    for i, x in enumerate(perms):
        for j, y in enumerate(perms):
            z = x
            s = 0
            for r in paths[y]:
                z, e = edges[z, r]
                s ^= e
            assert idx[z] == m[i][j]
            u = 2*idx[z]+s
            a[2*i][2*j] = a[2*i+1][2*j+1] = u
            a[2*i+1][2*j] = a[2*i][2*j+1] = u ^ 1
    return a, [row.index(0) for row in a]


def lift(m, inv, v, t):
    x = [2*v[0]]
    for i, s in enumerate(t):
        assert x[i]//2 == v[i]
        u = 2*v[abs(s)-1]
        h = u if s > 0 else inv[u]
        x.append(m[m[h][x[i]]][inv[h]])
    assert x.pop() == x[0]
    return x


if __name__ == '__main__':
    data = json.load(open('../out/pd.json'))
    for j, (k, name, v) in enumerate(json.load(open(sys.argv[1]))):
        if k == 'g7':
            continue
        m, inv = cover(k)
        path, t = word(data[name])
        g = lift(m, inv, v, t)
        z = fundamental(path, t, g, m, inv)
        G = subgroup(g, m)
        u, r = detect(G, m, z, 2)
        print(j, k, name, len(G), u, flush=True)
