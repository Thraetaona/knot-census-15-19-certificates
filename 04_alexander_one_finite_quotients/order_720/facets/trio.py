"""Signed order-three extension and transfer from a Heisenberg group."""
from measure import model, tests, B
from plane import act, side, group
from core import word, quotient, fundamental
from eval3 import Action, verify, small_table
from collections import Counter
from itertools import product
from hashlib import sha256
from pathlib import Path
import sys
import json


def extend(j):
    m, _ = model(j)
    G = side(j)
    sign = [1 if j == 3 or not group()[a][0] else -1 for a in G]
    H = {G.index(act((1, i, 0, 1), 0)): (i % 3, i//3)
         for i in range(9)}
    u, loc = quotient(range(720), H, m)
    assert len(u) == 80 and all(sign[x] == 1 for x in H)
    t = []
    for g in range(720):
        a = []
        for r in u:
            i, y = loc[m[r][g]]
            assert sign[u[i]] == sign[r]*sign[g]
            a.append((i, *H[y]))
        t.append(a)

    def value(x, y):
        return sum(sign[r]*(a*y[i][2]-b*y[i][1])
                   for r, (i, a, b) in zip(u, x)) % 3

    f = [[value(x, y) for y in t] for x in t]
    assert all(not f[0][i] and not f[i][0] for i in range(720))
    x, y = list(H)[1], list(H)[3]
    assert f[x][y] != f[y][x]
    out = [[0]*2160 for i in range(2160)]
    for i in range(720):
        for k in range(720):
            a = m[i][k]*3
            for h in range(3):
                p = out[3*i+h]
                for r in range(3):
                    p[3*k+r] = a+(h+sign[i]*r+f[i][k]) % 3
    iv = [v.index(0) for v in out]
    assert all(out[i][v] == 0 for v, i in enumerate(iv))
    return f, out, iv, 3*x, 3*y


def heis(m, x, y):
    def powers(z):
        assert m[m[z][z]][z] == 0
        return [0, z, m[z][z]]
    X = powers(x)
    Y = powers(y)
    Z = powers(m[m[m[x][y]][X[2]]][Y[2]])
    assert set(Z) == {0, 1, 2}
    H = {}
    for u, v, w in product(range(3), repeat=3):
        H[m[m[Y[v]][X[u]]][Z[w]]] = u, v, w
    assert len(H) == 27
    for g, (a, b, c) in H.items():
        for h, (u, v, w) in H.items():
            val = (a+u) % 3, (b+v) % 3, (c+w+a*v) % 3
            assert H[m[g][h]] == val
    return H


def f(u, v, w):
    a, _, c = u
    x, y, _ = v
    _, t, _ = w
    return (c*x+a*x*y-a*a*y)*t % 3


def solve(t, v, j, factor):
    n = len(t)
    sig = 1 if j == 3 else -1
    A = [[1]+[0]*n]
    for i, s in enumerate(t):
        h = abs(s)-1
        x, y = i, (i+1) % n
        if s < 0:
            x, y = y, x
        r = [0]*(n+1)
        r[y] += 1
        r[x] -= sig
        r[h] -= 1-sig
        r[n] = factor[v[h]][v[x]]-factor[v[y]][v[h]]
        A.append([a % 3 for a in r])
    piv = []
    for k in range(n):
        b = len(piv)
        z = next((i for i in range(b, n+1) if A[i][k]), None)
        if z is None:
            continue
        piv.append(k)
        A[z], A[b] = A[b], A[z]
        if A[b][k] == 2:
            A[b] = [-a % 3 for a in A[b]]
        for i, r in enumerate(A):
            if i == b or not r[k]:
                continue
            A[i] = [(a-r[k]*h) % 3 for a, h in zip(r, A[b])]
    if any(any(u) for u in A[len(piv):]):
        return None
    out = [3*a for a in v]
    for i, col in enumerate(piv):
        out[col] += A[i][-1]
    return out, len(piv) == n


class Probe(Action):
    def __init__(self, j):
        self.j = j
        self.tag = 'triple'
        self.factor, self.m, self.back, x, y = extend(j)
        H = heis(self.m, x, y)
        h = list(H)
        a = [9*f(H[u], H[v], H[w])
             for u, v, w in product(h, repeat=3)]
        verify(small_table(h, self.m), a)
        self.n = len(h)
        self.coc = a
        G = list(range(2160))
        r, pos = quotient(G, h, self.m)
        idx = {v: i for i, v in enumerate(h)}
        self.rows, self.cols, self.last = {}, {}, {}
        for g in G:
            v = [pos[self.m[s][g]] for s in r]
            self.rows[g] = [(i, 27*27*idx[x]) for i, x in v if x]
            self.cols[g] = [(i, 27*idx[x]) for i, x in v]
            self.last[g] = [idx[x] for _, x in v]

    def read(self, path, t, v, control=False):
        if not control:
            y, unique = solve(t, v, self.j, self.factor)
            assert unique
        elif len(set(v)) == 1:
            y = [3*a for a in v]
        else:
            n = len(t)//2
            assert v == v[:n]+v[:1]+v[n-1:0:-1]
            s = [(1 if w > 0 else -1)*((abs(w)-1) % n+1)
                 for w in t[:n]]
            out = solve(s, v[:n], self.j, self.factor)
            if out is None:
                return -1, -1
            a, unique = out
            y = a+a[:1]+a[:0:-1]
        g, w = 0, 0
        for i, s in enumerate(t):
            h = y[abs(s)-1]
            h = h if s > 0 else self.back[h]
            assert self.m[h][y[i]] == self.m[y[(i+1) % len(t)]][h]
            g = self.m[h][g]
            w += 1 if s > 0 else -1
        for _ in range(abs(w)):
            g = self.m[g][y[0] if w < 0 else self.back[y[0]]]
        assert g < 3
        if g:
            assert self.j == 3
            return g, 0
        r = self.evaluate(path, t, y)
        assert r % 9 == 0
        return 0, r//9


def scan(j, cal):
    probe = Probe(j)
    if cal:
        h = sha256()
        c = Counter()
        for k, path, t, v in tests(j):
            val = probe.read(path, t, v, True)
            assert val in [(0, 0), (-1, -1)]
            c[val] += 1
            h.update((json.dumps([k, v, val])+'\n').encode())
        print('CONTROL', j, c, h.hexdigest(), flush=True)
        return
    folder = B/'eight/six/seven/affine/base/kit'
    rows = json.load(open(folder/'unknown_census_11383.json'))
    data = {s[0]: s[-1] for s in rows['rows']}
    c = Counter()
    with open('trio%d' % j, 'x') as out:
        for k, v in json.load(open('pool%d' % j)):
            path, t = word(data[k])
            r = probe.read(path, t, v)
            assert min(r) >= 0
            c[r] += 1
            print(json.dumps([k, v, *r]), file=out)
    print('TRIAD', j, c, flush=True)


if __name__ == '__main__':
    for s in sys.argv[2:]:
        scan(int(s), int(sys.argv[1]))
