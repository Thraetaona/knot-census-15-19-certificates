"""A central extension of A6 by its Sylow exterior product."""
from pathlib import Path
from itertools import product
from functools import lru_cache
from hashlib import sha256
import json
import sys
import os

HERE = Path(__file__).resolve().parent
B = HERE/'boundary'
if not B.is_dir():
    B = HERE.parent/'icosa/eleven/boundary'
sys.path.insert(0, str(B))
from core import word, comp, quotient, group, subgroup, tables
from core import fundamental
from eval3 import Action, small_table, verify, targets


def factor():
    G = group('a6')
    I = tuple(range(6))
    a = (1, 2, 0, 3, 4, 5)
    b = (0, 1, 2, 4, 5, 3)
    m, inv = tables('a6')
    B = {}
    for i, x in enumerate([I, a, comp(a, a)]):
        for j, y in enumerate([I, b, comp(b, b)]):
            B[G.index(comp(x, y))] = (i, j)
    r, pos = quotient(range(360), B, m)
    # Hx g = Hx'.  The shift is xg(x')^(-1) in H.
    z = []
    for g in range(360):
        v = []
        for x in r:
            t, h = pos[m[x][g]]
            v.append((t, *B[h]))
        z.append(v)
    assert len(r) == 40

    def det(x, y):
        return sum(a*y[i][2]-b*y[i][1] for i, a, b in x) % 3
    f = [[det(x, y) for y in z] for x in z]
    u, v = G.index(a), G.index(b)
    assert f[u][v] != f[v][u]
    assert all(not f[0][i] and not f[i][0] for i in range(360))
    return f


@lru_cache(None)
def extension():
    h = factor()
    m, _ = tables('a6')
    t = [[0]*1080 for i in range(1080)]
    for a in range(360):
        for b in range(360):
            for i in range(3):
                for j in range(3):
                    x = 3*m[a][b]+(i+j+h[a][b]) % 3
                    t[3*a+i][3*b+j] = x
    iv = [row.index(0) for row in t]
    assert all(t[j][i] == 0 for i, j in enumerate(iv))
    return t, iv


def lift(t, v):
    m, inv = extension()
    y = [3*v[0]]
    for i, s in enumerate(t):
        assert v[i] == y[-1]//3
        h = 3*v[abs(s)-1]
        k = h if s > 0 else inv[h]
        y.append(m[m[k][y[i]]][inv[k]])
    assert y.pop() == y[0]
    g = 0
    w = 0
    for s in t:
        h = y[abs(s)-1]
        g = m[h if s > 0 else inv[h]][g]
        w += 1 if s > 0 else -1
    for _ in range(abs(w)):
        g = m[g][y[0] if w < 0 else inv[y[0]]]
    assert g < 3
    return y, g


def controls():
    wd = Path.cwd()
    root = B
    from calibrate import nonconstant, cyclic
    os.chdir(root)
    try:
        for i, (k, path, t) in enumerate(cyclic()):
            yield k, path, t, [1+i % 359]*len(t)
        yield from nonconstant('a6')
    finally:
        os.chdir(wd)


def heis(m):
    b = (0, 1, 2, 5, 3, 4)
    a = (1, 2, 0, 3, 4, 5)
    G = group('a6')
    x = 3*G.index(a)
    y = 3*G.index(b)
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


class Probe(Action):
    def __init__(self):
        self.tag = 'triple'
        self.m, self.back = extension()
        H = heis(self.m)
        h = list(H)
        a = [9*f(H[u], H[v], H[w])
             for u, v, w in product(h, repeat=3)]
        verify(small_table(h, self.m), a)
        self.n = len(h)
        self.coc = a
        G = list(range(1080))
        r, pos = quotient(G, h, self.m)
        idx = {v: i for i, v in enumerate(h)}
        self.rows, self.cols, self.last = {}, {}, {}
        for g in G:
            v = [pos[self.m[s][g]] for s in r]
            self.rows[g] = [(i, 27*27*idx[x]) for i, x in v if x]
            self.cols[g] = [(i, 27*idx[x]) for i, x in v]
            self.last[g] = [idx[x] for _, x in v]

    def read(self, path, t, v):
        y, g = lift(t, v)
        assert not g
        r = self.evaluate(path, t, y)
        assert r % 9 == 0
        return r//9


def calibrate(probe, full):
    h = sha256()
    for n, (k, path, t, v) in enumerate(controls(), 1):
        if full or n % 233 == 1:
            assert not probe.read(path, t, v), (k, path, t, v)
        h.update((json.dumps([k, v, 0])+'\n').encode())
        if full and not n % 5000:
            print('CAL', n, flush=True)
    assert n == 45633
    return str(n)+' '+h.hexdigest()


def results(probe):
    old = Path.cwd()
    os.chdir(B)
    try:
        for i, tag, k, path, t, v in targets():
            if 21 <= i < 29:
                assert tag == 'a6' and k == '19nh_000122860'
                yield i, probe.read(path, t, v)
    finally:
        os.chdir(old)


if __name__ == '__main__':
    probe = Probe()
    if '--cal' in sys.argv:
        print('PASS', calibrate(probe, True), flush=True)
    for i, r in results(probe):
        print('VALUE', i, r, flush=True)
