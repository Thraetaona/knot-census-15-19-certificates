"""Find detecting 3-cocycles on small p-groups via the bar complex."""
from collections import Counter
from functools import lru_cache
from itertools import product, combinations
from core import subgroup, quotient


def generators(H, m):
    h = list(H)
    n = len(h)
    assert h[0] == 0
    for r in range(1, n):
        for s in combinations(h[1:], r):
            v = subgroup(s, m)
            if len(v) == n:
                assert set(v) == set(h)
                return list(s)
    raise ValueError('generation')


def sylow(G, m, p):
    size = len(G)
    n = 1
    while size % p == 0:
        size //= p
        n *= p
    H = [0]
    while len(H) < n:
        for g in G:
            if g in H:
                continue
            X = subgroup(H+[g], m)
            if n % len(X) == 0:
                H = X
                break
        else:
            raise ValueError('Sylow')
    return H


def transfer(G, H, c, m):
    r, loc = quotient(G, H, m)
    d = {g: [loc[m[v][g]] for v in r]
         for g in {v for t in c for v in t}}
    pos = {h: i for i, h in enumerate(H)}
    y = Counter()
    for (g, h, k), n in c.items():
        for j, x in d[g]:
            if not x:
                continue
            t, w = d[h][j]
            if not w:
                continue
            _, u = d[k][t]
            if u:
                y[pos[x], pos[w], pos[u]] += n
    return {u: n for u, n in y.items() if n}


def table(H, m):
    pos = {x: i for i, x in enumerate(H)}
    return tuple(tuple(pos[m[g][h]] for h in H) for g in H)


def add(v, w, z, r):
    for j, x in w.items():
        t = (v.get(j, 0)+z*x) % r
        if t:
            v[j] = t
        else:
            v.pop(j, None)


class System:
    def __init__(self, rows, p, r):
        self.p = p
        self.r = r
        self.next = None
        self.bank = {}
        hard = []
        for row in rows:
            v = self.reduce(row)
            if not v:
                continue
            i = next((j for j, x in v.items() if x % p), None)
            if i is None:
                hard.append(v)
                continue
            u = pow(v[i], -1, r)
            self.bank[i] = {j: u*x % r for j, x in v.items()}
        if hard:
            assert r > p
            rows = [self.quotient(v) for v in hard]
            self.next = System(rows, p, r//p)

    def reduce(self, row):
        v = {j: x % self.r for j, x in row.items() if x % self.r}
        while True:
            t = next((j for j in v if j in self.bank), None)
            if t is None:
                return v
            add(v, self.bank[t], -v[t], self.r)

    def quotient(self, row):
        v = self.reduce(row)
        assert all(not x % self.p for x in v.values())
        return {j: x//self.p for j, x in v.items()}

    def witness(self, target):
        v = self.reduce(target)
        if not v:
            return None
        i = next((j for j, x in v.items() if x % self.p), None)
        if i is not None:
            z = {i: self.r//self.p}
        elif self.next is None:
            z = {next(iter(v)): 1}
        else:
            z = self.next.witness(self.quotient(v))
            if z is None:
                return None
        for j, row in reversed(self.bank.items()):
            assert j not in z
            z[j] = -sum(x*z.get(i, 0)
                        for i, x in row.items()) % self.r
        assert sum(x*z.get(i, 0) for i, x in target.items()) % self.r
        return z


class Group:
    def __init__(self, m, p):
        self.m = m
        self.n = len(m)
        self.p = p
        self.I = range(1, len(m))
        self.s = generators(range(len(m)), m)
        self.root = {0: None}
        for g in subgroup(self.s, m):
            for h in self.s:
                self.root.setdefault(m[g][h], (g, h))
        self.labels = list(product(self.I, self.I, self.s))
        self.idx = {u: i for i, u in enumerate(self.labels)}
        self.sol = System(self.equations(), p, self.n)

    @lru_cache(None)
    def rho(self, a, b, c):
        if not a or not b or not c:
            return {}
        if c in self.s:
            return {self.idx[a, b, c]: 1}
        h, s = self.root[c]
        y = dict(self.rho(a, b, h))
        m = self.m
        for x, z, v in ((b, h, 1), (m[a][b], h, -1),
                        (a, m[b][h], 1)):
            if x and z:
                j = self.idx[x, z, s]
                y[j] = (y.get(j, 0)+v) % self.n
        return {j: x for j, x in y.items() if x}

    def equations(self):
        m = self.m
        for a, b, c, d in product(self.I, self.I, self.I, self.s):
            v = dict(self.rho(a, b, c))
            add(v, self.rho(a, b, m[c][d]), -1, self.n)
            add(v, self.rho(a, m[b][c], d), 1, self.n)
            add(v, self.rho(m[a][b], c, d), -1, self.n)
            add(v, self.rho(b, c, d), 1, self.n)
            if v:
                yield v

    def test(self, z):
        y = {}
        for t, n in z.items():
            add(y, self.rho(*t), n, self.n)
        u = self.sol.witness(y)
        if u is None:
            return 0, None
        data = [u.get(i, 0) for i in range(len(self.labels))]
        v = sum(data[i]*x for i, x in y.items()) % self.n
        assert v
        return v, data


@lru_cache(None)
def build(table, p):
    return Group(table, p)


def detect(G, m, z, p):
    H = sylow(sorted(G), m, p)
    T = table(H, m)
    D = build(T, p)
    c = transfer(G, H, z, m)
    v, u = D.test(c)
    return v, [p, H, D.s, u]
