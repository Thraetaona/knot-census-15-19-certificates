"""Relate both enumerations to the fixed diagrams."""
from functools import lru_cache
from collections import Counter
from parser import read, decode, double
from lifts import sections, lift, I, minus
from plane import side, mul, cube, add, prod, inverse
from factors import field
import json


def records(f):
    with open(f) as s:
        yield from map(json.loads, s)


def covers(t, seed):
    seen = set(seed)
    assert len(seen) == len(seed)
    n = len(t)
    size = -1
    while len(seen) != size:
        size = len(seen)
        for i, (h, _) in enumerate(t):
            j = (i+1) % n
            if h in seen and (i in seen or j in seen):
                seen.update((i, j))
    assert seen == set(range(n))


class Side:
    def __init__(self, j):
        self.j = j
        self.G = side(j)
        ids = {k: i for i, k in enumerate(self.G)}
        assert len(ids) == len(self.G) == 720
        self.m = [[ids[prod(g, h)] for h in self.G] for g in self.G]
        self.iv = [r.index(0) for r in self.m]
        self.filters = {}
        self.sizes = []
        pool = {i for i, tag in enumerate(sections(j)[1]) if tag}
        assert len(pool) == 360
        for x in sorted(pool):
            if x not in pool:
                continue
            Orbit = [a[self.m[x][b]] for a, b in zip(self.m, self.iv)]
            v = set(Orbit)
            assert v <= pool and min(v) == x
            pool -= v
            self.sizes.append(len(v))
            tabs = []
            for a, y, c in zip(self.m, self.iv, Orbit):
                if c == x:
                    tabs.append([a[r[y]] for r in self.m])
            self.filters[x] = tabs
            assert len(v)*len(tabs) == 720
        assert not pool and len(self.sizes) == (3 if j == 3 else 5)

    def image(self, g):
        # Close by each new generator.  A proper subgroup
        # has at most half the ambient order.
        front = [0]
        generators = []
        used = {0}
        for x in g:
            if x in used:
                continue
            generators.append(x)
            for i in front:
                r = self.m[i]
                for a in generators:
                    y = r[a]
                    if y not in used:
                        used.add(y)
                        if len(used) > 360:
                            return 720
                        front.append(y)
        return len(used)

    def inspect(self, v, t):
        assert len(set(v)) > 1
        w = h = 0
        for i, (a, s) in enumerate(t):
            g = v[a] if s > 0 else self.iv[v[a]]
            assert self.m[g][v[i]] == self.m[v[(i+1) % len(t)]][g]
            h = self.m[g][h]
            w += s
        for _ in range(abs(w)):
            h = self.m[h][self.iv[v[0]] if w > 0 else v[0]]
        same = 0
        table = self.filters[v[0]]
        for row in table:
            for u in v:
                assert row[u] >= u
                if row[u] > u:
                    break
            else:
                same += 1
        assert same > 0 and len(table) % same == 0
        return h, len(table)//same

    def ledger(self, tag):
        a = tag+str(self.j)
        b = read(a+'.gpu', tag)
        c = read(a+'.ord', tag)
        z = (s.split() for s in open(a+'.gpu') if s.startswith('D '))
        total = Counter()
        for x, y, d, s in zip(b, c, z, open(tag+'.plan'), strict=True):
            assert x == y
            k, t, rows = x
            name, n, *u = s.split()
            assert name == k == d[1] and len(u) == int(n)
            covers(t, list(map(int, u)))
            trials = sum(r**(len(u)-1) for r in self.sizes)
            hits = len(self.sizes)
            for order, h, v in rows:
                q, scale = self.inspect(v, t)
                assert q == h and order == self.image(v)
                hits += scale
            assert list(map(int, d[2:])) == [trials, hits, len(rows)]
            total['diagrams'] += 1
            total['trials'] += trials
            total['maps'] += len(rows)
            yield x
        print('LEDGER', tag, self.j, total, flush=True)

    def target(self):
        j = self.j
        trio = {k: (t, rows) for k, t, rows in self.ledger('three')}
        assert set(trio) == {'19nh_000122860', '19nh_000642184',
                             '19nh_001064309'}
        name = 'delta%d.lift' % j
        stats = Counter()
        for rec, row in zip(self.ledger('delta'), records(name),
                            strict=True):
            k, t, rows = rec
            assert row[0] == k
            if k in trio:
                assert trio.pop(k) == (t, rows)
            left = set()
            for d, h, v in rows:
                if d != 720:
                    stats['proper'] += 1
                elif h:
                    stats['longitude'] += 1
                else:
                    _, val = lift(j, v, t)
                    if val == (I, 0):
                        left.add(v)
                    else:
                        assert val == (minus, 0)
                        stats['central'] += 1
            assert len(row[1]) == len(left)
            assert set(map(tuple, row[1])) == left
            stats['left'] += len(left)
            yield k, t, left
        assert not trio
        print('LIFT', self.j, stats, flush=True)


@lru_cache(None)
def meridian(j, g):
    # Deleted permutation determinant by cycle lengths.
    w = side(j)[g]
    F = field(241)
    seen = set()
    a = [1]
    for i in range(10):
        if i in seen:
            continue
        h = i
        n = 0
        while h not in seen:
            seen.add(h)
            n += 1
            h = w[h]
        a = F.times(a, [1]+[0]*(n-1)+[240])
    b, r = F.divide(a, [1, 240])
    assert not r and len(b) == 10
    return b


def first(group):
    j = group.j
    label = 'o%d.m9.241' % j
    keep = set()
    stats = Counter()
    for row, a, b in zip(group.target(), records(label),
                         records(label+'.dual'), strict=True):
        k, t, left = row
        assert k == a[0] == b[0]
        dual = iter(b[1])
        for g, key, f in a[1]:
            v = tuple(g)
            left.remove(v)
            stats[key[0]] += 1
            if key[0] == 'prime':
                A = meridian(j, g[0])
                field(241).check(f, next(dual), key, A, 1)
            else:
                assert key in (['pass'], ['skip']) and not f
                keep.add((k, v))
        assert not left and not list(dual)
    print('MINORS', j, stats, len(keep), flush=True)
    return keep


def sym(m, t):
    a, b, c, d = m
    if not t:
        return [[1]]
    if t == 1:
        return [[a, b], [c, d]]
    assert t == 2
    return [[mul(a, a), mul(a, b), mul(b, b)],
            [mul(2, mul(a, c)), add(mul(a, d), mul(b, c)),
             mul(2, mul(b, d))],
            [mul(c, c), mul(c, d), mul(d, d)]]


def kron(a, b):
    return [[mul(x, y) for x in v for y in w]
            for v in a for w in b]


@lru_cache(72000)
def matrix(g, l, r):
    m, e = g
    a = tuple(map(cube, m))
    x = kron(sym(m, l), sym(a, r))
    if e:
        k = len(x)
        if l == r:
            d = l+1
            x = [[v[i % d*d+i//d] for i in range(k)] for v in x]
        else:
            y = kron(sym(a, l), sym(m, r))
            x = [[0]*k+v for v in x]+[v+[0]*k for v in y]
    return tuple(z for row in x for z in row)


def power(x, n):
    if n == 0:
        return 1
    return mul(x, power(x, n-1))


def multiplier(j, l, r):
    a = 1 if j == 2 else 4
    d = power(a, l+3*r)
    if j == 1 or l == r:
        return d
    h = mul(d, power(a, r+3*l))
    return next(y for y in range(1, 9) if mul(y, y) == h)



@lru_cache(None)
def special(j, v, l, r):
    y = matrix(sections(j)[0][v], l, r)
    n = (l+1)*(r+1)*(2 if j != 1 and l != r else 1)
    assert len(y) == n*n
    return field(9).det([y[i:i+n] for i in range(0, len(y), n)])


def twins(j, pool):
    left = set(pool)
    for tag in ['10', '11', '20', '21', '22']:
        l, r = map(int, tag)
        c = multiplier(j, l, r)
        src = 'ztwins%d.%s' % (j, tag)
        pairs = records(src+'.dual')
        checked = set()
        n = 0
        for k, v, test, poly in records(src):
            u = k, tuple(v)
            assert u in pool and u not in checked
            checked.add(u)
            if test[0] != 'prime':
                assert test in (['pass'], ['skip'])
                continue
            a, b, g = next(pairs)
            assert a == k and b == v
            den = special(j, v[0], l, r)
            field(9).check(poly, g, test, den, c)
            left.discard(u)
            n += 1
        assert not list(pairs) and checked == pool
        print('TENSOR', src, n, len(left), flush=True)
    return left


def period(j, g):
    x = side(j)[g]
    n = 1
    z = x
    while z != tuple(range(10)):
        z = prod(x, z)
        n += 1
        assert n <= 720
    return n


def six(j, pool):
    left = set(pool)
    for p in ([7] if j != 3 else [7, 17, 23, 29, 241]):
        name = 'sixstep.%d.%d.0' % (j, p)
        seen = set()
        count = 0
        for a, b in zip(records(name), records(name+'.dual'),
                        strict=True):
            k, v, tests = a
            assert b[:2] == [k, v]
            key = k, tuple(v)
            assert key not in seen and key in pool
            seen.add(key)
            pairs = iter(b[2])
            for tag, (r, f) in enumerate(tests):
                if r[0] != 'prime':
                    assert r in (['pass'], ['skip']) and not f
                    continue
                h, s, q = next(pairs)
                assert h == tag and 0 <= s < 4
                m = period(j, v[0])
                spin = tag >= 2 if j == 2 else tag == 1
                c = 3 if spin and j == 2 else 1
                if j == 3 and m == 8 and spin:
                    den = [1]+[0]*7+[1]
                else:
                    n = m*2 if spin else m
                    den = [1]+[0]*(n-1)+[-pow(c, n//2, p) % p]
                field(p).check(f, q, r, den, c)
                count += 1
                left.discard(key)
            assert not list(pairs)
        assert seen == pool
        print('SIX', j, p, count, len(left), flush=True)
    return left
