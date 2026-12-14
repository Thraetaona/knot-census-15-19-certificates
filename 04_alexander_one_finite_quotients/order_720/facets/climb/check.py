"""Check the exact projective representation and two reductions."""
from fractions import Fraction as Q
from hashlib import file_digest
from itertools import product, combinations
from pathlib import Path
import json
import os
import sys
import subprocess as sp

assert __debug__ and sys.dont_write_bytecode
os.chdir(Path(__file__).resolve().parent)
B = Path('icosa/eleven/boundary')
sys.path.insert(0, str(B))
from core import group, word


class E(tuple):
    # U^2 = V U + W, switched between the two calculations.
    V, W = 12, -4
    def __new__(cls, a=0, b=0):
        if isinstance(a, cls):
            return a
        return tuple.__new__(cls, (Q(a), Q(b)))

    def __add__(a, b):
        k, l = E(b)
        return E(a[0]+k, a[1]+l)

    __radd__ = __add__

    def __neg__(a):
        return E(-a[0], -a[1])

    def __sub__(a, b):
        return a+(-E(b))

    def __mul__(a, b):
        k, l = E(b)
        r = a[1]*l
        return E(a[0]*k+E.W*r, a[1]*k+a[0]*l+E.V*r)

    __rmul__ = __mul__

    def ring(a):
        # z = (U-4)/7.  Both coordinates must be dyadic.
        r = (a[0]+4*a[1], 7*a[1])
        assert all(q.denominator & (q.denominator-1) == 0 for q in r)
        return r

    def seven(a):
        a, b = a.ring()
        return reduce(a-b, 7)

    def nine(a, u):
        return add(reduce(a[0], 3), times(u, reduce(a[1], 3)))


def reduce(a, p):
    return a.numerator*pow(a.denominator, -1, p) % p


def unpack(v):
    x, y, b = v
    assert b > 0
    z = E(Q(x, b), Q(y, b))
    if E.V == 12:
        z.ring()
    else:
        assert b % 11 and b % 2 and not 643645 % b
    return z


U = E(0, 1)
O = E()
I = E(1), O, O, O
A = O, E(1), O, O
C = O, O, E(1), O


def right(x, mode, v):
    k, l, m, n = x
    if mode == 0:
        return (m*(v-1)-U*(l+n), k+l+m+v*n, m+U*n, -m)
    return -U*m, -U*n, k+m, l+n


def mul(x, y, v):
    xa = right(x, 0, v)
    xb = right(x, 1, v)
    xab = right(xa, 1, v)
    return tuple(sum(a*b for a, b in zip(col, y))
                 for col in zip(x, xa, xb, xab))


def back(x):
    return (E(1)-x[0], -x[1], -x[2], -x[3])


def exact(v, a, t, index=1):
    assert a[0] == A and a[index] == C and len(a) == len(t)
    g, e = I, 0
    for i, s in enumerate(t):
        k, l, m, n = x = a[i]
        assert 2*k+l+m+n*v == E(1)
        assert mul(x, back(x), v) == (U, O, O, O)
        h = a[abs(s)-1]
        y = a[(i+1) % len(t)]
        if s < 0:
            x, y = y, x
        assert mul(h, x, v) == mul(y, h, v)
        g = mul(h if s > 0 else back(h), g, v)
        e += 1 if s > 0 else -1
    for _ in range(abs(e)):
        g = mul(back(A) if e > 0 else A, g, v)
    scalar = E(1)
    for i in range((len(t)+abs(e))//2):
        scalar = scalar*U
    assert g == (scalar, O, O, O)


# Arithmetic on F3[i], i^2 = -1, stored as a + 3 b.
def add(x, y):
    return (x+y) % 3+3*((x//3+y//3) % 3)


def times(x, y):
    a, b, c, d = x % 3, x//3, y % 3, y//3
    return (a*c-b*d) % 3+3*((a*d+b*c) % 3)


def inv(x):
    return next(y for y in range(1, 9) if times(x, y) == 1)


def neg(x):
    return times(2, x)


def dot(a, b):
    u = 0
    for x, y in zip(a, b):
        u = add(u, times(x, y))
    return u


def mat(x, y):
    return tuple(dot(x[i:i+2], y[j::2])
                 for i in (0, 2) for j in (0, 1))


def scale(x, y):
    return tuple(times(x, t) for t in y)


def adj(x):
    return x[3], neg(x[1]), neg(x[2]), x[0]


def tr(x):
    return add(x[0], x[3])


def det(x):
    return mat(x, adj(x))[0]


def minus(x, y):
    return tuple(add(t, neg(u)) for t, u in zip(x, y))


def rank(rows):
    pivots = {}
    for v in rows:
        for i, b in enumerate(v):
            x = v[i]
            if not x:
                continue
            if i not in pivots:
                pivots[i] = scale(inv(x), v)
                break
            v = minus(v, scale(x, pivots[i]))
    return len(pivots)


def identification():
    # Unordered partitions into triples, ordered via two translations.
    pts = set(range(6))

    def act(g, h):
        y = set(g[j] for j in h)
        return tuple(sorted(y if 0 in y else pts-y))
    a, b = (1, 2, 0, 3, 4, 5), (0, 1, 2, 4, 5, 3)
    labels = [(0, 1, 3)]
    for _ in range(2):
        labels.append(act(a, labels[-1]))
    for j in range(6):
        labels.append(act(b, labels[j]))
    labels.append((0, 1, 2))
    assert sorted(labels) == [s for s in combinations(range(6), 3)
                              if 0 in s]

    def div(x, y):
        return times(x, inv(y)) if y else 9
    table = {}
    for x in product(range(9), repeat=4):
        if det(x) != 1:
            continue
        i, j, k, l = x
        p = tuple(div(add(times(i, h), j), add(times(k, h), l))
                  for h in range(9))+(div(i, k),)
        table[p] = x
    out = []
    for g in group('a6'):
        h = tuple(labels.index(act(g, s)) for s in labels)
        out.append(table.pop(h))
    assert len(out) == 360 and not table
    return out


ONE = (1, 0, 0, 1)
ZERO = (0, 0, 0, 0)


def jac(a, b):
    cols = []
    for j in range(8):
        h = [int(i == j) for i in range(8)]
        x, y = h[:4], h[4:]
        cols.append([tr(x), tr(y), tr(mat(adj(a), x)),
                     tr(mat(adj(b), y)), add(tr(mat(a, y)),
                                            tr(mat(x, b)))])
    assert rank(cols) == 5


def initial(tab, v, reps, ids):
    w = [scale(inv(tr(reps[j])), reps[j]) for j in ids]
    a, b = w[:2]
    s = [ONE, a, b, mat(a, b)]
    jac(a, b)
    u = det(a)
    assert u in (3, 6) and rank(s) == 4
    assert tr(s[-1]) == v.nine(u)
    for actual, coeff in zip(w, tab, strict=True):
        x = [t.nine(u) for t in coeff]
        assert actual == tuple(dot(x, col) for col in zip(*s))
        assert det(actual) == u
    return w


def tangent(w, t):
    # Dual numbers over F9 with all meridian determinants fixed.
    def compose(a, b):
        g, x = a
        h, y = b
        r = tuple(map(add, mat(g, y), mat(x, h)))
        return mat(g, h), r

    def flip(a):
        return adj(a[0]), adj(a[1])

    def column(k):
        i, j = divmod(k, 3)
        z = [(1, 0, 0, 2), (0, 1, 0, 0), (0, 0, 1, 0)][j]
        gs = [(g, mat(z, g) if i == l else ZERO)
              for l, g in enumerate(w)]
        a, e = (ONE, ZERO), 0
        out = []
        for l, h in enumerate(t):
            b = gs[abs(h)-1]
            if h < 0:
                b = flip(b)
            x = compose(b, gs[l])
            y = compose(gs[(l+1) % len(t)], b)
            assert x[0] == y[0]
            out.extend(minus(x[1], y[1]))
            a = compose(b, a)
            e += 1 if h > 0 else -1
        for _ in range(abs(e)):
            b = flip(gs[0]) if e > 0 else gs[0]
            a = compose(b, a)
        assert a[0][0] and a[0] == scale(a[0][0], ONE)
        return out+list(a[1])

    n = 3*len(w)
    assert rank(map(column, range(n))) == n-3 == 54


def modseven(v, tab):
    def prod(a, b):
        return tuple((a[i]*b[j]+a[i+1]*b[j+2]) % 7
                     for i in [0, 2] for j in [0, 1])

    def canonical(a):
        k = pow(next(x for x in a if x), -1, 7)
        return tuple(k*x % 7 for x in a)
    m = [a for a in product(range(7), repeat=4)
         if (a[0]+a[3]) % 7 == 1 and
         (a[0]*a[3]-a[1]*a[2]) % 7 == U.seven()]
    assert U.seven() == 4 and v.seven() == 2
    a = m[0]
    b = next(x for x in m if sum(prod(a, x)[::3]) % 7 == 2)
    base = (ONE, a, b, prod(a, b))
    images = [tuple(sum(x.seven()*y for x, y in zip(w, col)) % 7
                    for col in zip(*base)) for w in tab]
    assert all(x in m for x in images)
    queue = [ONE]
    seen = set(queue)
    for g in queue:
        for h in images:
            r = canonical(prod(g, h))
            if r not in seen:
                seen.add(r)
                queue.append(r)
    assert len(seen) == 168


def four(v, tab):
    # F4 = F2[w]/(w^2+w+1), in basis 1,w.
    def times(a, b):
        x, y, u, v = a % 2, a//2, b % 2, b//2
        return (x*u+y*v) % 2+2*((x*v+y*u+y*v) % 2)

    def mat(a, b):
        return tuple(times(a[i], b[j]) ^ times(a[i+1], b[j+2])
                     for i in (0, 2) for j in (0, 1))

    def det(a):
        x, y, z, t = a
        return times(x, t) ^ times(y, z)

    def spec(x):
        return reduce(x[0], 2)+2*reduce(x[1], 2)

    def trace(x):
        return x[0] ^ x[3]

    assert spec(U) == 2 and spec(v) == 3
    units = [a for a in product(range(4), repeat=4)
             if trace(a) == 1 and det(a) == 2]
    a = units[0]
    b = next(x for x in units if trace(mat(a, x)) == 3)
    basis = [ONE, a, b, mat(a, b)]

    def coords(x, c):
        v = 0
        for y, z in zip(x, c):
            v ^= times(spec(y), z)
        return v
    images = [tuple(coords(x, c) for c in zip(*basis)) for x in tab]
    assert all(y in units for y in images)
    queue, seen = [ONE], {ONE}
    for a in queue:
        for b in images:
            g = mat(a, b)
            u = next(x for x in g if x)
            v = tuple(times(x, times(u, u)) for x in g)
            if v not in seen:
                queue.append(v)
                seen.add(v)
    assert len(queue) == 60


def eleven(pd):
    sys.path.insert(0, 'icosa/eleven')
    import rigidity as r
    import f11
    E.V, E.W = -5, -5
    maps = list(map(json.loads, open('icosa/eleven/bars.jsonl')))
    done = []
    for line in map(json.loads, open('projective.jsonl')):
        j, k, ids, t, i, f, pair, coeff = line
        assert k == '19nh_000122860' and [k, ids, 0] == maps[j]
        assert word(pd[k])[1] == t and f == [5, 5, 1] and i == 6
        tab = [tuple(map(unpack, x)) for x in coeff]
        v = unpack(pair)
        assert v == E(-19, Q(-19, 5))
        exact(v, tab, t, i)
        four(v, tab)

        arcs = [(abs(u)-1, 1 if u > 0 else -1) for u in t]
        y, last = f11.lift(arcs, ids)
        assert last == ONE
        r.tangent(y, t)
        w = [tuple(z*pow(r.tr(h), -1, 11) % 11 for z in h)
             for h in y]
        a, b = w[0], w[i]
        r.jac(a, b)
        d = r.det(a) % 11
        assert not (d*d+5*d+5) % 11 and (2*d+5) % 11

        def subst(z):
            return (reduce(z[0], 11)+d*reduce(z[1], 11)) % 11
        base = [ONE, a, b, r.mat(a, b)]
        assert r.rank(base, 11) == 4
        assert r.tr(base[-1]) % 11 == subst(v)
        for h, x in zip(w, tab, strict=True):
            out = tuple(sum(subst(s)*c for s, c in zip(x, col)) % 11
                        for col in zip(*base))
            assert out == h and r.det(h) % 11 == d
        print('PASS Python at 11', j, d, 'rank 54, image 60')
        done.append(j)
    assert done == [12, 13, 14, 15]


def main():
    for line in Path('SHA256SUMS').read_text().splitlines():
        h, f = line.split('  ', 1)
        with open(f, 'rb') as g:
            assert file_digest(g, 'sha256').hexdigest() == h
    if '--top-only' not in sys.argv:
        sp.run([sys.executable, '-B', 'tri/check.py'], check=True)
    reps = identification()
    rows = json.load(open(B/'start.json'))
    root = B/'eight/six/seven/affine/base/kit'
    source = json.load(open(root/'unknown_census_11383.json'))
    pd = {r[0]: r[-1] for r in source['rows']}
    done = []
    for line in map(json.loads, open('integral.jsonl')):
        j, k, ids, t, i, f, pair, coeff = line
        assert i == 1 and f == [4, -12, 1] and k == '19nh_000122860'
        assert ['a6', k, ids] == rows[j]
        assert word(pd[k])[1] == t
        tab = [tuple(map(unpack, row)) for row in coeff]
        z = unpack(pair)
        assert z == E(Q(-2, 8), Q(15, 8))
        exact(z, tab, t)
        w = initial(tab, z, reps, ids)
        tangent(w, t)
        modseven(z, tab)
        print('PASS Python', j, 'rank 54, image 168', flush=True)
        done.append(j)
    assert done == [22, 24, 26, 28]
    eleven(pd)
    pass


if __name__ == '__main__':
    main()
