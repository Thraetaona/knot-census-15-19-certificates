"""Exact characteristic-zero solutions and their two reductions."""
from fractions import Fraction as Q
from itertools import product
import json
from f11 import lift, one

# u^4 = 2 u^2 + 1/4
class E(tuple):
    def __new__(cls, a=0):
        if isinstance(a, (int, Q)):
            a = (a, 0, 0, 0)
        x = tuple(map(Q, a))
        assert len(x) == 4
        return tuple.__new__(cls, x)

    def __add__(a, b):
        return E(x+y for x, y in zip(a, E(b)))

    __radd__ = __add__

    def __neg__(a):
        return E(-x for x in a)

    def __sub__(a, b):
        return a+(-b)

    def __mul__(a, b):
        z = [Q(0)]*7
        for i, x in enumerate(a):
            if not x:
                continue
            for j, y in enumerate(E(b)):
                z[i+j] += x*y
        for i in (6, 5, 4):
            z[i-2] += 2*z[i]
            z[i-4] += z[i]/4
        return E(z[:4])

    __rmul__ = __mul__

    def at(a, x, p):
        return sum(t.numerator*pow(t.denominator, -1, p)*x**i
                   for i, t in enumerate(a)) % p


def unpack(w):
    assert len(w) == 5 and w[4] > 0 and w[4] % 5 and w[4] % 11
    return E(Q(x, w[4]) for x in w[:4])


U = E([0, 1, 0, 0])
O = E()
I = (E(1), O, O, O)
A = (O, E(1), O, O)
B = (O, O, E(1), O)


def right(x, a, b, v):
    # Right multiplication by A or B and then linear combination.
    k, l, m, n = x
    u = U
    xa = (-l+(v-u*u)*m-u*n, k+u*l+u*m+v*n,
          u*m+n, -m)
    xb = (-m, -n, k+u*m, l+u*n)
    return tuple(a*y+b*z for y, z in zip(xa, xb))


def mul(x, y, v):
    xa = right(x, E(1), O, v)
    xb = right(x, O, E(1), v)
    xab = right(xa, O, E(1), v)
    return tuple(sum(p*q for p, q in zip(row, y))
                 for row in zip(x, xa, xb, xab))


def back(a):
    return (U-a[0], -a[1], -a[2], -a[3])


def exact(z, a, j, t):
    assert a[0] == A and a[j] == B and len(a) == len(t)
    assert mul(A, B, z) == (O, O, O, E(1))
    prefix, e = I, 0
    for i, s in enumerate(t):
        g = a[i]
        assert 2*g[0]+U*(g[1]+g[2])+z*g[3] == U
        assert mul(g, back(g), z) == I
        h = a[abs(s)-1]
        x, y = g, a[(i+1) % len(t)]
        if s < 0:
            x, y = y, x
        assert mul(h, x, z) == mul(y, h, z)
        prefix = mul(h if s > 0 else back(h), prefix, z)
        e += 1 if s > 0 else -1
    for _ in range(abs(e)):
        prefix = mul(back(A) if e > 0 else A, prefix, z)
    assert prefix == I


def mat(a, b, p=11):
    i, j, k, l = a
    r, s, t, w = b
    return ((i*r+j*t) % p, (i*s+j*w) % p,
            (k*r+l*t) % p, (k*s+l*w) % p)


def det(a):
    return a[0]*a[3]-a[1]*a[2]


def inv(a):
    return (a[3], -a[1], -a[2], a[0])


def tr(a):
    return a[0]+a[3]


def rank(cols, p):
    a = {}
    for v in cols:
        h = [x % p for x in v]
        for i in range(len(h)):
            if h[i]:
                if i not in a:
                    r = pow(h[i], -1, p)
                    a[i] = [v*r % p for v in h]
                    break
                h = [(x-h[i]*y) % p for x, y in zip(h, a[i])]
    return len(a)


def jac(a, b):
    cols = []
    for i in range(8):
        u = [int(i == j) for j in range(8)]
        x, y = u[:4], u[4:]
        cols.append([tr(x), tr(y), tr(mat(inv(a), x)),
                     tr(mat(inv(b), y)),
                     tr(mat(a, y))+tr(mat(x, b))])
    assert rank(cols, 11) == 5


def special(a, j, v, t, colors):
    x, last = lift([(abs(u)-1, 1 if u > 0 else -1)
                    for u in t], colors)
    assert last == one
    g, h = x[0], x[j]
    jac(g, h)
    for sign in [1, -1]:
        w = [tuple(sign*r % 11 for r in y) for y in x]
        g, h = w[0], w[j]
        u = tr(g) % 11
        if (4*u**4-8*u**2-1) % 11 or (16*u**3-16*u) % 11 == 0:
            continue
        gh = mat(g, h)
        if tr(gh) % 11 != v.at(u, 11):
            continue
        tab = [one, g, h, gh]
        assert rank(tab, 11) == 4
        m = [tuple(sum(q.at(u, 11)*r for q, r in zip(row, col))
                   % 11 for col in zip(*tab)) for row in a]
        if w == m:
            return x
    raise AssertionError('no specialization at 11')


def modfive(v, terms):
    assert v.at(1, 5) in (1, 3)
    small = [s for s in product(range(5), repeat=4)
             if tr(s) % 5 == 1 and det(s) % 5 == 1]
    a = small[0]
    b = next(w for w in small if tr(mat(a, w, 5)) % 5 == v.at(1, 5))
    assert rank([one, a, b, mat(a, b, 5)], 5) == 4
    basis = [one, a, b, mat(a, b, 5)]
    images = [tuple(sum(x.at(1, 5)*y for x, y in zip(row, col))
                    % 5 for col in zip(*basis)) for row in terms]
    assert all(det(z) % 5 == 1 for z in images)
    assert mat(a, b, 5) != mat(b, a, 5)
    group = {one}
    queue = [one]
    for w in queue:
        for c in images:
            z = mat(c, w, 5)
            if z not in group:
                group.add(z)
                queue.append(z)
    assert len(group) == 120


def tangent(w, t):
    # Differentiate the matrix relations, including the longitude.
    n = len(t)
    p = 11
    zero = (0, 0, 0, 0)

    def compose(a, b):
        g, x = a
        h, y = b
        z = tuple((u+v) % p for u, v in zip(mat(g, y), mat(x, h)))
        return mat(g, h), z

    def invert(a):
        return inv(a[0]), inv(a[1])

    def column(k):
        i, j = divmod(k, 3)
        h = [(1, 0, 0, -1), (0, 1, 0, 0), (0, 0, 1, 0)][j]
        gs = [(g, mat(h, g) if l == i else zero)
              for l, g in enumerate(w)]
        out = []
        v = (one, zero)
        e = 0
        for a, s in enumerate(t):
            b = gs[abs(s)-1]
            if s < 0:
                b = invert(b)
            u = compose(b, gs[a])
            r = compose(gs[(a+1) % n], b)
            assert u[0] == r[0]
            out.extend(x-y for x, y in zip(u[1], r[1]))
            v = compose(b, v)
            e += 1 if s > 0 else -1
        for _ in range(abs(e)):
            b = invert(gs[0]) if e > 0 else gs[0]
            v = compose(b, v)
        assert v[0] == one
        return out+list(v[1])
    assert rank(map(column, range(3*n)), p) == 3*n-3


def audit(rows):
    seen = []
    for rec in map(json.loads, open('integral.jsonl')):
        k, key, y, t, j, f, pair, table = rec
        assert rows[k] == (key, t, y)
        assert f == [-1, 0, -8, 0, 4]
        v = unpack(pair)
        a = [tuple(map(unpack, s)) for s in table]
        exact(v, a, j, t)
        x = special(a, j, v, t, y)
        tangent(x, t)
        modfive(v, a)
        seen.append(k)
    assert seen == list(range(8))
    print('PASS 8 rigid lifts and specializations', flush=True)
