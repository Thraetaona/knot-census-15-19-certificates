"""The four rigid linear maps over a quadratic field."""
from fractions import Fraction as Q
from itertools import product
from residue import matrices

class E(tuple):
    # U^2 = -8 U + 4.
    V, W = -8, 4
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

    def nine(a, u):
        return add(reduce(a[0], 3), times(u, reduce(a[1], 3)))

    def evaluate(a, p, r):
        return (reduce(a[0], p)+r*reduce(a[1], p)) % p


def unpack(v):
    x, y, b = v
    assert b > 0 and b % 3 and b % 5 and b % 11
    return E(Q(x, b), Q(y, b))


def reduce(a, p):
    return a.numerator*pow(a.denominator, -1, p) % p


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


ONE = (1, 0, 0, 1)


def jac(a, b):
    cols = []
    for j in range(8):
        h = [int(i == j) for i in range(8)]
        x, y = h[:4], h[4:]
        cols.append([tr(x), tr(y), tr(mat(adj(a), x)),
                     tr(mat(adj(b), y)), add(tr(mat(a, y)),
                                            tr(mat(x, b)))])
    assert rank(cols) == 5


def initial(a, z, ids, idx):
    w = [scale(inv(tr(g)), g) for g, e in matrices(1, ids)]
    x, y = w[0], w[idx]
    jac(x, y)
    h = det(x)
    assert h % 3 != h and E(-4, 8).nine(h) == neg(times(h, h))
    assert add(h, h) != 1
    s = [ONE, x, y, mat(x, y)]
    assert rank(s) == 4 and tr(s[-1]) == z.nine(h)
    for v, u in zip(a, w, strict=True):
        r = [c.nine(h) for c in v]
        assert tuple(dot(r, col) for col in zip(*s)) == u
        assert det(u) == h


def reduction(a, z, p, u, expect):
    assert not (u*u+8*u-4) % p

    def prod(x, y):
        return tuple((x[i]*y[j]+x[i+1]*y[j+2]) % p
                     for i in [0, 2] for j in [0, 1])

    def norm(x):
        r = pow(next(y for y in x if y), -1, p)
        return tuple(r*t % p for t in x)

    x = (0, p-u, 1, 1)
    y = next(v for v in product(range(p), repeat=4)
             if (v[0]+v[3]) % p == 1
             and (v[0]*v[3]-v[1]*v[2]) % p == u
             and sum(prod(x, v)[::3]) % p == z.evaluate(p, u))
    s = [ONE, x, y, prod(x, y)]
    H = [tuple(sum(c.evaluate(p, u)*v for c, v in zip(r, col))
               % p for col in zip(*s)) for r in a]
    assert all((b*d-c*f) % p == u for b, c, f, d in H)
    assert norm(prod(x, y)) != norm(prod(y, x))
    seen = {ONE}
    G = [ONE]
    for g in G:
        for h in H:
            r = norm(prod(g, h))
            if r not in seen:
                seen.add(r)
                G.append(r)
    assert len(G) == expect


def check(row):
    i, name, y, t, idx, f, w, data = row
    assert f == [-4, 8, 1] and name == '18nh_00036377'
    z = unpack(w)
    a = [tuple(map(unpack, v)) for v in data]
    initial(a, z, y, idx)
    exact(z, a, t, idx)
    reduction(a, z, 5, 1, 60)
    reduction(a, z, 11, 4, 660)
