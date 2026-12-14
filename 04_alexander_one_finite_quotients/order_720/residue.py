"""Small linear algebra over F3 and the adjoint comparison."""
from plane import side, group, mul, add, cube, det, inv
from lifts import mult, back, scale, I
from itertools import product


def mod(A):
    return [[x % 3 for x in row] for row in A]


def pairs(X):
    return [x % 3 for x in X[:3]]+[x//3 for x in X[:3]]


def columns(A):
    return list(map(list, zip(*A)))


def plus(A, B, s=1):
    return [[(x+s*y) % 3 for x, y in zip(r, t)]
            for r, t in zip(A, B)]


def times(A, B, p=3):
    c = columns(B)
    return [[sum(x*y for x, y in zip(row, u)) % p for u in c]
            for row in A]


def eye(d):
    return [[int(i == j) for j in range(d)] for i in range(d)]


def rank(A, p=3):
    # Pivot on the first nonzero coordinate of each row.
    basis = {}
    for v in A:
        v = [a % p for a in v]
        while any(v):
            i = next(k for k, a in enumerate(v) if a)
            if i not in basis:
                x = pow(v[i], -1, p)
                basis[i] = [x*a % p for a in v]
                break
            u = v[i]
            v = [(x-u*y) % p for x, y in zip(v, basis[i])]
    return len(basis)


def ad(g, x):
    m, e = mult(mult(g, (x, 0)), back(g))
    assert not e and not add(m[0], m[3])
    return m


def conjugation(g):
    basis = [(1, 0, 0, 2), (0, 1, 0, 0), (0, 0, 1, 0)]
    basis += [scale(3, a) for a in basis]
    return columns([pairs(ad(g, z)) for z in basis])


def matrices(j, y):
    v = [group()[side(j)[x]] for x in y]
    assert all(a == j for a, b in v)
    return [(b, int(j > 1)) for a, b in v]


def tangent(j, y, t):
    H = matrices(j, y)
    n = len(H)
    d = 6*n
    E = eye(6)
    Z = [[0]*d for _ in range(6)]
    A = [conjugation(g) for g in H]
    B = [conjugation(back(g)) for g in H]
    # The coboundary map has full rank.
    assert rank(sum((plus(r, E, -1) for r in A), [])) == 6
    U = eye(d)
    U = [U[h:h+6] for h in range(0, d, 6)]
    W = []
    L = Z
    w = 0
    for i, s in enumerate(t):
        h = abs(s)-1
        x, z = i, (i+1) % n
        if s < 0:
            x, z = z, x
        a = plus(U[h], times(A[h], U[x]))
        b = plus(U[z], times(A[z], U[h]))
        W.extend(plus(a, b, -1))
        if s < 0:
            L = times(B[h], plus(L, U[h], -1))
            w -= 1
        else:
            L = plus(U[h], times(A[h], L))
            w += 1
    R = Z
    for _ in range(abs(w)):
        if w < 0:
            R = times(B[0], plus(R, U[0], -1))
        else:
            R = plus(U[0], times(A[0], R))
    r = rank(W)
    b = rank(W+plus(L, R, -1))
    return d-6-r, d-6-b


def compare(y, words, A, J, B, j=3):
    g = matrices(j, y)
    x, e = mult(g[0], g[0])
    assert not e
    v = tuple(add(mul(2, a), mul(int(r in (0, 3)),
                                 mul(2, add(x[0], x[3]))))
              for r, a in enumerate(x))
    assert ad(g[0], v) == v
    U = []
    for w in words:
        q = v
        for k in reversed(w):
            q = ad(g[k], q)
        U.append(q)
    X = columns([pairs(s) for s in U])
    assert rank(X) == 6
    for h, u in zip(g, A, strict=True):
        T = columns([pairs(ad(h, z)) for z in U])
        assert times(X, u) == T
    P = columns([pairs(scale(3, z)) for z in U])
    J0 = times(X, J)
    assert J0 == P or J0 == mod([[-x for x in r] for r in P])

    def trace(a, b):
        s, _ = mult((a, 0), (b, 0))
        return add(s[0], s[3]) % 3
    R = [[trace(a, b) for b in U] for a in U]
    assert rank(R) == 6
    assert B == R or B == mod([[-x for x in r] for r in R])


def quotient(A, U, sel=(0, 1, 3)):
    # The selected three columns of U are the identity.
    def take(m):
        return [[r[j] for j in sel] for r in m]
    assert take(U) == eye(3)
    Y = []
    for a in A:
        T = times(U, a, 5)
        q = take(T)
        assert rank(q, 5) == 3 and times(q, U, 5) == T
        Y.append(q)

    def code(x):
        return tuple(sum(x, []))
    G = [eye(3)]
    known = {code(G[0])}
    for g in G:
        for y in Y:
            h = times(y, g, 5)
            if code(h) not in known:
                G.append(h)
                known.add(code(h))
            assert len(G) <= 60
    assert len(G) == 60
    assert any(times(a, b, 5) != times(b, a, 5)
               for a in Y for b in Y)
