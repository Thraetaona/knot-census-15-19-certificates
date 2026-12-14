"""Scaled integer arithmetic for the exact six-dimensional lifts."""
from functools import lru_cache
from math import gcd, lcm


def verify(f, rows, t, J, B, d):
    # Use the integral coordinate w = leading(f)*x.
    h, a = len(f)-1, f[-1]
    r = [-c*a**(h-1-i) for i, c in enumerate(f[:-1])]
    zero = (0,)*h
    one = (1,)+(0,)*(h-1)

    def multiple(x, n):
        return tuple(v*n for v in x)

    def weight(b):
        return a**(h-1)*lcm(*(v[-1] for v in b))

    def scalar(v, D):
        return tuple(v[i]*(D//(v[-1]*a**i)) for i in range(h))

    def matrix(b, D):
        return [[scalar(v, D) for v in b[i:i+6]]
                for i in range(0, 36, 6)]

    def dot(x, y):
        z = [0]*(2*h-1)
        for p, q in zip(x, y):
            for i, u in enumerate(p):
                if u:
                    for j, v in enumerate(q):
                        z[i+j] += u*v
        for j in range(h-2, -1, -1):
            c = z.pop()
            for i, v in enumerate(r):
                z[j+i] += c*v
        return tuple(z)

    def mul(X, Y):
        cols = list(zip(*Y))
        return [[dot(x, y) for y in cols] for x in X]

    def change(X, k):
        return [[multiple(x, k) for x in row] for row in X]

    def diag(x):
        return [[x if i == j else zero for j in range(6)]
                for i in range(6)]

    def tr(X):
        return list(map(list, zip(*X)))

    D = weight(sum(rows, []))
    b = weight(B)
    j = weight(J)
    A = [matrix(row, D) for row in rows]
    H, P = matrix(B, b), matrix(J, j)
    assert H == tr(H) and mul(H, P) == mul(tr(P), H)
    z = weight([d])
    assert change(mul(P, P), z) == diag(multiple(scalar(d, z), j*j))
    for i, s in enumerate(t):
        x, y = A[i], A[(i+1) % len(A)]
        assert mul(H, x) == tr(mul(tr(x), H))
        assert mul(tr(x), mul(H, x)) == change(H, D*D)
        assert mul(x, P) == change(mul(P, x), -1)
        if s < 0:
            x, y = y, x
        R = A[abs(s)-1]
        assert mul(R, x) == mul(y, R)

    # Nondegeneracy is certified by a reduction of B modulo 3.
    def simplify(X, b):
        g = gcd(b, *(x for row in X for s in row for x in s))
        return [[tuple(x//g for x in s) for s in row]
                for row in X], b//g

    @lru_cache(None)
    def backward(i):
        # Check a reciprocal polynomial identity, with no
        # characteristic polynomial hypothesis on its use.
        R = A[i]
        X = mul(R, R)
        Y = mul(X, X)
        trace = tuple(sum(s) for s in zip(*(X[j][j]
                                            for j in range(6))))
        W = diag(multiple(one, D*D))
        def step(x, y, z):
            q = tuple(u-v for u, v in zip(x, z))
            p = dot([trace], [q])
            return tuple(2*u-v for u, v in zip(y, p))
        L = [[step(x, y, z) for x, y, z in zip(r, s, u)]
             for r, s, u in zip(X, Y, W)]
        Z, q = simplify(mul(R, L), 2*D**5)
        assert mul(Z, R) == diag(multiple(one, D*q))
        return Z, q
    writhe = sum(1 if s > 0 else -1 for s in t)
    # Longitude is the reverse signed product corrected at right.
    y = diag(one)
    v = 1
    steps = list(reversed(t))+[-1 if writhe > 0 else 1]*abs(writhe)
    assert sum(1 if s > 0 else -1 for s in steps) == 0
    for s in steps:
        i = abs(s)-1
        a, q = backward(i) if s < 0 else (A[i], D)
        y, v = simplify(mul(y, a), q*v)
    assert y == diag(multiple(one, v))
    backward.cache_clear()
