"""Small polynomial witnesses.  No Fox matrices are built."""
from math import prod
from itertools import permutations
from central import M, det, period
import witness as w


def times(a, b, q):
    return w.div(w.mul(a, b), q)[1]


def power(a, exponent, q):
    y = [1]
    while exponent:
        if exponent & 1:
            y = times(y, a, q)
        exponent >>= 1
        if exponent:
            a = times(a, a, q)
    return y


def triple(t, steps, q):
    for _ in range(steps):
        t = power(t, w.P, q)
    return t


def normal(a, p):
    z = list(a)
    assert all(0 <= u < p for u in a)
    w.trim(z)
    while z and not z[0]:
        z.pop(0)
    if not z:
        return []
    return [u*pow(z[-1], -1, p) % p for u in z]


def check4(g, poly, tag):
    p = w.P = 257
    j, q = tag
    assert q[-1] == 1 and len(q) > 1 and q[0]
    f = w.trim(poly[:])
    assert f and w.gcd(f, q) == q
    d = w.trim([(i*u) % p for i, u in enumerate(f)][1:])
    assert w.gcd(d, q) == [1]
    avoid = [p-1]+[0]*(period(g[0])-1)+[1]
    assert w.gcd(avoid, q) == [1]
    x = [0, 1]
    assert times(triple(x, j, q), x, q) == [1]


def char(g, n):
    # det(I-t A) for the small symmetric tensors over F5.
    t = M[g[0]]

    def coeff(i, j):
        return sum(prod(t[2*(k < i)+((r >> k) & 1)]
                        for k in range(n))
                   for r in range(1 << n) if r.bit_count() == j) % 5
    a = [[coeff(i, j) for j in range(n+1)] for i in range(n+1)]
    out = [0]*(n+2)
    for pi in permutations(range(n+1)):
        inv = sum(x > y for j, x in enumerate(pi) for y in pi[j+1:])
        v = [1 if inv % 2 == 0 else 4]
        for i, j in enumerate(pi):
            v = w.mul(v, [int(i == j), (-a[i][j]) % 5])
        for i, x in enumerate(v):
            out[i] = (out[i]+x) % 5
    return w.trim(out)


def check_more(g, label, res, p):
    _, a, q, e = res
    w.P = p
    if p == 5:
        n = int(label[1:])
        gamma = pow(det(M[g[0]]), -n, 5)
        avoid = char(g, n)
    else:
        gamma = 1
        avoid = [p-1]+[0]*(period(g[0])-1)+[1]
    assert e in (1, 3)
    assert q[0] and q[-1] == 1 and len(q) > 1
    assert w.gcd(avoid, q) == [1]
    f = w.trim(a[:])
    for _ in range(e):
        f = w.exact(f, q)
    assert w.gcd(f, q) == [1]
    # Check irreducibility and invariance under t -> gamma/t.
    d = len(q)-1
    x = w.div([0, 1], q)[1]
    y = x
    for j in range(1, d+1):
        y = power(y, p, q)
        if d % j == 0 and j < d:
            v = y+[0]*(d-len(y))
            for i, u in enumerate(x):
                v[i] = (v[i]-u) % p
            assert w.gcd(w.trim(v), q) == [1]
    assert y == x
    for i in range(d+1):
        assert (q[i]*q[0]-q[d-i]*pow(gamma, d-i, p)) % p == 0
