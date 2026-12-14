"""Affine F4 characters and their fixed trace tetrahedral lifts."""
from itertools import product

F = 257
I = (1, 0, 0, 1)
U = (16, 0, 0, F-16)
V = (0, 1, F-1, 0)


def smul(x, u):
    return tuple(x*y % F for y in u)


def mul(x, y):
    a, b, c, d = x
    u, v, w, z = y
    return ((a*u+b*w) % F, (a*v+b*z) % F,
            (c*u+d*w) % F, (c*v+d*z) % F)


def inv(x):
    a, b, c, d = x
    assert (a*d-b*c) % F == 1
    return d, -b % F, -c % F, a


def conj(x, y):
    return mul(mul(x, y), inv(x))


def lifts():
    q = [I, U, V, mul(U, V)]
    b = smul(-pow(2, -1, F), map(sum, zip(*q)))
    assert mul(mul(b, b), b) == I
    assert [conj(b, a) for a in q] == [I, q[2], q[3], q[1]]
    r = []
    for a in q:
        t = mul(a, b)
        if (t[0]+t[3]) % F == 1:
            t = smul(-1, t)
        assert mul(mul(t, t), t) == I
        r.append(t)
    return r


Q = lifts()
X = [[0]*4, [0, 1, 2, 3], [0, 2, 3, 1], [0, 3, 1, 2]]
for g in range(4):
    for h in range(4):
        assert conj(Q[g], Q[h]) == Q[X[2][h] ^ X[3][g]]


def basis(triples):
    n = len(triples)
    m = [[1]+[0]*(n-1)]
    for i, (k, s) in enumerate(triples):
        row = [0]*n
        row[(i+1) % n] ^= 1
        row[i] ^= 2 if s == 1 else 3
        row[k] ^= 3 if s == 1 else 2
        m.append(row)
    piv = []
    for j in range(n):
        p = len(piv)
        h = next((t for t in range(p, n+1) if m[t][j]), None)
        if h is None:
            continue
        m[p], m[h] = m[h], m[p]
        t = [0, 1, 3, 2][m[p][j]]
        m[p] = [X[t][u] for u in m[p]]
        for i, a in enumerate(m):
            if i == p or not a[j]:
                continue
            v = X[a[j]]
            m[i] = [x ^ v[y] for x, y in zip(a, m[p])]
        piv.append(j)
    out = []
    for j in range(n):
        if j in piv:
            continue
        b = [0]*n
        b[j] = 1
        for k, col in enumerate(piv):
            b[col] = m[k][j]
        out.append(b)
    return out


def lines(bs):
    for i, b in enumerate(bs):
        for co in product(range(4), repeat=len(bs)-i-1):
            a = b[:]
            for r, y in zip(co, bs[i+1:]):
                a = [h ^ X[r][g] for h, g in zip(a, y)]
            yield a


def longitude(triples, a):
    t = I
    w = 0
    for i, (k, s) in enumerate(triples):
        g = a[k] if s == 1 else inv(a[k])
        assert conj(g, a[i]) == a[(i+1) % len(a)]
        w += s
        t = mul(g, t)
    for _ in range(abs(w)):
        t = mul(t, a[0] if w < 0 else inv(a[0]))
    return t


def tetra(triples):
    bs = basis(triples)
    ans = []
    for v in lines(bs):
        a = [Q[i] for i in v]
        g = longitude(triples, a)
        assert g in (I, smul(-1, I))
        ans.append((''.join(map(str, v)), g == I, a))
    return len(bs), ans
