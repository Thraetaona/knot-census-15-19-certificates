"""Generate signed permutations and use interpolation coordinates."""
from functools import lru_cache
from itertools import product

I = tuple(range(12))


def compose(u, v):
    return tuple(u[i] for i in v)


def inverse(u):
    return tuple(u.index(i) for i in I)


# Each nonzero column (x,y) is indexed by 11*x+y in 1..120.
# Code 0 is fixed as well.
def generate():
    a = []
    b = []
    for x, y in product(range(11), repeat=2):
        a.append(((x+y) % 11)*11+y)
        b.append((-y % 11)*11+x)
    keys = {}
    step = [a, b]
    start = tuple(range(121))
    todo = [start]
    used = {start}
    while todo:
        u = todo.pop()
        r, t = divmod(u[11], 11)
        s, w = divmod(u[1], 11)
        assert (r*w-t*s) % 11 == 1
        p = []
        for j in I:
            x, y = divmod(u[11 if j == 11 else 11*j+1], 11)
            p.append(11 if not y else x*pow(y, -1, 11) % 11)
        keys[tuple(p), (r, s, t, w)] = u
        for v in step:
            g = compose(v, u)
            if g not in used:
                todo.append(g)
                used.add(g)
    assert len(keys) == len(used) == 1320
    return sorted(keys), [keys[z] for z in sorted(keys)]


L, U = generate()
G = [p for p, g in L[::2]]
ID = {p: j for j, p in enumerate(G)}
IX = {u: j for j, u in enumerate(U)}
assert len(ID) == 660 and G[0] == I
assert U[0] == tuple(range(121))
assert all(L[2*i][0] == L[2*i+1][0] for i in range(660))


@lru_cache(None)
def inv(i):
    v = [0]*121
    for j, x in enumerate(U[i]):
        v[x] = j
    return IX[tuple(v)]


@lru_cache(100000)
def prod(i, j):
    return IX[compose(U[i], U[j])]


def signed(y, t):
    # Unoriented edge equations for the sign bits.
    n = len(y)
    rel = [[] for _ in y]
    for i, a in enumerate(t):
        x, z = i, (i+1) % n
        h = 2*y[abs(a)-1]
        if a < 0:
            x, z = z, x
        u = prod(prod(h, 2*y[x]), inv(h))
        assert u//2 == y[z]
        rel[x].append((z, u % 2))
        rel[z].append((x, u % 2))
    sig = {0: 0}
    todo = [0]
    while todo:
        i = todo.pop()
        for j, r in rel[i]:
            v = sig[i] ^ r
            if j in sig:
                assert sig[j] == v
            else:
                sig[j] = v
                todo.append(j)
    assert len(sig) == n
    return [2*v+sig[j] for j, v in enumerate(y)]


def peripheral(v, t):
    g = 0
    w = 0
    for a in reversed(t):
        r = v[abs(a)-1]
        g = prod(g, inv(r) if a < 0 else r)
        w += 1 if a > 0 else -1
    u = v[0] if w < 0 else inv(v[0])
    for _ in range(abs(w)):
        g = prod(u, g)
    assert prod(g, v[0]) == prod(v[0], g)
    return g


@lru_cache(None)
def image(x, d):
    # Homogeneous polynomials evaluated at (0,1),...,(d-1,1).
    h = U[inv(x)]
    ans = []
    for j in range(d):
        a, b = divmod(h[11*j+1], 11)
        for i in range(d):
            z = 1
            for k in range(d):
                if k != i:
                    z = z*(a-k*b)*pow(i-k, -1, 11) % 11
            ans.append(z)
    return ans


def automorphism(h):
    z = inverse(h)
    return [ID[compose(h, compose(a, z))] for a in G]


@lru_cache(None)
def conjugators():
    return [automorphism(g) for g in G]


@lru_cache(None)
def filters(t):
    x = min(a[t] for a in conjugators())
    return [a for a in conjugators() if a[t] == x]


def canonical(v):
    return min(tuple(c[x] for x in v) for c in filters(v[0]))
