"""Check the finite-dimensional affine extension arguments."""
import json
from collections import defaultdict, Counter
from itertools import product
from math import prod
from group import G
from arithmetic import normal, verify, w


def lines(h, p):
    for j in range(h):
        for tail in product(range(p), repeat=h-j-1):
            yield (0,)*j+(1,)+tail


def rank(cols, p):
    bank = {}
    for v in cols:
        x = {i: y % p for i, y in enumerate(v) if y % p}
        while x:
            h = min(x)
            t = x[h]
            if h not in bank:
                u = pow(t, -1, p)
                bank[h] = {i: z*u % p for i, z in x.items()}
                break
            for j, z in bank[h].items():
                y = (x.get(j, 0)-t*z) % p
                if y:
                    x[j] = y
                else:
                    x.pop(j, None)
    return len(bank)


def section(v, p):
    return v+[0]*(7-len(v))+[(-sum(v)) % p]


def project(v, p):
    assert len(v) == 8 and sum(v) % p == 0
    if p == 2:
        return [x ^ v[6] for x in v[:6]]
    return v[:7]


def act(t, v, inverse=False):
    x = G[t]
    return [v[j if inverse else x.index(i)]
            for i, j in enumerate(x)]


def minus(a, b, p):
    return [(x-y) % p for x, y in zip(a, b)]


def defects(a, g, p, v):
    # Signed action is minus the permutation in both fields.
    d = [0]*8
    r = []
    writhe = 0
    for i, (h, s) in enumerate(a):
        x, y = i, (i+1) % len(a)
        if s < 0:
            x, y = y, x
        left = minus(v[h], act(g[h], v[x]), p)
        right = minus(v[y], act(g[y], v[h]), p)
        r.append(minus(left, right, p))
        if s < 0:
            d = act(g[h], minus(v[h], d, p), True)
        else:
            d = minus(v[h], act(g[h], d), p)
        writhe += s
    for _ in range(abs(writhe)):
        if writhe < 0:
            d = minus(v[0], act(g[0], d), p)
        else:
            d = act(g[0], minus(v[0], d, p), True)
    return r+[d]


def basis(a, g, p, z):
    n, d = len(g), p+4
    cols = []
    principal = []
    for j in range(d):
        b = section([int(i == j) for i in range(d)], p)
        cap = [minus(b, [(-x) % p for x in act(t, b)], p)
               for t in g]
        principal.append(sum([project(x, p) for x in cap], []))
        for h in range(n):
            v = [[0]*8]*n
            v[h] = b
            rows = defects(a, g, p, v)
            cols.append(sum([project(x, p) for x in rows], []))
    assert rank(principal, p) == d
    assert n*d-rank(cols, p)-d == len(z)
    for v in z:
        e = defects(a, g, p, [section(x, p) for x in v])
        assert not any(sum([project(x, p) for x in e], []))
    assert rank(principal+[sum(v, []) for v in z], p) == d+len(z)


def combine(z, l, p):
    return [[sum(u*v for u, v in zip(l, row)) % p
             for row in zip(*cols)] for cols in zip(*z)]


def weighted(perm, weights, p):
    f = [1]
    w.P = p
    todo = set(range(len(perm)))
    while todo:
        j = min(todo)
        i, x, step = j, 1, 0
        while True:
            todo.remove(i)
            x = x*weights[i] % p
            i = perm[i]
            step += 1
            if i == j:
                break
        f = w.mul(f, [1]+[0]*(step-1)+[-x % p])
    return f


def diagonal(g, row, p, q, signs=None):
    r = min(i for i in range(2, q) if pow(i, p, q) == 1)
    perm = list(G[g])
    if p == 3:
        perm = [x+8 for x in perm]+perm
    xx = []
    for x in perm:
        z = row[x % 8]
        t = pow(r, z if x < 8 else -z, q)
        if signs is not None and signs[x % 8]:
            t = -t % q
        xx.append(t)
    return weighted(perm, xx, q)


def factor(poly, prime, p, avoid, again, gamma=1):
    assert prime[0] == 'prime'
    assert normal(poly, p) == normal(again, p)
    verify(poly, prime[1], prime[2], p, gamma, avoid)


def flat(z, p):
    return len(z) > 0 and rank(list(z), p) == 2 and len(z) == p+1


def contains_plane(alive, p):
    for u in alive:
        for v in alive-{u}:
            for j in range(1, p):
                x = [(s+j*t) % p for s, t in zip(u, v)]
                b = pow(next(k for k in x if k), -1, p)
                if tuple(k*b % p for k in x) not in alive:
                    break
            else:
                return True
    return False


def test(keys, p, data):
    file = 'secondphase.'+str(p)
    again = {(k, tuple(g), tuple(u), q): poly for k, g, u, q, poly
             in map(json.loads, open(file))}
    assert len(again) == {2: 80, 3: 49}[p]
    reader = iter(map(json.loads, open('phase.delta.'+str(p))))
    lives = {}
    for i, (k, g) in enumerate(keys):
        a, z = data[k, g, p]
        basis(a, g, p, z)
        alive = {}
        for l in lines(len(z), p):
            name, colors, u, v, results = next(reader)
            assert (name, tuple(colors), tuple(u)) == (k, g, l)
            assert [project(x, p) for x in v] == combine(z, l, p)
            assert not any(sum(defects(a, g, p, v), []))
            q, prime, poly = results[-1]
            for t, prior, _ in results[:-1]:
                assert prior[0] in ('pass', 'skip')
            if prime[0] == 'prime':
                avoid = diagonal(g[0], v[0], p, q)
                factor(poly, prime, q, avoid, again.pop((k, g, l, q)))
            else:
                assert prime[0] in ('pass', 'skip')
                alive[l] = v
        needed = (len(z)+1)//2
        insufficient = len(alive) < (p**needed-1)//(p-1)
        if not insufficient and needed == 2:
            insufficient = not contains_plane(set(alive), p)
        assert insufficient == (i == 4 or (p == 3 and i < 2))
        lives[k, g] = alive
        print('Lines', p, i, len(z), len(alive), insufficient)
    assert next(reader, None) is None and not again
    return lives
