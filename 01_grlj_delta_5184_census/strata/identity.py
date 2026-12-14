"""Small unit pairings on the two integral kernels."""
from collections import Counter
from math import gcd
from pathlib import Path
import sys

D = Path(__file__).resolve().parent / 'grlj'
sys.path.insert(0, str(D))
import pairing
from lattice import Binary, apply, dot, kernel, mask, support


def rows(cols, domain, target):
    out = {k: {} for k in target}
    for j in domain:
        for k, x in cols[j].items():
            out[k][j] = x
    return out


def systems(c, div=1):
    u, f = c.group(0, 1), c.group(-3, -3)
    w, z = c.group(0, -1), c.group(3, 3)
    plus = {j: dict(c.d[j]) for j in u+f}
    minus = rows(c.d, c.group(-1, -1), w)
    minus.update(rows(c.d, c.group(2, 3), z))
    for j in u:
        for k, x in c.e[j].items():
            assert x % div == 0 and k not in plus[j]
            plus[j][k] = x//div
    for j in c.group(2, 3):
        for k, x in c.e[j].items():
            assert x % div == 0 and j not in minus[k]
            minus[k][j] = x//div
    return plus, minus


def combine(words, ids, coefficient=1):
    v = Counter()
    for i in ids:
        v.update(words[i])
    return {i: x*coefficient for i, x in v.items() if x}


def actual(g, gr):
    return {i: x for i, x in g.items() if gr[i][0] == 0}


def allowed(c, ws):
    # Include all even multiples and lift the kernel of Sq^2.
    if c.f is None:
        assert pairing.target(c) == 0
        yield from ws
        return
    base = Binary()
    for j in c.group(1, 1):
        base.add(mask(c.d[j]))
    for i, w in enumerate(ws):
        y = c.sq(actual(w, c.gr))
        z, h = base.add(y, 1 << i)
        if not z:
            yield combine(ws, support(h))
        yield combine(ws, [i], 2)


def witness(c, v):
    if c.f is None:
        return None
    b = Binary()
    for j in c.group(1, 1):
        b.add(mask(c.d[j]), 1 << j)
    y, t = b.reduce(c.sq(actual(v, c.gr)))
    assert y == 0
    return list(support(t))


def small(v):
    return sum(1+abs(x).bit_length() for x in v.values())


def reduce_pair(c, left, right):
    # Move the first Smith divisor of the pairing to a single
    # entry.  Keep all corresponding integral combinations.
    def pair(a, b):
        return dot(b, apply(actual(a, c.gr), c.x))

    def sub(a, k, b):
        z = Counter(a)
        z.update({j: -k*x for j, x in b.items()})
        return {j: x for j, x in z.items() if x}

    while left and right:
        hits = [(abs(pair(u, v)), small(u)+small(v), i, j)
                for i, u in enumerate(left)
                for j, v in enumerate(right) if pair(u, v)]
        if not hits:
            break
        m, _, i, j = min(hits)
        a, b = left[i], right[j]
        x = pair(a, b)
        if x < 0:
            a = left[i] = {s: -y for s, y in a.items()}
        if m == 1:
            return m, a, b
        for k, u in enumerate(left):
            if k != i:
                left[k] = sub(u, pair(u, b)//m, a)
        for k, v in enumerate(right):
            if k != j:
                right[k] = sub(v, pair(a, v)//m, b)
        if any(pair(u, b) for h, u in enumerate(left) if i != h):
            continue
        if any(pair(a, v) for h, v in enumerate(right) if j != h):
            continue
        if all(t[0] % m == 0 for t in hits):
            return m, a, b
        u = next(u for u in left if any(pair(u, v) % m
                                        for v in right))
        left[i] = sub(a, -1, u)
    return 0, None, None


def units(c, solve=kernel, div=1):
    plus, minus = systems(c, div)
    primal = [v for v in solve(plus) if actual(v, c.gr)]
    dual = [v for v in solve(minus) if actual(v, c.gr)]
    left = list(allowed(c, primal))
    g, a, b = reduce_pair(c, left, dual)
    if not g:
        return 0, []
    return g, [[g, sorted(a.items()), sorted(b.items()), witness(c, a)]]


def unpack(data, domain):
    v = dict(data)
    assert len(v) == len(data) and v.keys() <= domain.keys()
    assert all(type(x) is int and x for x in v.values())
    assert not apply(v, domain)
    return v


def verify(c, pairs, div=1):
    plus, minus = systems(c, div)
    g = 0
    for x, a, b, s in pairs:
        w = actual(unpack(a, plus), c.gr)
        f = actual(unpack(b, minus), c.gr)
        if c.f is None:
            assert s is None and pairing.target(c) == 0
        else:
            assert set(s) <= set(c.group(1, 1))
            assert len(s) == len(set(s))
            h = mask(apply({j: 1 for j in s}, c.d))
            assert c.sq(w) == h
        assert type(x) is int and x == dot(f, apply(w, c.x))
        g = gcd(g, x)
    assert g == 1

