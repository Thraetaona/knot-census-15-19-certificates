"""Exhaustion of the remaining A5 orbit by a simple norm prime."""
from collections import Counter
from pathlib import Path
import os
import hashlib
import json
import sys
import subprocess as sp

assert __debug__ and sys.dont_write_bytecode
os.chdir(Path(__file__).resolve().parent)
from maps import P, group, lift, target, records, check, cubed
from maps import mul, inv, I, EVEN, neg


def manifest():
    for line in Path('SHA256SUMS').read_text().splitlines():
        h, f = line.split('  ', 1)
        with open(f, 'rb') as g:
            assert h == hashlib.file_digest(g, 'sha256').hexdigest()
    assert P == 19 and not any(x*x % P == 18 for x in range(P))


def form(h):
    a = {h[x] for x in EVEN}
    a |= set(map(neg, a))
    assert len(a) == 120 and all(inv(g) in a for g in a)
    assert all(mul(g, u) in a for g in a for u in a)
    gram = [1, -pow(3, -1, P), pow(3, -1, P), -1]
    for x in a:
        m = cubed(x)
        for i in range(4):
            for j in range(4):
                v = sum(m[4*l+i]*gram[l]*m[4*(3-l)+j]
                        for l in range(4))
                assert (v-(gram[i] if i+j == 3 else 0)) % P == 0


def controls(h):
    a = Counter()
    data = map(json.loads, open('controls.jsonl'))
    for row, (k, t, v, n) in zip(data, records(h), strict=True):
        check(t, v)
        assert row == [k, n, list(map(list, v)), ['pass']]
        a[n] += 1
    assert a == {1: 3049, 6: 49, 10: 11, 12: 135, 60: 745}
    print('PASS 3989 control records', a, flush=True)


# Elements of F19[i] have code a + 19 b for a + i b.
def prod(x, y):
    a, b = x % P, x//P
    c, d = y % P, y//P
    return (a*c-b*d) % P + P*((a*d+b*c) % P)


def plus(x, y):
    return (x+y) % P + P*((x//P+y//P) % P)


def minus(x, y):
    return (x-y) % P + P*((x//P-y//P) % P)


R = range(P*P)
INV = [0]+[next(y for y in R if prod(x, y) == 1)
           for x in R if x]


def pivots(rows):
    base = {}
    for row in rows:
        x = list(row)
        while any(x):
            j = next(i for i, a in enumerate(x) if a)
            if j not in base:
                c = INV[x[j]]
                base[j] = [prod(a, c) for a in x]
                break
            x = [minus(a, prod(x[j], b)) for a, b in zip(x, base[j])]
    return base


def kernel(rows):
    tab = pivots(rows)
    n = len(rows)
    assert len(tab) == n-1
    z = [0]*n
    j, = set(range(n))-set(tab)
    z[j] = 1
    for i in sorted(tab, reverse=True):
        a = tab[i]
        assert a[i] == 1
        for k in range(i+1, n):
            z[i] = minus(z[i], prod(a[k], z[k]))
    return z


def dot(a, b):
    c = 0
    for x, y in zip(a, b, strict=True):
        c = plus(c, prod(x, y))
    return c


def verify(a, v):
    # Omit the first relation and final column.
    n = len(a)
    size = 4*(n-1)
    mat = [[0]*size for _ in range(size)]
    b = [[0]*size for _ in range(size)]

    def enter(r, c, x, sign, linear):
        if c == n-1:
            return
        for j, y in enumerate(x):
            u, w = 4*(r-1)+j//4, 4*c+j % 4
            t = (sign*y) % P
            if linear:
                b[u][w] = (b[u][w]+t) % P
                t *= P
            mat[u][w] = plus(mat[u][w], t)

    for i in range(1, n):
        h, s = a[i]
        x, y = i, (i+1) % n
        if s < 0:
            x, y = y, x
        enter(i, h, cubed(I), 1, False)
        enter(i, y, cubed(I), -1, False)
        enter(i, x, cubed(v[h]), 1, True)
        enter(i, h, cubed(v[y]), -1, True)
    left = kernel(list(zip(*mat)))
    right = kernel(mat)
    assert not any(dot(row, right) for row in mat)
    assert not any(dot(left, row) for row in zip(*mat))
    slope = dot(left, [dot(row, right) for row in b])
    assert slope
    mu = cubed(v[0])
    z = [[minus(int(i == j), P*mu[4*i+j]) for j in range(4)]
         for i in range(4)]
    assert len(pivots(z)) == 4
    print('PASS F361, rank 71, derivative', divmod(slope, 19))


def receipt(k):
    name, bad, poly = json.load(open('host.json'))
    assert k == name and bad == ['prime', [1, 0, 1], 1]
    assert len(poly) == 73
    v = d = 0
    for x in reversed(poly):
        d = plus(v, prod(d, P))
        v = plus(x, prod(v, P))
    assert v == 0 and d != 0


if __name__ == '__main__':
    manifest()
    if '--top-only' not in sys.argv:
        sp.run([sys.executable, '-B', 'eleven/check.py'], check=True)
    h = group()
    form(h)
    controls(h)
    k, a, y = target()
    receipt(k)
    verify(a, lift(a, y, h))
    pass
