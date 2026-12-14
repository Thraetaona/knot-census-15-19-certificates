"""Check the complete character census and every modular witness."""
from collections import Counter
from hashlib import sha256
from pathlib import Path
from math import isqrt
import os
import sys
import json
import subprocess as sp
from binding import decode, ROOT, NAMES, ordinary, wirtinger

assert __debug__ and sys.dont_write_bytecode
os.chdir(ROOT)


def audit():
    for s in Path('SHA256SUMS').read_text().splitlines():
        h, f = s.split('  ', 1)
        assert sha256(Path(f).read_bytes()).hexdigest() == h
    assert sha256(Path('census.jsonl').read_bytes()).hexdigest() == (
        '7f6318d5cff5430d07edb65d890b82b353f4148f97180f28a3060f371275afc2')


# Elements a+b*t are a+11*b with t^2=t-1.
def add(x, y):
    return (x+y) % 11+11*((x//11+y//11) % 11)


def times(x, y):
    b, a = divmod(x, 11)
    d, c = divmod(y, 11)
    return (a*c-b*d) % 11+11*((a*d+b*c+b*d) % 11)


F = range(121)
MUL = [[times(i, j) for j in F] for i in F]
INV = [0]+[MUL[i].index(1) for i in range(1, 121)]


def matrix(t):
    n = len(t)
    m = []
    for i, h in enumerate(t):
        x, y = i, (i+1) % n
        if h < 0:
            x, y = y, x
        v = [0]*n
        # Coefficients 1, -t and t-1.
        for j, a in [(y, 1), (x, 110), (abs(h)-1, 21)]:
            v[j] = add(v[j], a)
        m.append(v[1:])
    return m


def dimension(m):
    r = 0
    a = [v[:] for v in m]
    for j in range(len(a[0])):
        h = next((i for i in range(r, len(a)) if a[i][j]), None)
        if h is None:
            continue
        a[h], a[r] = a[r], a[h]
        w = MUL[INV[a[r][j]]]
        a[r] = [w[x] for x in a[r]]
        for i in range(r+1, len(a)):
            if a[i][j]:
                b = MUL[MUL[10][a[i][j]]]
                a[i] = [add(y, b[x]) for x, y in zip(a[r], a[i])]
        r += 1
    return len(m[0])-r


def projective(m, c):
    assert len(c) == 3*len(m)
    assert all(0 <= u < 11 for u in c)
    assert c[:3] == [0]*3
    x = []
    for i in range(3, len(c), 3):
        a, b, d = c[i:i+3]
        assert (b-a) % 11 == d
        x.append(a+11*((-b) % 11))
    for row in m:
        z = 0
        for v, u in zip(row, x):
            z = add(z, MUL[v][u])
        assert not z
    w = MUL[INV[next(v for v in x if v)]]
    return tuple(w[v] for v in x)


def trim(a):
    while a and a[-1] == 0:
        a.pop()
    return a


def divide(a, b, q):
    u = a[:]
    r = [0]*max(0, len(a)-len(b)+1)
    h = pow(b[-1], -1, q)
    while len(u) >= len(b):
        j = len(u)-len(b)
        r[j] = k = u[-1]*h % q
        for i, x in enumerate(b):
            u[i+j] = (u[i+j]-k*x) % q
        trim(u)
    return r, u


def multiply(a, b, g, q):
    c = [0]*(len(a)+len(b)-1)
    for j, x in enumerate(a):
        for k, y in enumerate(b):
            c[j+k] = (c[j+k]+x*y) % q
    return divide(trim(c), g, q)[1]


def certify(f, g, q):
    assert g[-1] == g[0] == 1 and g == g[::-1]
    assert len(g) in (3, 5, 7) and sum(g) % q
    assert all(0 <= a < q for a in f+g)
    f = trim(f[:])
    assert f
    f = f[next(i for i, x in enumerate(f) if x):]
    assert f == f[::-1] and f[0] == 1
    h, r = divide(f, g, q)
    assert not r and divide(h, g, q)[1]
    x = [0, 1]
    for _ in range((len(g)-1)//2):
        a, y = x, [1]
        n = q
        while n:
            if n % 2:
                y = multiply(y, a, g, q)
            a = multiply(a, a, g, q)
            n //= 2
        x = y
        u = x[:]+[0]*max(0, 2-len(x))
        u[1] = (u[1]-1) % q
        b, a = trim(u), g
        while b:
            a, b = b, divide(a, b, q)[1]
        assert len(a) == 1


def reduce_block(t, c, q, w):
    # Constant rows are eliminated globally in sparse coordinates.
    piv = {}
    last = []
    k = len(t)-1

    def clean(row):
        while row:
            j = min(row)
            if j not in piv:
                return j
            s = row[j]
            for col, a in piv[j].items():
                b = (row.get(col, 0)-s*a) % q
                if b:
                    row[col] = b
                else:
                    row.pop(col, None)

    def add_entry(row, j, a):
        if j >= 0:
            row[j] = (row.get(j, 0)+a) % q
            if not row[j]:
                del row[j]

    def weight(v, j):
        h = c[3*v+j % 3]
        return pow(w, h if j < 3 else -h, q)

    for i, h in enumerate(t[:-1]):
        x, y = (i, i+1) if h > 0 else (i+1, i)
        v = abs(h)-1
        for j in range(6):
            a = {}
            b = {} if j == 5 else a
            add_entry(a, (y-1)*6+j, 1)
            add_entry(a, (v-1)*6+j, -1)
            l = (j+1) % 6
            add_entry(b, (v-1)*6+l, weight(y, j))
            add_entry(b, (x-1)*6+l, -weight(v, j))
            if j == 5:
                last.append((a, b))
                continue
            u = clean(a)
            assert u is not None
            iv = pow(a[u], -1, q)
            piv[u] = {r: v*iv % q for r, v in a.items()}

    free = sorted(set(range(6*k))-piv.keys())
    assert len(free) == k

    def collect(row):
        for j in sorted(piv):
            if j in row:
                s = row[j]
                for col, a in piv[j].items():
                    add_entry(row, col, -s*a)
        return [row.get(j, 0) for j in free]

    return [(collect(a), collect(b)) for a, b in last]


def evaluate(small, z, q):
    m = [[(a+z*b) % q for a, b in zip(v, w)] for v, w in small]
    y = 1
    for j, row in enumerate(m):
        if not row[j]:
            r = next((i for i in range(j+1, len(m)) if m[i][j]),
                     None)
            if r is None:
                return 0
            m[r], m[j] = m[j], m[r]
            row = m[j]
            y = -y
        y = y*row[j] % q
        u = pow(row[j], -1, q)
        for i in range(j+1, len(m)):
            if not m[i][j]:
                continue
            v = m[i]
            s = v[j]*u % q
            for l in range(j+1, len(m)):
                v[l] = (v[l]-s*row[l]) % q
    return y


def check_minor(t, q, w, c, f, g):
    assert q in (199, 331)
    assert all(q % i for i in range(2, isqrt(q)+1))
    assert 1 < w < q and pow(w, 11, q) == 1
    assert len(f) == len(t) < q
    certify(f, g, q)
    reduced = reduce_block(t, c, q, w)
    scale = None
    for z in range(len(t)):
        a = 0
        for h in reversed(f):
            a = (a*z+h) % q
        b = evaluate(reduced, z, q)
        if a and scale is None:
            scale = b*pow(a, -1, q) % q
            assert scale
        assert b == (scale or 1)*a % q
    assert scale


def main():
    audit()
    table = dict(map(json.loads, open('witnesses.jsonl')))
    assert set(table) == set(NAMES)
    count = Counter()
    for k, pd in decode():
        t = wirtinger(pd)
        unit = ordinary(t)
        m = matrix(t)
        d = dimension(m)
        assert d in (1, 2)
        keys = set()
        for q, w, c, f, g in table.pop(k):
            a = projective(m, c)
            assert a not in keys
            keys.add(a)
            check_minor(t, q, w, c, f, g)
            count[q, len(g)-1] += 1
        assert len(keys) == (121**d-1)//120
        print('PASS Python', k, unit, d, len(keys), flush=True)
    assert not table and sum(count.values()) == 375
    print('PASS', count, flush=True)
    pass


if __name__ == '__main__':
    main()
