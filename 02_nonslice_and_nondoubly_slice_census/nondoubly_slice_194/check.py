"""Check the complete character census and every modular witness."""
from collections import Counter
from hashlib import sha256
from pathlib import Path
from math import isqrt
import os
import sys
import json
import subprocess as sp
from binding import decode, ROOT, ordinary, wirtinger, value

assert __debug__ and sys.dont_write_bytecode
os.chdir(ROOT)


def audit():
    for s in Path('SHA256SUMS').read_text().splitlines():
        h, f = s.split('  ', 1)
        assert sha256(Path(f).read_bytes()).hexdigest() == h
    assert sha256(Path('census.jsonl').read_bytes()).hexdigest() == (
        '7f6318d5cff5430d07edb65d890b82b353f4148f97180f28a3060f371275afc2')


def prime(p):
    return p > 1 and all(p % i for i in range(2, isqrt(p)+1))


def characters(t, p, x, m, c):
    # The nonzero coloring lies in the unique simple root space.
    k = m//2
    assert len(c) == k*len(t) and all(0 <= u < p for u in c)
    v = c[::k]
    assert any(v) and not v[0]
    assert c == [a*pow(x, j, p) % p for a in v for j in range(k)]
    for i, h in enumerate(t):
        a, b = i, (i+1) % len(t)
        if h < 0:
            a, b = b, a
        z = v[abs(h)-1]
        assert (v[b]-z-x*(v[a]-z)) % p == 0
    return v


def dimension(t, p, x):
    n = len(t)
    a = []
    for i, h in enumerate(t):
        u, v = i, (i+1) % n
        if h < 0:
            u, v = v, u
        row = [0]*n
        row[u] -= x
        row[v] += 1
        row[abs(h)-1] += x-1
        a.append([v % p for v in row[1:]])
    r = 0
    for j in range(n-1):
        i = next((i for i in range(r, n) if a[i][j]), None)
        if i is None:
            continue
        a[i], a[r] = a[r], a[i]
        z = pow(a[r][j], -1, p)
        for i in range(r+1, n):
            g = z*a[i][j]
            a[i] = [(u-g*v) % p for u, v in zip(a[i], a[r])]
        r += 1
    return n-1-r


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
    assert len(g) in (3, 5, 7, 9) and sum(g) % q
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


def reduce_block(t, c, q, w, m):
    half = m//2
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
        h = c[half*v+j % half]
        return pow(w, h if j < half else -h, q)

    for i, h in enumerate(t[:-1]):
        x, y = (i, i+1) if h > 0 else (i+1, i)
        v = abs(h)-1
        for j in range(m):
            a = {}
            b = {} if j == m-1 else a
            add_entry(a, (y-1)*m+j, 1)
            add_entry(a, (v-1)*m+j, -1)
            l = (j+1) % m
            add_entry(b, (v-1)*m+l, weight(y, j))
            add_entry(b, (x-1)*m+l, -weight(v, j))
            if j == m-1:
                last.append((a, b))
                continue
            u = clean(a)
            if u is None:
                return None
            iv = pow(a[u], -1, q)
            piv[u] = {r: v*iv % q for r, v in a.items()}

    free = sorted(set(range(m*k))-piv.keys())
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


def check_minor(t, q, w, m, c, f):
    assert len(f) == len(t) < q and all(0 <= a < q for a in f)
    reduced = reduce_block(t, c, q, w, m)
    if reduced is None:
        assert not any(f)
        return
    scale = None
    for z in range(len(t)):
        a = value(f, z) % q
        b = evaluate(reduced, z, q)
        if a and scale is None:
            scale = b*pow(a, -1, q) % q
            assert scale
        assert b == (scale or 1)*a % q
    assert scale or not any(f)


def packet(t, row):
    h, m, p, x, q, w, c, f, g, opp = row
    ordinary(t, h)
    assert prime(p) and p > 3 and prime(q) and q % p == 1
    assert 1 < w < q and pow(w, p, q) == 1
    assert 1 < x < p and m % 2 == 0 and m > 2
    assert all(pow(x, i, p) != 1 for i in range(1, m))
    assert pow(x, m//2, p) == p-1 and value(h, x) % p == 0
    assert h[0]*h[-1] % p
    assert dimension(t, p, x) == 1
    characters(t, p, x, m, c)
    certify(f, g, q)
    check_minor(t, q, w, m, c, f)
    y = pow(x, -1, p)
    assert dimension(t, p, y) == 1
    used = set()
    for u, l, a in opp:
        v = characters(t, p, y, m, u)
        j = next(b for b in v if b)
        used.update(j*pow(y, k, p) % p for k in range(m))
        check_minor(t, q, w, m, u, l)
        if a == -1:
            assert not any(l)
        else:
            assert a == 0 and divide(trim(l[:]), g, q)[1]
    assert len(used) == m*len(opp) == p-1


def main():
    audit()
    assert sha256(Path('atlas.json').read_bytes()).hexdigest() == (
        '76e71b3d7aaf5dc4c4957779dbe78746bbccff92b7e7c1b10e0616583136fe61')
    rows = json.load(open('atlas.json'))
    atlas = {r['name'] for r in rows}
    table = dict(map(json.loads, open('witnesses.jsonl')))
    assert len(table) == 194 and len(atlas & table.keys()) == 136
    sinks = Counter(r['sink'] for r in rows if r['name'] in table)
    assert sinks == {'K13n3936': 60, 'K14n21673': 48, 'K14n18909': 28}
    lab = {r['name']: r['sink'] for r in rows}
    tab = Path('index.tsv').read_text().splitlines()
    assert len(tab) == len(table)+1
    for line, (k, z) in zip(tab[1:], sorted(table.items())):
        h, m, p, x, q, w, c, f, g, rev = z
        values = [k, ','.join(map(str, h)), p, m, x, q, len(g)-1,
                  lab.get(k, '-')]
        assert line.split('\t') == list(map(str, values))
    count = Counter()
    for k, pd in decode(set(table)):
        t = wirtinger(pd)
        obj = table.pop(k)
        packet(t, obj)
        count['roots'] += 1
        count[len(obj[0])-1] += 1
        count['reverse'] += len(obj[-1])
        count['zero'] += sum(a < 0 for u, l, a in obj[-1])
        count[tuple(obj[0])] += 1
        count['atlas'] += int(k in atlas)
    assert not table
    assert count['reverse'] == 247 and count['zero'] == 4
    assert count[-2, 1] == 52 and count[-1, 2] == 118
    assert [count[i] for i in range(1, 5)] == [172, 8, 13, 1]
    print('PASS Python', count, flush=True)
    pass


if __name__ == '__main__':
    main()
