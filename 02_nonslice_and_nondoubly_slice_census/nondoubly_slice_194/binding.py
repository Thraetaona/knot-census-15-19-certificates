"""Reconstruct the listed signed arc lists and rational order."""
from pathlib import Path
from hashlib import sha256
import json

ALPHA = '0123456789abcdefghijklmnopqrstuvwxyzABCDEFGHIJKLMNOPQRSTUVWXYZ'
ROOT = Path(__file__).resolve().parent
CENSUS = 'a4e0686aef3a9025e751910a2d3b90f96e220933804d5470080abdc86650b589'


def decode(names):
    data = (ROOT/'unknown_census_11383.json').read_bytes()
    assert sha256(data).hexdigest() == CENSUS
    rows = json.loads(data)['rows']
    assert len(rows) == 11382 == len({r[0] for r in rows})
    w = [json.loads(s) for s in (ROOT/'census.jsonl').open()]
    assert len(w) == len({r['name'] for r in w}) == 5590
    assert set(names) <= {r['name'] for r in w}
    seen = []
    for k, n, _, d, a, _, _, _, words in rows:
        if k in names:
            assert len(words) == n and a == 0
            seen.append(k)
            yield k, [[ALPHA.index(c) for c in t] for t in words]
    assert set(seen) == set(names)


def wirtinger(pd):
    n = len(pd)
    at = {}
    for i, row in enumerate(pd):
        assert len(row) == 4
        for j, a in enumerate(row):
            at.setdefault(a, []).append(4*i+j)
    join = {}
    for a, b in at.values():
        join[a], join[b] = b, a
    assert len(join) == 4*n
    faces = set(join)
    f = 0
    while faces:
        x = y = next(iter(faces))
        while y in faces:
            faces.remove(y)
            t = join[y]
            y = t-t % 4+(t+1) % 4
        assert x == y
        f += 1
    assert f == n+2
    under, over = [], {}
    i = 0
    for _ in range(2*n):
        assert i not in over and (i ^ 2) not in over
        if i % 2 == 0:
            under.append(i)
        over[i] = len(under) % n
        i = join[i ^ 2]
    assert i == 0 and len(under) == n
    out = []
    for j in under:
        a = j-j % 4+(j-1) % 4
        out.append(1+over[a] if a in over else -1-over[a ^ 2])
    return out


def det(m):
    n, sign, prev = len(m), 1, 1
    for j in range(n-1):
        r = next((i for i in range(j, n) if m[i][j]), None)
        if r is None:
            return 0
        if j != r:
            m[r], m[j] = m[j], m[r]
            sign = -sign
        row = m[j]
        for i in range(j+1, n):
            v = m[i]
            for k in range(j+1, n):
                t = row[j]*v[k]-v[j]*row[k]
                v[k], r = divmod(t, prev)
                assert not r
        prev = row[j]
    return sign*m[-1][-1]


def value(h, z):
    y = 0
    for a in reversed(h):
        y = y*z+a
    return y


def divisors(x):
    assert x
    x = abs(x)
    return [j for j in range(-x, x+1) if j and not x % j]


def splits(h, g):
    f = h[:]
    while len(f) >= len(g):
        a, r = divmod(f[-1], g[-1])
        if r:
            return False
        k = len(f)-len(g)
        for i, x in enumerate(g):
            f[k+i] -= a*x
        assert not f.pop()
    return not any(f)


def irreducible(h):
    # Gauss and interpolation at 0, 1, -1.
    assert 2 <= len(h) <= 5 and abs(sum(h)) == 1
    assert h != h[::-1] and h != [-x for x in h[::-1]]
    if len(h) == 2:
        return
    for a in divisors(h[0]):
        for b in divisors(sum(h)):
            if b != a:
                assert not splits(h, [a, b-a])
            if len(h) < 5:
                continue
            for d in divisors(value(h, -1)):
                if (b-d) % 2:
                    continue
                u = (b-d)//2
                v = b-u-a
                if v:
                    assert not splits(h, [a, u, v])


def ordinary(t, g):
    irreducible(g)
    n = len(t)
    rows = []
    for z in range(1, n+1):
        m = []
        for i, h in enumerate(t[:-1]):
            x, y = (i, i+1) if h > 0 else (i+1, i)
            v = [0]*n
            v[y] += 1
            v[x] -= z
            v[abs(h)-1] += z-1
            m.append(v[1:])
        rows.append((z, det(m)))
    sign = rows[0][1]
    assert abs(sign) == 1
    shifts = range(n-2*(len(g)-1))
    j, = [j for j in shifts if all(
        a == sign*z**j*value(g, z)*value(g[::-1], z)
        for z, a in rows)]
    return sign, j
