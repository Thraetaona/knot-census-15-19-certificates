"""Reconstruct the twelve signed arc lists and rational order."""
from pathlib import Path
from hashlib import sha256
import json

NAMES = (
    '17nh_0021293', '18nh_00077144', '18nh_00910882',
    '18nh_01127185', '18nh_01130289', '19nh_003720111',
    '19nh_004789598', '19nh_011769606', '19nh_012604683',
    '19nh_002162699', '19nh_005129476', '19nh_007048484',
)
ALPHA = '0123456789abcdefghijklmnopqrstuvwxyzABCDEFGHIJKLMNOPQRSTUVWXYZ'
ROOT = Path(__file__).resolve().parent
CENSUS = 'a4e0686aef3a9025e751910a2d3b90f96e220933804d5470080abdc86650b589'
ZERO = (0, 0)
ONE = (1, 0)


def decode():
    data = (ROOT/'unknown_census_11383.json').read_bytes()
    assert sha256(data).hexdigest() == CENSUS
    rows = json.loads(data)['rows']
    assert len(rows) == 11382 == len({r[0] for r in rows})
    w = [json.loads(s) for s in (ROOT/'census.jsonl').open()]
    assert len(w) == len({r['name'] for r in w}) == 5590
    assert set(NAMES) <= {r['name'] for r in w}
    seen = []
    for k, n, _, d, a, _, _, _, words in rows:
        if k in NAMES:
            assert len(words) == n and d == 9 and a == 0
            seen.append(k)
            yield k, [[ALPHA.index(c) for c in t] for t in words]
    assert set(seen) == set(NAMES)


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


def mul(x, y):
    a, b = x
    c, d = y
    return a*c-b*d, a*d+b*(c-d)


def div(x, y):
    a, b = y
    q = a*a-a*b+b*b
    c, d = mul(x, (a-b, -b))
    assert q and not c % q and not d % q
    return c//q, d//q


def det(m):
    n, sign, prev = len(m), 1, ONE
    for j in range(n-1):
        r = next((i for i in range(j, n) if m[i][j] != ZERO),
                 None)
        if r is None:
            return ZERO
        if j != r:
            m[r], m[j] = m[j], m[r]
            sign = -sign
        row = m[j]
        for i in range(j+1, n):
            v = m[i]
            for h in range(j+1, n):
                if v[h] == ZERO and (v[j] == ZERO or row[h] == ZERO):
                    continue
                a, b = mul(row[j], v[h])
                c, d = mul(v[j], row[h])
                v[h] = div((a-c, b-d), prev)
        prev = row[j]
    return mul((sign, 0), m[-1][-1])


def ordinary(t):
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
            m.append([(x, 0) for x in v[1:]])
        a, b = det(m)
        assert b == 0
        rows.append((z, a))
    sign = rows[0][1]
    assert abs(sign) == 1
    j, = [j for j in range(n-4)
          if all(a == sign*z**j*(1-z+z*z)**2 for z, a in rows)]
    return sign, j
