"""Exhaust the deck-invariant half-order groups of eleven covers."""
import json
from collections import Counter
from math import isqrt
from covers import arcs, cases, characters, reps
from fox import det, foxmat, reduced
from norm import check_norm, times, bar


def bareiss(a):
    last, sign = 1, 1
    for k in range(len(a)-1):
        j = next(i for i in range(k, len(a)) if a[i][k])
        if j != k:
            sign *= -1
            a[k], a[j] = a[j], a[k]
        for row in a[k+1:]:
            for i in range(k+1, len(a)):
                z = a[k][k]*row[i]-a[k][i]*row[k]
                assert z % last == 0
                row[i] = z//last
        last = a[k][k]
    return sign*a[-1][-1]


def ordinary(pd):
    mat = foxmat(arcs(pd), 1, [0]*len(pd))
    result = det(mat, 2)
    assert all(j == 0 for i, j in result)
    start, end = min(result)[0], max(result)[0]
    f = [result.get((i, 0), 0) for i in range(start, end+1)]
    if f[-1] < 0:
        f = [-x for x in f]
    assert f == f[::-1] and abs(sum(f)) == 1
    assert abs(sum(f[::2])-sum(f[1::2])) == 1 and len(f) > 1
    halves = [[-1, -1, 1], [2, -2, -2, 1],
              [-2, -1, 2], [3, -1, -2, 1]]
    assert any(len(f) == 2*len(g)-1 and
               check_norm([[x] for x in f], [[x] for x in g])
               for g in halves)
    return f


def order_of(f, m):
    a = [[0]*m for i in range(m)]
    for i, x in enumerate(f):
        for j in range(m):
            a[j][(j+i) % m] += x
    return abs(bareiss(a))


def bad(f):
    # Monic self-duality up to a scalar.
    g = [bar(v) for v in reversed(f)]
    assert all(times(a, g[0]) == times(b, f[0])
               for a, b in zip(f, g, strict=True))
    # Quartic irreducibility by reduction at (1303, z-25).
    p = 1303
    assert all(p % i for i in range(2, isqrt(p)+1))
    assert pow(25, 31, p) == 1
    assert len(f) == 5 and all(len(a) == 30 for a in f)
    c = [sum(x*pow(25, j, p) for j, x in enumerate(v)) % p
         for v in f]
    assert c == [192, 142, 1260, 963, 774]

    def rem(a, b):
        r = a[:]
        while r and r[-1] == 0:
            r.pop()
        while len(r) >= len(b):
            k = r[-1]*pow(b[-1], -1, p) % p
            for i, v in enumerate(reversed(b)):
                r[-1-i] = (r[-1-i]-k*v) % p
            while r and not r[-1]:
                r.pop()
        return r

    def mul(a, b):
        d = [0]*7
        for i, u in enumerate(a):
            for j, v in enumerate(b):
                d[i+j] = (d[i+j]+u*v) % p
        return rem(d, c)

    y = [1]
    for bit in bin(p*p)[2:]:
        y = mul(y, y)
        if bit == '1':
            y = mul(y, [0, 1])
    assert len(y) >= 2
    y[1] = (y[1]-1) % p
    a, b = c, rem(y, c)
    while b:
        a, b = b, rem(a, b)
    assert len(a) == 1


def verify():
    rows = json.load(open('seven.json'))
    records = iter(json.load(open('norms.json')))
    stats = Counter()
    for k, entry in rows.items():
        pd = entry['pd']
        f = ordinary(pd)
        for m, p, order in cases(k):
            assert order_of(f, m) == order
            groups = characters(pd, m, p, order)
            stats['covers'] += 1
            ok = 0
            for j, g in enumerate(groups):
                assert len(g)+1 == isqrt(order)
                stats['groups'] += 1
                fail = False
                for x, count in reps(g, m, p):
                    r = next(records)
                    assert (r['k'], r['m'], r['p']) == (k, m, p)
                    assert r['group'] == j and r['order'] == order
                    assert r['x'] == list(x) and r['count'] == count
                    shift, poly = reduced(pd, m, p, x)
                    assert shift == r['shift'] and poly == r['poly']
                    stats['orbits'] += 1
                    stats['nonzero'] += count
                    if r['factor'] is not None:
                        assert check_norm(poly, r['factor'])
                        stats['norms'] += count
                    else:
                        bad(poly)
                        stats['bad'] += count
                        fail = True
                ok += not fail
            assert ok >= 1
            stats['passing'] += ok
            print(k, m, p, order, 'passing', ok, '/', len(groups))
    assert next(records, None) is None
    print(dict(stats))


if __name__ == '__main__':
    assert __debug__
    verify()
