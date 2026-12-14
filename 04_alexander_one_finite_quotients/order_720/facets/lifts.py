"""A compulsory central lift after marking the exponent."""
import json
import sys
from functools import lru_cache
from collections import Counter
from hashlib import sha256
from plane import add, mul, inv, det, cube, group, side
from parser import read, decode, double

I = (1, 0, 0, 1)
minus = (2, 0, 0, 2)


def scale(x, a):
    return tuple(mul(x, s) for s in a)


@lru_cache(60000)
def mult(g, h):
    a, e = g
    b, z = h
    x, y, u, v = a
    i, j, k, l = map(cube, b) if e else b
    w = (add(mul(x, i), mul(y, k)), add(mul(x, j), mul(y, l)),
         add(mul(u, i), mul(v, k)), add(mul(u, j), mul(v, l)))
    return w, z ^ e


@lru_cache(None)
def back(g):
    (i, j, k, l), e = g
    u = scale(inv(det(i, j, k, l)), (l, mul(2, j), mul(2, k), i))
    return (tuple(map(cube, u)) if e else u), e


@lru_cache(None)
def sections(j):
    assert j in (1, 2, 3)
    d = 1 if j == 2 else 4
    G = side(j)
    out = []
    tag = []
    for g in G:
        c, x = group()[g]
        tag.append(c)
        aim = d if c else 1
        v = [scale(z, x) for z in range(1, 9)
             if mul(det(*x), mul(z, z)) == aim]
        assert len(v) == 2
        out.append((min(v), int(c >= 2)))
        assert mult(out[-1], back(out[-1])) == (I, 0)
    assert out[0] == (I, 0)
    return out, tag


@lru_cache(None)
def pos(j):
    return {g: i for i, g in enumerate(side(j))}


@lru_cache(25000)
def picture(j, g):
    from plane import act
    return pos(j)[act(*g)]


def longitude(y, arcs):
    u, w = (I, 0), 0
    for h, s in arcs:
        a = y[h] if s > 0 else back(y[h])
        u = mult(a, u)
        w += s
    v = y[0] if w < 0 else back(y[0])
    for _ in range(abs(w)):
        u = mult(u, v)
    return u


def lift(j, y, arcs):
    a, tag = sections(j)
    assert all(tag[i] == j for i in y)
    out = [a[y[0]]]
    for i, (h, s) in enumerate(arcs):
        x = a[y[i]][0]
        assert out[-1][0] in (x, scale(2, x))
        u = a[y[h]] if s > 0 else back(a[y[h]])
        out.append(mult(mult(u, out[-1]), back(u)))
    assert out.pop() == out[0]
    return out, longitude(out, arcs)


def controls(j):
    odd = [i for i, x in enumerate(sections(j)[1]) if x]
    for i, row in enumerate(open('original.in')):
        k, a = decode(row)
        yield k, a, (odd[i % len(odd)],)*len(a)
    for k, a, data in read('controls%d.gpu' % j, 'controls'):
        for o, l, v in data:
            _, r = lift(j, v, a)
            assert picture(j, r) == l
            u, w = double(a, v)
            yield k, u, w


def cohort(j):
    ct = Counter()
    h = sha256()
    for k, a, v in controls(j):
        y, r = lift(j, v, a)
        assert r == (I, 0)
        h.update((json.dumps([k, v, r])+'\n').encode())
        ct['controls'] += 1
    print('CONTROL', j, ct, h.hexdigest(), flush=True)
    for tag in ('three', 'delta'):
        ct = Counter()
        suffix = str(j)
        with open(tag+suffix+'.lift', 'x') as out:
            for k, a, data in read(tag+suffix+'.gpu', tag):
                active = []
                for o, l, y in data:
                    ct['all'] += 1
                    v, r = lift(j, y, a)
                    assert picture(j, r) == l
                    if o != 720:
                        ct['proper'] += 1
                    elif l:
                        ct['longitude'] += 1
                    elif r == (minus, 0):
                        ct['central'] += 1
                    else:
                        assert r == (I, 0)
                        ct['remaining'] += 1
                        active.append(y)
                ct['active'] += bool(active)
                print(json.dumps([k, active]), file=out)
        print('PASS', j, tag, ct, flush=True)


if __name__ == '__main__':
    for j in [1, 2, 3]:
        cohort(j)
