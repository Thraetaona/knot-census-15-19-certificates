"""An explicit projective A5 action and its binary lifts."""
from itertools import permutations
from functools import lru_cache
from pathlib import Path
from math import comb
import json
import sys

sys.path.insert(0, 'eleven')
from parser import double, decode

S = list(permutations(range(5)))
EVEN = [k for k, g in enumerate(S)
        if sum(x > y for i, x in enumerate(g)
               for y in g[i+1:]) % 2 == 0]
I = (1, 0, 0, 1)
P = 19
B = Path('eleven/boundary')
if not B.exists():
    B = Path('boundary')
BASE = B/'eight/six/seven/affine/base'
MAPS = BASE/'out/controls.rep'
TARGET = '19nh_000122860'


def perm(i, j):
    return S.index(tuple(S[i][x] for x in S[j]))


def mul(g, h):
    a, b, c, d = g
    r, s, t, u = h
    return ((a*r+b*t) % P, (a*s+b*u) % P,
            (c*r+d*t) % P, (c*s+d*u) % P)


def inv(g):
    a, b, c, d = g
    assert (a*d-b*c) % P == 1
    return d, -b % P, -c % P, a


def neg(g):
    return tuple(-x % P for x in g)


def project(g):
    return min(g, neg(g))


def target():
    tag, k, y = json.load(open(B/'start.json'))[6]
    assert tag == 's5' and k == TARGET
    a, = [decode(s)[1] for s in open('eleven/delta.in')
          if s.split()[0] == k]
    assert len(y) == len(a) == 19
    return k, a, y


def lift(arc, colors, h):
    out = [h[colors[0]]]
    for i, (j, s) in enumerate(arc):
        assert project(out[i]) == h[colors[i]]
        b = h[colors[j]]
        b = b if s > 0 else inv(b)
        out.append(mul(mul(b, out[i]), inv(b)))
    assert out.pop() == out[0]
    return out


def check(arc, v):
    assert len(v) == len(arc)
    w, l = 0, I
    for i, (j, s) in enumerate(arc):
        b = v[j] if s > 0 else inv(v[j])
        assert mul(b, v[i]) == mul(v[(i+1) % len(v)], b)
        l = mul(b, l)
        w += s
    for _ in range(abs(w)):
        l = mul(l, inv(v[0]) if w > 0 else v[0])
    assert l == I


def group():
    k, arc, colors = target()
    v = list(map(tuple, json.load(open('images.json'))))
    check(arc, v)
    for x in v:
        assert mul(x, inv(x)) == I
    # Close the graph of the proposed projective embedding.
    h = {0: I}
    q = [0]
    for x in q:
        for y, m in zip(colors, v, strict=True):
            g = perm(x, y)
            t = project(mul(h[x], m))
            if g not in h:
                h[g] = t
                q.append(g)
            assert h[g] == t
    assert sorted(h) == EVEN and len(set(h.values())) == 60
    for i in q:
        for j in q:
            assert project(mul(h[i], h[j])) == h[perm(i, j)]
    assert lift(arc, colors, h) == v
    return h


@lru_cache(None)
def cubed(g):
    a, b, c, d = g
    f = [0]*16
    for j in range(4):
        for r in range(4-j):
            x = comb(3-j, r)*a**(3-j-r)*c**r
            for t in range(j+1):
                y = comb(j, t)*b**(j-t)*d**t
                i = 4*(r+t)+j
                f[i] = (f[i]+x*y) % P
    return f


def records(h):
    for j, line in enumerate(open('eleven/original.in')):
        k, a = decode(line)
        g = h[EVEN[1+j % 59]]
        yield k, a, [g]*len(a), 1
    inputs = open('eleven/controls.in')
    for line in open(MAPS):
        r, *data = line.split()
        if r == 'K':
            k, a = decode(next(inputs))
            assert data == [k, str(len(a))]
        elif r == 'R':
            size, _, *y = map(int, data)
            if y[0] not in h:
                continue
            x = lift(a, y, h)
            t, v = double(a, x)
            yield k, t, v, size
        else:
            assert r == 'D' and data[0] == k
    assert not inputs.read()
