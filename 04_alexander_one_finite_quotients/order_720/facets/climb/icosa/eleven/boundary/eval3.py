"""Evaluate normalized finite-group cocycles on transferred cycles."""
from pathlib import Path
from functools import lru_cache
from itertools import product
from core import tables, group, fundamental, word, quotient
from cover import cover, lift
import json
import string

BASE = Path('eight/six/seven/affine/base')
ABC = string.digits+string.ascii_letters
ID = {'a': 's5', 's': 's5', 'p': 'g7', 'q': 'a6', 'v': 'a6'}
LIFT = set('sv')


def diagrams():
    path = BASE/'kit/unknown_census_11383.json'
    return {r[0]: r[-1] for r in json.load(open(path))['rows']}


def signed(x):
    return sum(a > b for i, a in enumerate(x) for b in x[i+1:]) % 2


@lru_cache(None)
def setup(tag):
    k = ID[tag]
    m, inv = cover(k) if tag in LIFT else tables(k)
    seq = range(len(m))
    if tag == 'a':
        G = [i for i, x in enumerate(group(k)) if not signed(x)]
    else:
        G = list(seq)
    return G, m, inv


def flat(n, i, j, k):
    return (n*i+j)*n+k


def small_table(H, m):
    t = {h: j for j, h in enumerate(H)}
    assert H[0] == 0 and len(t) == len(H)
    return [[t[m[a][b]] for b in H] for a in H]


def verify(h, coc):
    n = len(h)
    assert len(coc) == n**3
    assert all(0 <= v < n for v in coc)
    for a, b, c in product(range(n), repeat=3):
        if not a*b*c:
            assert not coc[flat(n, a, b, c)]
        for d in range(n):
            v = (coc[flat(n, b, c, d)]-coc[flat(n, h[a][b], c, d)]
                 + coc[flat(n, a, h[b][c], d)]
                 - coc[flat(n, a, b, h[c][d])]
                 + coc[flat(n, a, b, c)])
            assert v % n == 0


class Action:
    def __init__(self, tag, H, coc):
        self.tag = tag
        self.H = H
        self.m, self.back = setup(tag)[1:]
        G = setup(tag)[0]
        h = small_table(H, self.m)
        verify(h, coc)
        n = len(H)
        self.n = n
        # Precompute cochain rows, columns and final entry offsets.
        r, pos = quotient(G, H, self.m)
        self.reps = len(r)
        self.rows = {}
        self.cols = {}
        self.last = {}
        for g in G:
            w = [pos[self.m[s][g]] for s in r]
            idx = {x: i for i, x in enumerate(H)}
            self.rows[g] = [(i, n*n*idx[x]) for i, x in w if x]
            self.cols[g] = [(i, n*idx[x]) for i, x in w]
            self.last[g] = [idx[x] for i, x in w]
        self.coc = coc

    def value(self, c):
        v = 0
        for (a, b, d), u in c.items():
            y = 0
            mid, end = self.cols[b], self.last[d]
            for i, f in self.rows[a]:
                j, g = mid[i]
                y += self.coc[f+g+end[j]]
            v += u*y
        return v % self.n

    def evaluate(self, path, t, colors):
        m, inv = self.m, self.back
        if self.tag in LIFT:
            colors = lift(m, inv, colors, t)
        assert all(g in self.rows for g in colors)
        c = fundamental(path, t, colors, m, inv)
        return self.value(c)


def actions():
    obj = json.load(open('cocycles.json'))
    assert set(obj) == set(ID)
    return {tag: Action(tag, *obj[tag]) for tag in obj}


def targets():
    data = diagrams()
    for j, (k, name, v) in enumerate(json.load(open('start.json'))):
        path, t = word(data[name])
        yield j, k, name, path, t, v


def double(path, t, v):
    n = len(t)
    a = [(abs(h)-1 or n, 1 if h > 0 else -1) for h in t]
    b = [(2*n-h, -s) for h, s in reversed(a)]
    tags = path+[(x, 2*n-1-i) for x, i in reversed(path)]
    return tags, [s*(h+1) for h, s in a+b], v+v[:1]+v[:0:-1]


def applicable(tag, k, v):
    return ID[tag] == k and (tag != 'a' or
                             all(x in setup(tag)[0] for x in v))
