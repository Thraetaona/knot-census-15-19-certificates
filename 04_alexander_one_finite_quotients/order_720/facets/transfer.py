"""Expand the compressed Sylow witnesses and check transfers."""
from base import records
from measure import B
from core import word, fundamental, quotient
from eval3 import small_table, verify
from itertools import product
from collections import Counter
from pathlib import Path
from collections import deque
import json


def expand(m, s, x):
    n = len(m)
    a = [0]*(n**3)
    entries = iter(x)
    for i, j, k in product(range(1, n), range(1, n), s):
        a[(n*i+j)*n+k] = next(entries)
    assert not list(entries)
    reached = {0}
    q = [0]

    def get(i, j, k):
        return a[(n*i+j)*n+k]
    for h in q:
        for t in s:
            z = m[h][t]
            if z in reached:
                continue
            reached.add(z)
            q.append(z)
            if not h:
                continue
            for i, j in product(range(n), repeat=2):
                f = get(i, j, h)+get(j, h, t)
                f += get(i, m[j][h], t)-get(m[i][j], h, t)
                a[(n*i+j)*n+z] = f % n
    assert len(q) == n
    verify(m, a)
    return a


def project(m, H):
    reps, pos = quotient(range(720), H, m)
    loc = {g: i for i, g in enumerate(H)}
    out = []
    for g in range(720):
        v = [pos[m[x][g]] for x in reps]
        out.append([(i, loc[h]) for i, h in v])
    return out


def evaluate(z, tags, phi, n):
    y = 0
    for (a, b, c), w in z.items():
        u = 0
        for j, x in tags[a]:
            k, t = tags[b][j]
            r = tags[c][k][1]
            u += phi[(x*n+t)*n+r]
        y += w*u
    return y % n


def sylows(group, pd, pool):
    j = group.j
    left = set(pool)
    for p in [2, 3, 5]:
        label = '%d.%d' % (j, p)
        H, s, bank = json.load(open('cocycles'+label))
        h = small_table(H, group.m)
        n = len(H)
        assert n == {2: 16, 3: 9, 5: 5}[p]
        C = [expand(h, s, x) for x in bank]
        tags = project(group.m, H)
        seen = set()
        hits = 0
        for k, v, y, i in records('measure'+label):
            code = k, tuple(v)
            assert code in pool and code not in seen
            seen.add(code)
            if i < 0:
                assert y == 0
                continue
            assert y
            path, t = word(pd[k])
            z = fundamental(path, t, v, group.m, group.iv)
            assert y == evaluate(z, tags, C[i], n)
            left.discard(code)
            hits += 1
        assert seen == pool
        print('SYLOW', label, len(C), hits, len(left), flush=True)
    v = json.load(open('pool%d' % j))
    assert left == {(k, tuple(g)) for k, g in v}
    assert len(v) == len(left)
    return left


def heisenberg(j, pd, pool):
    from trio import Probe
    p = Probe(j)
    left = set(pool)
    seen = set()
    stats = Counter()
    for k, v, a, b in records('trio%d' % j):
        key = k, tuple(v)
        seen.add(key)
        path, t = word(pd[k])
        assert (a, b) == p.read(path, t, v)
        stats[a, b] += 1
        if a or b:
            left.remove(key)
    assert len(pool) == sum(stats.values()) and seen == pool
    print('TRIPLE', j, stats, len(left), flush=True)
    return left, p
