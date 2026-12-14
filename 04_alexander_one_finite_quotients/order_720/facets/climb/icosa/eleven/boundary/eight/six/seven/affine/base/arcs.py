"""Oriented arc triples for the conjugation and Fox equations."""
from collections import defaultdict


def triples(pd):
    ends = defaultdict(list)
    for i, row in enumerate(pd):
        assert len(row) == 4
        for j, v in enumerate(row):
            ends[v].append(4*i+j)
    n = len(pd)
    assert len(ends) == 2*n
    adj = [None]*(4*n)
    for a, b in ends.values():
        adj[a], adj[b] = b, a
    strand = {}
    at = []
    h = 0
    for i in range(2*n):
        assert h not in strand and (h ^ 2) not in strand
        if not h % 2:
            at.append(h)
        strand[h] = len(at) % n
        h = adj[h ^ 2]
    assert len(at) == n and h == 0
    out = []
    for h in at:
        p = (h & ~3) | ((h+3) % 4)
        sign = 1
        if p not in strand:
            p ^= 2
            sign = -1
        assert p in strand
        out.append((strand[p], sign))
    return out


def line(name, pd):
    assert name.split() == [name]
    return ' '.join([name, str(len(pd))] +
                    [str(s*(u+1)) for u, s in triples(pd)])
