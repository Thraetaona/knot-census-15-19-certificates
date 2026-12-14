"""Normalized characters and every relevant deck subgroup."""
from itertools import product
from math import isqrt
import json


def arcs(pd):
    n = len(pd)
    after = {r[2]: i for i, r in enumerate(pd)}
    assert len(after) == n
    lab = {}
    for j in range(4*n):
        x = 1 + j % (2*n)
        if x in after:
            a = after[x]
        if j >= 2*n:
            lab[x] = a
    rel = []
    for a, b, c, d in pd:
        assert c == a % (2*n)+1 and lab[b] == lab[d]
        i, j, k = lab[c], lab[b], lab[a]
        if d == b % (2*n)+1:
            i, k = k, i
        else:
            assert b == d % (2*n)+1
        rel.append((i, j, k))
    return rel


def equations(rel, m):
    n = len(rel)
    for i in range(n-1):
        yield {m*i+j: 1 for j in range(m)}
    for i, j, k in rel:
        for s in range(m):
            t = (s+1) % m
            row = {}
            for a, b, c in [(i,s,1),(j,t,1),(j,s,-1),(k,t,-1)]:
                if a != n-1:
                    h = m*a+b
                    row[h] = row.get(h, 0)+c
            yield row


def basis(mat, n, p, rhs=None):
    piv = {}
    rhs = rhs or [0]*len(mat)
    for row, value in zip(mat, rhs, strict=True):
        r = [row.get(i, 0) % p for i in range(n)]+[value % p]
        for i in range(n):
            if r[i] == 0:
                continue
            if i not in piv:
                g = pow(r[i], -1, p)
                piv[i] = [x*g % p for x in r]
                break
            v = r[i]
            r = [(x-v*y) % p for x, y in zip(r, piv[i])]
        else:
            assert r[-1] == 0
    free = sorted(set(range(n))-piv.keys())
    for seed in product(range(p), repeat=len(free)):
        v = [0]*n
        for i, x in zip(free, seed):
            v[i] = x
        for i, row in sorted(piv.items(), reverse=True):
            v[i] = (row[-1]-sum(x*y for x, y in zip(row, v))) % p
        yield tuple(v)


def rotated(x, m):
    return tuple(a for i in range(0, len(x), m)
                 for a in x[i+1:i+m]+x[i:i+1])


def scale(x, a, p):
    return tuple(a*y % p for y in x)


def span(x, y, p):
    return frozenset(tuple((i*a+j*b) % p for a, b in zip(x, y))
                     for i in range(p) for j in range(p))


def characters(pd, m, p, order):
    rel = arcs(pd)
    mat = list(equations(rel, m))
    n = (len(pd)-1)*m
    vec = list(basis(mat, n, p))
    zero = (0,)*n
    assert vec[0] == zero
    if len(vec) == p*p and order == p**4:
        for x in [vec[1], vec[p]]:
            vals = [sum(x[i]*r for i, r in row.items()) for row in mat]
            assert all(y % p == 0 for y in vals)
            rhs = [-y//p for y in vals]
            y = next(basis(mat, n, p, rhs))
            z = [a+p*b for a, b in zip(x, y)]
            for row in mat:
                assert sum(z[i]*r for i, r in row.items()) % (p*p) == 0
        assert all(rotated(x, m) not in
                   {scale(x, i, p) for i in range(p)}
                   for x in vec[1:])
        groups = {frozenset(vec)}
    else:
        assert len(vec) == order
        groups = set()
        for x in vec[1:]:
            y = rotated(x, m)
            if order == p*p:
                group = frozenset(scale(x, j, p) for j in range(p))
                if y not in group:
                    continue
            else:
                group = span(x, y, p)
            if len(group)**2 != order:
                continue
            if rotated(y, m) in group:
                groups.add(group)
    assert groups
    return sorted([sorted(g-{zero}) for g in groups])


def reps(group, m, p):
    todo = set(group)
    while todo:
        x = min(todo)
        orb = set()
        y = x
        for _ in range(m):
            orb.update(scale(y, j, p) for j in range(1, p))
            y = rotated(y, m)
        assert orb <= todo and y == x
        todo -= orb
        yield x+(0,)*m, len(orb)


def cases(k):
    if k == '18nh_00253487':
        return [(3, 5, 625)]
    if k == '19nh_000000055':
        return [(3, 13, 169)]
    if k == '19nh_000425529':
        return [(3, 31, 961)]
    return [(4, 5, 25), (3, 2, 16)]


if __name__ == '__main__':
    for k, row in json.load(open('seven.json')).items():
        for m, p, order in cases(k):
            groups = characters(row['pd'], m, p, order)
            print(k, m, p, len(groups), len(groups[0]),
                  [[n for v, n in reps(g, m, p)] for g in groups])
