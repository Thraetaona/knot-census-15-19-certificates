"""Search for transfer witnesses on the remaining projective maps."""
from collections import Counter
from functools import lru_cache
from pathlib import Path
from hashlib import sha256
from parser import read
from plane import side, prod
from lifts import sections
import json
import os
import sys

B = Path('climb/icosa/eleven/boundary').resolve()
sys.path.insert(0, str(B))
from core import fundamental, word, quotient
from eval3 import double
from calibrate import cyclic
from cochains import sylow, table, Group


def model(j):
    G = side(j)
    val = {g: k for k, g in enumerate(G)}
    m = [[val[prod(g, h)] for h in G] for g in G]
    return m, [a.index(0) for a in m]


def tests(j):
    root = Path.cwd()
    odd = [i for i, x in enumerate(sections(j)[1]) if x]
    os.chdir(B)
    try:
        for i, (k, path, t) in enumerate(cyclic()):
            yield k, path, t, [odd[i % len(odd)]]*len(t)
    finally:
        os.chdir(root)
    pd = json.load(open(B/'calpd.json'))
    for k, a, data in read('controls%d.gpu' % j, 'controls'):
        path, t = word(pd.pop(k))
        assert [s*(b+1) for b, s in a] == t
        for _, _, v in data:
            yield k, *double(path, t, list(v))
    assert not pd


def cases(j):
    b = B/'eight/six/seven/affine/base/kit'
    pd = json.load(open(b/'unknown_census_11383.json'))['rows']
    pd = {a[0]: a[-1] for a in pd}
    rows = zip(open('delta.in'), open('o%d.m9.241' % j), strict=True)
    for s, line in rows:
        k, n, *a = s.split()
        name, data = json.loads(line)
        assert k == name
        for v, kind, _ in data:
            if kind[0] == 'prime':
                continue
            path, t = word(pd[k])
            assert t == list(map(int, a))
            yield k, path, t, v


def evaluate(m, iv, p):
    G = range(len(m))
    H = sylow(G, m, p)
    D = Group(table(H, m), p)
    rep, pos = quotient(G, H, m)
    tr = {h: i for i, h in enumerate(H)}

    @lru_cache(None)
    def tags(g):
        t = [pos[m[h][g]] for h in rep]
        return [(r, tr[k]) for r, k in t]

    def probe(path, t, y):
        z = fundamental(path, t, y, m, iv)
        c = Counter()
        for (g, h, k), u in z.items():
            a, b, d = tags(g), tags(h), tags(k)
            for i, x in a:
                if not x:
                    continue
                j, v = b[i]
                w = d[j][1]
                if v and w:
                    c[x, v, w] += u
        return D.test(c)
    return H, D.s, probe


def run(j, ps):
    m, iv = model(j)
    pool = list(cases(j))
    for p in ps:
        H, gens, probe = evaluate(m, iv, p)
        print('SYLOW', j, p, H, gens, flush=True)
        h = sha256()
        for i, (k, path, t, v) in enumerate(tests(j), 1):
            r, _ = probe(path, t, v)
            assert not r, (j, p, k, v, r)
            h.update((json.dumps([k, v, r])+'\n').encode())
        assert i == [0, 3683, 7249, 3309][j]
        print('CONTROL', j, p, i, h.hexdigest(), flush=True)
        ct = Counter()
        bank = []
        with open('measure%d.%d' % (j, p), 'x') as f:
            for k, path, t, v in pool:
                val, data = probe(path, t, v)
                if data is None:
                    w = -1
                else:
                    if data not in bank:
                        bank.append(data)
                    w = bank.index(data)
                ct[val] += 1
                print(json.dumps([k, v, val, w]), file=f)
        with open('cocycles%d.%d' % (j, p), 'x') as f:
            json.dump([H, gens, bank], f)
        print('END', j, p, ct, len(bank), flush=True)


if __name__ == '__main__':
    for j in map(int, sys.argv[1:]):
        run(j, [3, 5, 2])
