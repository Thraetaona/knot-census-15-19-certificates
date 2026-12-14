"""Compact offline replay of the M11 extension screen."""
from pathlib import Path
from collections import Counter
from hashlib import file_digest, sha256
from functools import lru_cache
from itertools import chain
import json
import os
import subprocess as sp
import sys

assert __debug__ and sys.dont_write_bytecode
os.chdir(Path(__file__).resolve().parent)
from actions import A, cost, inspect, detector
from parser import decode, read, double
from core import word
from factors import field


def rows(file):
    with open(file) as f:
        yield from map(json.loads, f)


def diagrams():
    for s in Path('SHA256SUMS').read_text().splitlines():
        h, f = s.split('  ', 1)
        with open(f, 'rb') as src:
            assert file_digest(src, 'sha256').hexdigest() == h
    src = Path('unknown_census_11383.json')
    assert sha256(src.read_bytes()).hexdigest() == (
        '9708af428795b3a2b0ecfaffd523c7283c355a695e560a93e8ccdbd938373b89')
    w4 = {r['name'] for r in rows(Path('census_5590.jsonl'))}
    data = json.load(open(src))['rows']
    assert len({r[0] for r in data}) == len(data) == 11382
    pd = {r[0]: r[-1] for r in data if r[0] in w4 and r[4]}
    assert len(w4) == 5590 and len(pd) == 5184
    controls = json.load(open('controls.json'))
    controls.update(json.load(open('supp.json')))
    nums = json.load(open('calpd.json'))
    for tag, group, n in [('original', controls, 3049),
                          ('controls', nums, 27), ('delta', pd, 5184)]:
        names = set()
        for k, t in map(decode, open(tag+'.in')):
            assert k not in names
            names.add(k)
            assert word(group[k])[1] == [s*(i+1) for i, s in t]
            if tag == 'delta':
                for i, (j, _) in enumerate(t):
                    assert j not in (i, (i+1) % len(t))
        assert names == group.keys() and len(group) == n
    for u, s in zip(rows('delta.alex'), open('delta.in'),
                    strict=True):
        k, e, vals = u
        label, t = decode(s)
        assert k == label and 0 <= e < len(t) and abs(vals[0]) == 1
        assert vals == [vals[0]*j**e for j in range(1, len(t)+1)]
    return pd


def stream(name):
    with open(name) as f:
        for s in f:
            prefix, k, n = s.split()
            assert prefix == 'K'
            vec = set()
            for s in f:
                if s.startswith('D '):
                    d, key, *counts = s.split()
                    assert key == k and len(vec) == int(counts[-1])
                    yield k, int(n), list(map(int, counts)), vec
                    break
                assert s.startswith('R ') and s not in vec
                vec.add(s)
            else:
                raise AssertionError(name)


def ledger():
    idx = {}
    for b in (3, 4, 5):
        source = stream('bank%d.join' % b)
        for k, n, (d, size), records in source:
            assert k not in idx and (d == b or (b == 3 and d == 2))
            idx[k] = (n, d if b < 5 else 4, records)
    assert len(idx) == 5184
    cnt = Counter()
    cand = set()
    totals = 0
    for raw, info in zip(stream('delta.torus'), open('delta.in'),
                         strict=True):
        key, width, (num, hits, size), vals = raw
        k, t = decode(info)
        n, d, rows = idx.pop(k)
        assert (k, n) == (key, width) and n == len(t)
        assert vals == rows and num == cost[d] and hits >= size+9
        totals += num
        for row in vals:
            order, lng, *g = map(int, row.split()[1:])
            inspect(t, g, lng)
            cnt[order] += 1
            if order == 7920 and not lng:
                y = (k, tuple(g))
                assert y not in cand
                cand.add(y)
    assert not idx and totals == 966635874100
    assert cnt == {60: 27912, 120: 8603, 360: 49772,
                   660: 66214, 720: 25682, 7920: 52746}
    assert len(cand) == 6430
    print('MAPS', totals, sum(cnt.values()), cnt, len(cand),
          flush=True)
    return cand


@lru_cache(None)
def meridian(n, q, u):
    z = field(q)
    pi = A[n][u]
    idx = set(range(n))
    a = [1]
    while idx:
        j = min(idx)
        r = 0
        while j in idx:
            idx.remove(j)
            r += 1
            j = pi[j]
        a = z.times(a, [1]+[0]*(r-1)+[q-1])
    h, rem = z.divide(a, [1, q-1])
    assert not rem and len(h) == n
    return h


def witness(n, p, v, f, dual, typ):
    assert len(f) == (n-1)*(len(v)-1)+1
    assert len(dual) <= len(f) and n % p
    field(p).check(f, dual, typ, meridian(n, p, v[0]), 1)


def minors(cand, tag, n):
    pool = set(cand)
    cuts = set()
    for x, y, line in zip(rows(tag), rows(tag+'.dual'),
                          open('delta.in'), strict=True):
        k, batch = x
        assert y[0] == k == line.split()[0]
        other = iter(y[1])
        for v, typ, f in batch:
            key = k, tuple(v)
            pool.remove(key)
            if typ[0] == 'prime':
                witness(n, 241, v, f, next(other), typ)
                cuts.add(key)
            else:
                assert typ in (['skip'], ['pass'])
                assert bool(any(f)) == (typ[0] == 'pass')
        assert not list(other)
    assert not pool
    print('FACTORS', tag, len(cuts), flush=True)
    return cuts


def transfer(pd, cand, subset):
    check = detector()
    for p in [2, 3, 5, 11]:
        seen = set()
        cnt = Counter()
        for k, v, y, j in rows('hom%d.jsonl' % p):
            key = k, tuple(v)
            assert key in cand and key not in seen
            seen.add(key)
            cnt[y] += 1
            if not y:
                assert j == -1
                continue
            assert p == 2 and y == 8 and 0 <= j < 90
            if key in subset:
                assert check(*word(pd[k]), v, j) == 8
                subset.remove(key)
        assert seen == cand
        if p == 2:
            assert cnt == {8: 5416, 0: 1014}
        else:
            assert cnt == {0: 6430}
    assert len(subset) == 40
    print('TRANSFER 92 of 132 checked and excluded', flush=True)


def more(pool):
    left = set(pool)
    for n, p in [(11, 3), (11, 5), (12, 5)]:
        tag = f'zmore.{n}.0.{p}'
        other = rows(tag+'.dual')
        missing = set(pool)
        for k, v, r, f in rows(tag):
            key = k, tuple(v)
            missing.remove(key)
            if r[0] == 'prime':
                a, b, g = next(other)
                assert (a, b) == (k, v)
                witness(n, p, v, f, g, r)
                left.discard(key)
            else:
                assert r in (['pass'], ['skip'])
        assert not missing and not list(other)
    assert len(left) == 27
    out = [[k, list(v)] for k, v in sorted(left)]
    assert out == json.load(open('left.json'))
    print('LEFT', Counter(k for k, v in left), flush=True)


def controls():
    pd = json.load(open('calpd.json'))
    z = sha256()
    for i, (k, t) in enumerate(map(decode, open('original.in'))):
        v = [1+i % 7919]*len(t)
        z.update((json.dumps([k, v, 0])+'\n').encode())
    assert i == 3048
    order = []
    for tag, count in [('check', 93), ('more', 5428),
                       ('splice', 9235)]:
        x = list(read(tag+'.torus', tag))
        assert x == list(read(tag+'.join', tag))
        if tag == 'check':
            assert x == list(read('check.gpu', tag))
        assert sum(len(t) for k, a, t in x) == count
        for k, a, rec in x:
            if tag != 'splice':
                assert word(pd[k])[1] == [s*(j+1) for j, s in a]
            for order0, u, v in rec:
                inspect(a, v, u)
                w, y = double(a, v)
                # Duplicated colors need not be lexicographic
                # under a change of the doubled arc order.
                assert len(w) == len(y) == 2*len(v)
                if tag == 'check':
                    z.update((json.dumps([k, y, 0])+'\n').encode())
                else:
                    order.append(k)
    log = Path('m11full1_9.log').read_text()
    assert log.count(z.hexdigest()) == 4
    for tag in ['11.241', '12.241', '11.3', '11.5', '12.5']:
        with open('control.'+tag) as f:
            for k, row in zip(order, f, strict=True):
                a, r = row.split()
                assert a == k and r in ('pass', 'skip')
    file = Path('mxextra.jsonl')
    digest = sha256(file.read_bytes()).hexdigest()
    assert digest in Path('mextra1_9.log').read_text()
    assert sum(1 for _ in file.open()) == 182684
    assert 'OK 197347 ' in Path('mfold1_9.log').read_text()
    print('Calibration transcripts matched', flush=True)


def run():
    pd = diagrams()
    controls()
    cand = ledger()
    one = minors(cand, 'delta.n241', 11)
    two = minors(cand, 'delta.d241', 12)
    assert len(one) == 5648 and len(two) == 5699
    left = cand-one-two
    assert len(left) == 132
    transfer(pd, cand, left)
    more(left)
    pass
    print('PASS.  5179 of 5184 have no extending M11 epimorphism.')


if __name__ == '__main__':
    run()
