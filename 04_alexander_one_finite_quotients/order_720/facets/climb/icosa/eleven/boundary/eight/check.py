"""Audit finite transcripts, scalar weights and factor exclusions."""
from collections import Counter
from functools import lru_cache
from pathlib import Path
import hashlib
import json
import os
import subprocess as sp
import sys
from parser import read, decode, double
from f8 import P, G, character, gram, inv, times
from inverse import G as G2, closer, filters, exps, canonical
from inverse import conjugators
import orders

assert __debug__ and sys.dont_write_bytecode
os.chdir(Path(__file__).resolve().parent)
sys.path.extend(['six/seven', 'six/seven/affine/base'])
from subspace import weighted, w, factor
from arcs import line

Q = 337
M = [[times(a, b) for b in range(504)] for a in range(504)]
INV = [inv(a) for a in range(504)]
ROOT = 'six/seven/affine/base/kit/'


def rows(name):
    with open(name) as f:
        yield from map(json.loads, f)


def sources():
    for s in Path('SHA256SUMS').read_text().splitlines():
        h, name = s.split('  ', 1)
        with open(name, 'rb') as f:
            assert hashlib.file_digest(f, 'sha256').hexdigest() == h
    for k in ['delta.in', 'controls.in']:
        assert Path(k).read_bytes() == Path('six', k).read_bytes()
    pd = {}
    for key in ['controls', 'supp']:
        pd.update(json.load(open(ROOT+key+'.json')))
    assert len(pd) == 3049
    v = Path('original.in').read_text().splitlines()
    assert len(v) == 3049
    for s in v:
        k = s.split()[0]
        assert s == line(k, pd.pop(k))
    assert not pd
    assert all(Q % i for i in range(2, 19))
    print('PASS sources and manifest', flush=True)


def forms():
    assert P == G2
    chi = character(Q)
    g = gram(9, Q)
    a = [g[i:i+9] for i in range(0, 81, 9)]
    for i in range(9):
        j = next(j for j in range(i, 9) if a[j][i])
        a[i], a[j] = a[j], a[i]
        for u in range(i+1, 9):
            t = a[u][i]*pow(a[i][i], -1, Q) % Q
            a[u] = [(x-t*y) % Q for x, y in zip(a[u], a[i])]
    for k, (u, v) in enumerate(G):
        b = [chi[x] for x in v]
        assert b == [pow(chi[2], j, Q) for j in exps(k)]
        for i, x in enumerate(u):
            for j, y in enumerate(u):
                assert g[9*x+y]*b[i]*b[j] % Q == g[9*i+j]
    print('PASS 504 actions on the invariant form', flush=True)


def longitude(a, gs):
    assert len(a) == len(gs)
    r = g = 0
    for j, (h, sign) in enumerate(a):
        x = gs[h]
        if sign < 0:
            x = INV[x]
        assert M[x][gs[j]] == M[gs[(j+1) % len(gs)]][x]
        g = M[x][g]
        r += sign
    w0 = gs[0] if r < 0 else INV[gs[0]]
    for _ in range(abs(r)):
        g = M[g][w0]
    return g


def generation(arcs, seeds):
    known = set(seeds)
    assert len(known) == len(seeds)
    n = len(arcs)
    before = -1
    while before != len(known):
        before = len(known)
        for i, (h, _) in enumerate(arcs):
            if h not in known:
                continue
            u = (i+1) % n
            if i in known or u in known:
                known.update([i, u])
    assert known == set(range(n))


def ledgers(tag):
    plans = open(tag+'.plan')
    a = read(tag+'.gpu', tag)
    b = read(tag+'.rep', tag)
    totals = [s.split() for s in open(tag+'.gpu') if s[0] == 'D']
    stats = Counter()
    widths = Counter()
    for one, two, plan, d in zip(a, b, plans, totals, strict=True):
        assert one == two
        k, arcs, records = one
        name, u, *ss = plan.split()
        assert name == k == d[1] and int(u) == len(ss)
        generation(arcs, list(map(int, ss)))
        widths[len(ss)] += 1
        reps = set()
        hit = 8
        for h, l, gs in records:
            assert l == longitude(arcs, gs)
            assert len(set(gs)) > 1
            assert canonical(gs) == gs and gs not in reps
            reps.add(gs)
            f = filters(gs[0])
            stabilizer = sum(all(a[x] == x for x in gs) for a in f)
            assert not len(f) % stabilizer
            hit += len(f)//stabilizer
            if tag == 'delta':
                assert h == 504 and stabilizer == 1
                stats['longitude'] += int(bool(l))
        trials = sum(i**(len(ss)-1) for i in class_sizes)
        assert [trials, hit, len(reps)] == list(map(int, d[2:]))
        stats['assignments'] += trials
        stats['maps'] += len(reps)
        yield one
    if tag == 'delta':
        assert widths == {3: 1039, 4: 3981, 5: 164}
        assert stats == {'assignments': 30539814822, 'maps': 39483,
                         'longitude': 33930}
    else:
        assert widths == {2: 3, 3: 8, 4: 14, 5: 2}
        assert stats == {'assignments': 300694625, 'maps': 13306}
    print('PASS two ledgers', tag, stats, flush=True)


def controls():
    for tag in ['original', 'controls']:
        tests = [rows(tag+'.m%d.337' % d) for d in (8, 9)]
        ct = 0
        if tag == 'original':
            source = ((k, a, []) for k, a in map(
                decode, open('original.in')))
        else:
            source = ledgers('controls')
        for i, (row, x, y) in enumerate(zip(source, *tests,
                                            strict=True)):
            k, a, data = row
            assert x == y and x[0] == k
            if tag == 'original':
                gs = [(i % 503+1,)*len(a)]
            else:
                gs = [double(a, g)[1] for h, l, g in data]
                a, _ = double(a, (0,)*len(a))
            for g, record in zip(gs, x[1], strict=True):
                assert record == [list(g), ['pass'], []]
                assert not longitude(a, g)
                ct += 1
        assert ct == (3049 if tag == 'original' else 13306)
        print('PASS controls', tag, ct, flush=True)


@lru_cache(None)
def avoid(t, d):
    g, scale = G[t]
    if d == 8:
        a = weighted(g, [1]*9, Q)
        return w.exact(a, [1, Q-1])
    return weighted(g, [character(Q)[j] for j in scale], Q)


def stage(d, name, v, dual, gs, stats):
    assert name == v[0] == dual[0]
    polys = iter(dual[1])
    used = set()
    left = set()
    for y, r, f in v[1]:
        y = tuple(y)
        assert y in gs and y not in used
        used.add(y)
        stats[d, r[0]] += 1
        if r[0] == 'prime':
            factor(f, r, Q, avoid(y[0], d), next(polys))
        else:
            assert not f and r in [['pass'], ['skip']]
            left.add(y)
    assert not list(polys) and used == gs
    return left


def target():
    parts = [rows('delta.m%d.337%s' % (d, end))
             for d in (8, 9) for end in ('', '.dual')]
    ct, hist = Counter(), Counter()
    for row, a, b, c, d in zip(ledgers('delta'), *parts,
                                strict=True):
        k, arcs, records = row
        gs = {y for h, l, y in records if not l}
        first = stage(8, k, a, b, gs, ct)
        left = stage(9, k, c, d, first, ct)
        for part in closer({v: v not in left for v in gs}):
            hist[sum(v not in left for v in part)] += 1
    assert ct == {(8, 'prime'): 4890, (8, 'pass'): 660,
                  (8, 'skip'): 3, (9, 'prime'): 593, (9, 'pass'): 70}
    assert hist == {1: 6, 2: 58, 3: 1787}
    print('PASS exclusions and automorphism triples', ct, hist,
          flush=True)


if __name__ == '__main__':
    sources()
    if '--top-only' not in sys.argv:
        sp.run([sys.executable, '-B', 'six/check.py'], check=True)
    orders.proof()
    class_sizes = []
    for t in range(1, 504):
        if t == min(a[t] for a in conjugators()):
            class_sizes.append(504//len(filters(t)))
    assert sorted(class_sizes) == [56]*4+[63]+[72]*3
    forms()
    controls()
    target()
    pass
