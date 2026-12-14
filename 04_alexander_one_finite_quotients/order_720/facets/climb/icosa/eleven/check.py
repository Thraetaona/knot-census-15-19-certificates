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
import f11
from f11 import P, G, lift, one
import ind
from inverse import G as G2, canonical, conjugators, filters
from inverse import signed, peripheral, L
import bars
import rigidity
import orders

assert __debug__ and sys.dont_write_bytecode
os.chdir(Path(__file__).resolve().parent)
CHAIN = 'boundary/eight/six/seven'
sys.path.extend([CHAIN, CHAIN+'/affine/base'])
from subspace import weighted, w, factor, rank
from arcs import line

M, INV = bars.setup('t')[1:]
ROOT = CHAIN+'/affine/base/kit/'
DIMS = (2, 3, 4, 5, 6, 7, 8, 11, 12)


def name(tag, d):
    return tag+'.m%d.%d' % (d, 11 if d < 11 else 241)


def rows(name):
    with open(name) as f:
        yield from map(json.loads, f)


def sources():
    for s in Path('SHA256SUMS').read_text().splitlines():
        h, name = s.split('  ', 1)
        with open(name, 'rb') as f:
            assert hashlib.file_digest(f, 'sha256').hexdigest() == h
    for k in ['delta.in', 'controls.in']:
        ref = Path('boundary/eight', k)
        assert Path(k).read_bytes() == ref.read_bytes()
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
    assert all(241 % i for i in range(2, 16))
    print('PASS sources and manifest', flush=True)


def forms():
    assert P == G2 and L == f11.M
    for d in DIMS:
        p, mod = (11, f11) if d < 11 else (241, ind)
        v = mod.gram(d, p)
        g = [v[i:i+d] for i in range(0, len(v), d)]
        assert rank(g, p) == d
        for x in ((1, 1, 0, 1), (0, 10, 1, 0)):
            z = mod.image(x, d, p)
            a = [z[i:i+d] for i in range(0, len(z), d)]
            for i in range(d):
                for j in range(d):
                    b = sum(a[r][i]*g[r][s]*a[s][j]
                            for r in range(d) for s in range(d))
                    assert b % p == g[i][j]
    print('PASS invariant forms on both generators', flush=True)


def size(gs):
    s = {0}
    q = [0]
    for x in dict.fromkeys(gs):
        if x in s:
            continue
        # Close under every generator used so far.
        j = gs.index(x)
        for v in q:
            for a in gs[:j+1]:
                h = M[v][a]
                if h not in s:
                    s.add(h)
                    if len(s) > 330:
                        return 660
                    q.append(h)
    return len(s)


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
    b = read(tag+'.ord', tag)
    c = read('controls.rep', tag) if tag == 'controls' else None
    totals = [s.split() for s in open(tag+'.gpu') if s[0] == 'D']
    stats, widths = Counter(), Counter()
    for u, v, plan, d in zip(a, b, plans, totals, strict=True):
        assert u == v
        if c is not None:
            assert next(c) == u
        k, arcs, records = u
        key, n, *seeds = plan.split()
        assert key == k == d[1] and int(n) == len(seeds)
        generation(arcs, list(map(int, seeds)))
        widths[len(seeds)] += 1
        reps = set()
        hit = 7
        for h, l, gs in records:
            assert len(set(gs)) > 1 and size(gs) == h
            assert l == longitude(arcs, gs)
            assert canonical(gs) == gs and gs not in reps
            reps.add(gs)
            f = filters(gs[0])
            stabilizer = sum(all(r[x] == x for x in gs) for r in f)
            assert not len(f) % stabilizer
            hit += len(f)//stabilizer
            if tag == 'delta':
                assert h in [60, 660] and stabilizer == 1
                stats[h] += 1
        trials = sum(i**(len(seeds)-1) for i in class_sizes)
        assert [trials, hit, len(reps)] == list(map(int, d[2:]))
        stats['assignments'] += trials
        stats['maps'] += len(reps)
        yield u
    if tag == 'delta':
        assert widths == {3: 1039, 4: 3981, 5: 164}
        assert stats == {'assignments': 184717349766,
                         'maps': 103430, 60: 37216, 660: 66214}
    else:
        assert not list(c)
        assert widths == {2: 3, 3: 8, 4: 14, 5: 2}
        assert stats == {'assignments': 1980764869, 'maps': 26634}
    print('PASS two ledgers', tag, stats, flush=True)


def arcints(a):
    return [s*(j+1) for j, s in a]


def center(a, g):
    v, z = lift(a, g)
    t = arcints(a)
    signed_ids = signed(g, t)
    assert [L[i][1] for i in signed_ids] == v
    assert L[peripheral(signed_ids, t)][1] == z
    assert z in (one, f11.opp(one))
    return z == one


def controls():
    for tag in ['original', 'controls']:
        base = name(tag, 2)+'.full'
        v = Path(base).read_bytes()
        for d in DIMS:
            assert Path(name(tag, d)+'.full').read_bytes() == v
        ct = 0
        if tag == 'original':
            source = ((k, a, []) for k, a in map(
                decode, open('original.in')))
        else:
            source = ledgers('controls')
        for i, (row, x) in enumerate(zip(source, rows(base),
                                         strict=True)):
            k, a, data = row
            assert x[0] == k
            if tag == 'original':
                gs = [(i % 659+1,)*len(a)]
            else:
                gs = [double(a, g)[1] for h, l, g in data]
                a, _ = double(a, (0,)*len(a))
            for g, record in zip(gs, x[1], strict=True):
                assert record == [list(g), ['pass'], []]
                assert not longitude(a, g) and center(a, g)
                ct += 1
        assert ct == (3049 if tag == 'original' else 26634)
        print('PASS controls', tag, ct, flush=True)


@lru_cache(None)
def avoid(t, d):
    a, b, c, e = G[t]
    if d < 11:
        u = (a+e) % 11
        seq = [2, u]
        while len(seq) < d:
            seq.append((u*seq[-1]-seq[-2]) % 11)
        w.P = 11
        f = [1, 10] if d % 2 else [1]
        for i in range(d-1, 0, -2):
            f = w.mul(f, [1, -seq[i] % 11, 1])
        return f
    if d == 11:
        return w.exact(weighted(P[t], [1]*12, 241), [1, 240])
    x = [ind.chi(241)[(c*i+e*j) % 11 or (a*i+b*j) % 11]
         for i, j in ind.V]
    return weighted(P[t], x, 241)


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
            p = 11 if d < 11 else 241
            factor(f, r, p, avoid(y[0], d), next(polys))
        else:
            assert not f and r in [['pass'], ['skip']]
            left.add(y)
    assert not list(polys) and used == gs
    return left


def target():
    parts = [rows(name('delta', d)+end)
             for d in DIMS for end in ('', '.dual')]
    ct, front = Counter(), Counter()
    rem = {}
    for row, *v in zip(ledgers('delta'), *parts, strict=True):
        k, arcs, records = row
        gs = set()
        for h, l, y in records:
            if h < 660:
                continue
            if l:
                front['longitude'] += 1
            elif not center(arcs, y):
                front['central'] += 1
            else:
                gs.add(y)
        for i, d in enumerate(DIMS):
            gs = stage(d, k, *v[2*i:2*i+2], gs, ct)
        for g in gs:
            rem[k, g] = arcints(arcs)
    assert front == {'longitude': 54840, 'central': 5112}
    assert [ct[d, 'prime'] for d in DIMS] == [
        3088, 2290, 538, 236, 52, 24, 8, 2, 0]
    assert [ct[d, 'skip'] for d in DIMS] == [2, 10, 2, 4]+[0]*5
    assert len(rem) == 24
    print('PASS odd factors', front, len(rem), flush=True)
    obj = bars.action()
    source = Path('ebars_4.log').read_text().splitlines()
    assert 'PASS '+bars.calibrate(obj, False) in source
    live = {}
    for i, (k, y, v) in enumerate(rows('bars.jsonl')):
        t = rem.pop((k, tuple(y)))
        assert bars.evaluate(obj, k, y) == v
        if not v:
            live[i] = (k, t, y)
    assert not rem and list(live) == list(range(8))+list(range(12, 16))
    print('PASS transfer evaluations', flush=True)
    rigidity.audit(live)
    last = [k for i, (k, _, _) in live.items() if i >= 8]
    assert last == ['19nh_000122860']*4
    print('PASS residual PSL11 classes', last, flush=True)


if __name__ == '__main__':
    sources()
    if '--top-only' not in sys.argv:
        sp.run([sys.executable, '-B', 'boundary/check.py'], check=True)
    orders.proof()
    class_sizes = []
    for t in range(1, 660):
        if t == min(a[t] for a in conjugators()):
            class_sizes.append(660//len(filters(t)))
    assert sorted(class_sizes) == [55, 60, 60, 110, 110, 132, 132]
    forms()
    controls()
    target()
    pass
