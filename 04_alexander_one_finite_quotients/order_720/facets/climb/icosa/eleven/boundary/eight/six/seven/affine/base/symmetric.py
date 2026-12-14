"""Conditional S5 quotient test and its geometric controls."""
from collections import Counter
from pathlib import Path
import json
import sys
from tetscan import launch, decode, fox
from witness import obstruction
from central import lift, M, norm, I, period, standard, scale

D = Path('out')


def read(path, tag):
    lines = open(path)
    for row in open(D/(tag+'.in')):
        k, arcs = decode(row)
        h, name, n = next(lines).split()
        assert (h, name, int(n)) == ('K', k, len(arcs))
        items = set()
        for s in lines:
            t, *r = s.split()
            if t == 'D':
                assert r[0] == k and len(items) == int(r[-1])
                break
            assert t == 'R'
            order, lam, *g = map(int, r)
            assert len(g) == len(arcs)
            u = (order, lam, tuple(g))
            assert u not in items
            items.add(u)
        yield k, arcs, sorted(items)
    assert not lines.read()


def classify(p, arcs, v):
    order, lam, g = v
    t = lift(arcs, g)
    assert norm(t) == M[lam]
    if lam:
        return ['longitude', order, lam]
    if t != I:
        assert t == scale(I, -1)
        return ['central', order, list(t)]
    poly = fox(p, arcs, [standard(j) for j in g], 4)
    bad = obstruction(poly, period(g[0]))
    status = 'prime' if bad else ('zero' if bad is None else 'live')
    return [status, order, poly, bad]


def double(arcs, g):
    n = len(arcs)
    a = [(h or n, s) for h, s in arcs]
    b = [(2*n-(h or n), -s) for h, s in reversed(arcs)]
    return a+b, g+g[:1]+g[:0:-1]


def controls(p):
    counts = Counter()
    extension = Counter()
    for tag in ['controls', 'supp']:
        for line in open(D / (tag+'.in')):
            k, arcs = decode(line)
            z = fox(p, arcs, [[1]]*len(arcs), 1)
            flag = obstruction(z, 1)
            if k != 'trefoil':
                assert not flag and flag is not None
                counts['ordinary'] += 1
            else:
                assert flag
                counts['positive'] += 1
    for k, arcs, items in read(D/'controls.rep', 'controls'):
        for v in items:
            ans = classify(p, arcs, v)
            counts[ans[0]] += 1
            w, g = double(arcs, v[-1])
            res = classify(p, w, (v[0], 0, g))
            assert res[0] in ['live', 'zero'], (k, v, res)
            extension[v[0]] += 1
    print('controls', counts, extension)
    assert counts['ordinary'] == 3049 and counts['positive'] == 1
    assert extension[60] and extension[120]


def screen(p, tag):
    total = Counter()
    with open(D / (tag+'.s5.jsonl'), 'x') as out:
        for k, arcs, items in read(D/(tag+'.rep'), tag):
            results = []
            status = set()
            for v in items:
                assert v[0] in (60, 120)
                res = classify(p, arcs, v)
                status.add(res[0])
                results.append([list(v[-1]), res])
                total[res[0]] += 1
            total['knots'] += 1
            total['colors'] += len(items)
            total['none'] += int(not items)
            total['possible'] += int(bool(status & {'live', 'zero'}))
            print(json.dumps([k, results]), file=out)
            if total['knots'] % 250 == 0:
                print(total, flush=True)
    print(total)


if __name__ == '__main__':
    p = launch()
    try:
        if sys.argv[1] == 'controls':
            controls(p)
        else:
            screen(p, sys.argv[1])
    finally:
        p.stdin.close()
        assert not p.wait()
