"""Audit the A6 transcripts.  Do not rebuild large Fox matrices."""
from collections import Counter, defaultdict
from functools import lru_cache
from hashlib import sha256
from itertools import combinations
from pathlib import Path
import json
import os
import re
import subprocess as sp
import sys

assert __debug__ and sys.dont_write_bytecode
os.chdir(Path(__file__).resolve().parent)
sys.path.extend(['seven', 'seven/affine/base'])
from extension import G, center, solve
from parser import read, double
from orbits import classify
import orders
import spinaudit
from subspace import factor, weighted, w

fields = [241, 601, 1201, 1801]
more = [521]+fields+[103, 29, 13, 7]
triples = [frozenset([0, *v]) for v in combinations(range(1, 6), 2)]
points = frozenset(range(6))


def lines(name):
    with open(name) as h:
        yield from map(json.loads, h)


def raw():
    def sections(name):
        with open(name) as h:
            for row in h:
                t, k, n = row.split()
                assert t == 'K'
                terms = set()
                for line in h:
                    if line.startswith('D '):
                        _, j, m, size = line.split()
                        assert int(size) == len(terms)
                        assert j == k and int(m) >= 0
                        break
                    assert line.startswith('R ')
                    assert line not in terms
                    terms.add(line)
                else:
                    raise AssertionError(k)
                yield (k, int(n)), terms

    data = Path('delta.in').read_bytes().splitlines()
    sub = Path('back.in').read_bytes().splitlines()
    assert sub == data[1184:][::-1]
    front = list(sections('front.rep'))
    back = list(sections('back.rep'))
    assert len(front) == 1184 and len(back) == 4000
    for x, y in zip(front+back[::-1], sections('delta.rep'),
                    strict=True):
        assert x == y
    print('PASS two primary parts and reconstructed ledger')


def inputs(tag):
    src = Path(tag+'.in')
    assert src.read_bytes() == (Path('seven')/src).read_bytes()
    dual = 'deltaB.dual' if tag == 'delta' else 'controls.dual'
    with open(dual) as h:
        for row, r in zip(read(tag+'.rep', tag), h, strict=True):
            k, a, terms = row
            head, *rest = r.strip().split(' | ')
            assert head == k+' '+str(len(terms))
            colors = sorted(tuple(map(int, t.split())) for t in rest)
            assert colors == sorted(g for _, _, g in terms)
            assert len(set(colors)) == len(colors)
            yield row


@lru_cache(maxsize=None)
def avoid(u, d, p):
    x = G[u]
    if d == 9:
        y = [frozenset(x[i] for i in b) for b in triples]
        x = [triples.index(z if 0 in z else points-z) for z in y]
    assert sorted(x) == list(range(d+1))
    v = weighted(x, [1]*(d+1), p)
    return w.exact(v, [1, p-1])


def controls(c):
    ct = Counter()
    rows = lines('controls.sieve')
    spin = lines('controls.spin')
    ten = lines('controls.ten')
    for (k, ar, data), (j, r) in zip(inputs('controls'), rows,
                                     strict=True):
        assert k == j
        ct['knots'] += 1
        for (_, _, g), rec in zip(data, r, strict=True):
            y, L, (test, poly) = rec
            assert tuple(y) == g and L == [0, 0]
            assert test in [['pass'], ['skip']] and not poly
            a, z = double(ar, g)
            assert solve(c, a, z)[1] == (0, 0)
            ct['five', test[0]] += 1
            assert next(spin) == [k, y, [[241, ['pass'], []]]]
            l, t, (p, code) = next(ten)
            assert l == k and t == y and p == 521
            assert code in [['pass'], ['skip']]
            ct['ten', code[0]] += 1
    assert not list(spin) and not list(ten)
    assert ct == {'knots': 27, ('five', 'pass'): 42580,
                  ('five', 'skip'): 4, ('ten', 'pass'): 42580,
                  ('ten', 'skip'): 4}
    print('PASS 42584 doubled controls', ct, flush=True)
    supplements()


def supplements():
    slots = [3, 7, 10, 14, 15, 20, 32, 35, 41, 43, 54]
    trials = more[1:]+fields[1:]
    skips = [4]*6+[1416, 41648]+[0]*3
    for j, (i, p, n) in enumerate(zip(slots, trials, skips,
                                      strict=True)):
        rows = Path('allcal_%d.log' % i).read_text().splitlines()
        assert rows[-1] == 'RUN_DONE'
        assert rows[-2].startswith('PASS %d %d Counter(' % (j, p))
        assert re.fullmatch('[0-9a-f]{64}', rows[-2].split()[-1])
        z = dict(re.findall(r"'(\w+)': (\d+)", rows[-2]))
        spec = {'pass': str(42584-n)}
        if n:
            spec['skip'] = str(n)
        assert z == spec
    print('PASS 11 field-control receipts', flush=True)


def stage(c):
    again = {(k, tuple(g)): h
             for k, g, h in lines('independent.rows')}
    assert len(again) == 4212
    counts = Counter()
    remain = set()
    records = lines('delta.sieve')
    for (k, a, data), (name, r) in zip(inputs('delta'), records,
                                        strict=True):
        assert k == name
        counts['knots'] += 1
        it = iter(r)
        for order, lam, g in data:
            if order != 360:
                assert 1 < order < 360
                counts['proper'] += 1
                continue
            y, u, t = next(it)
            assert tuple(y) == g
            if lam:
                assert u == [lam, None] and t is None
                counts['longitude'] += 1
                continue
            assert u == list(solve(c, a, g)[1]) and u[0] == 0
            if u[1]:
                assert t is None
                counts['central'] += 1
                continue
            test, v = t
            if test[0] != 'prime':
                assert test in [['skip'], ['pass']] and not v
                remain.add((k, g))
                counts[test[0]] += 1
            else:
                q = avoid(g[0], 5, 521)
                factor(v, test, 521, q, again.pop((k, g)))
                counts['five'] += 1
        assert not list(it)
    assert not again and len(remain) == 804
    assert counts == dict(knots=5184, proper=37216, longitude=75228,
                          central=19300, five=4212, skip=30, **{
                              'pass': 774})
    print('PASS A6', counts, flush=True)
    return remain

def finish(todo, spin):
    counts = Counter()
    out = set()
    if spin:
        again = {(k, tuple(g), p): u
                 for k, g, p, u in lines('spincheck.rows')}
        assert len(again) == 768
    fields_now = fields if spin else more
    src = 'delta.spin' if spin else 'delta.ten'
    for k, y, rows in lines(src):
        g = tuple(y)
        todo.remove((k, g))
        assert rows and len(rows) <= len(fields_now)
        for j, row in enumerate(rows):
            p, test, *polys = row
            assert p == fields_now[j]
            if test[0] != 'prime':
                assert test in [['pass'], ['skip']]
                assert polys == ([[]] if spin else [])
                continue
            assert j == len(rows)-1
            if spin:
                v, = polys
                q = spinaudit.avoid(p, g[0])
                h = again.pop((k, g, p))
            else:
                v, h = polys
                q = avoid(g[0], 9, p)
            factor(v, test, p, q, h)
            counts[p] += 1
            break
        else:
            assert len(rows) == len(fields_now)
            out.add((k, g))
    assert not todo
    if spin:
        assert not again and len(out) == 36
        assert counts == {241: 500, 601: 186, 1201: 62, 1801: 20}
    else:
        assert counts == {521: 12, 241: 2} and len(out) == 22
    print('PASS', src, counts, 'left', len(out), flush=True)
    return out


def settle(live):
    t, pool = defaultdict(set), defaultdict(set)
    for k, g in live:
        t[k].add(g)
    for k, terms in lines('delta.sieve'):
        if k in t:
            pool[k] = {tuple(g) for g, _, _ in terms}
    final = classify(pool, t)
    z = Counter(k for k, _ in final)
    assert z == {'19nh_000122860': 12, '19nh_000040559': 4}
    exc = Path('seven/residual.txt').read_text().splitlines()
    assert len(set(exc)) == 7 and set(z) < set(exc)
    print('PASS final inner orbits', z, flush=True)


def main():
    for s in Path('SHA256SUMS').read_text().splitlines():
        h, name = s.split('  ', 1)
        with Path(name).open('rb') as f:
            v = sha256()
            while chunk := f.read(1 << 20):
                v.update(chunk)
            assert v.hexdigest() == h
    if '--top-only' not in sys.argv:
        sp.run([sys.executable, '-B', 'seven/check.py'], check=True)
    for p in more:
        assert all(p % d for d in range(2, int(p**0.5)+1))
    orders.proof()
    raw()
    c = center()
    controls(c)
    settle(finish(finish(stage(c), True), False))
    pass


if __name__ == '__main__':
    main()
