"""Lightweight audit of boundary classes and the combined bound."""
import os
import sys
import hashlib
import json
import subprocess as sp
from collections import Counter, defaultdict
from pathlib import Path
from eval3 import BASE, actions, applicable, targets, setup, ID
from calibrate import nonconstant, cyclic

assert __debug__ and sys.dont_write_bytecode
os.chdir(Path(__file__).resolve().parent)
six = Path('eight/six')
seven = six/'seven'


def rows(path):
    with open(path) as h:
        yield from map(json.loads, h)


def manifest():
    for s in Path('SHA256SUMS').read_text().splitlines():
        h, name = s.split('  ', 1)
        with open(name, 'rb') as f:
            assert hashlib.file_digest(f, 'sha256').hexdigest() == h


def extract():
    a = []
    for k, y, v in rows(BASE/'out/delta.spin'):
        if v[-1][1][-1][1][0] != 'exclude' and k != '19nh_058143533':
            a.append(['s5', k, y])
    assert len(a) == 14
    b = {}
    for i, k, y, *_ in rows(seven/'tangent.rows'):
        if i in (2, 3, 5):
            assert b.setdefault(i, ['g7', k, y]) == ['g7', k, y]
    a.extend(b[j] for j in (2, 3, 5))
    sys.path.append(str(six))
    from orbits import classify
    kept = defaultdict(set)
    pool = defaultdict(set)
    for k, y, terms in rows(six/'delta.ten'):
        if terms[-1][1][0] != 'prime':
            kept[k].add(tuple(y))
    for k, data in rows(six/'delta.sieve'):
        if k in kept:
            pool[k] = {tuple(y) for y, _, _ in data}
    chosen = set(classify(pool, kept))
    for k, y, terms in rows(six/'delta.ten'):
        if (k, tuple(y)) in chosen:
            a.append(['a6', k, y])
    assert len(chosen) == 16 and len(a) == 33
    assert set(k for _, k, y in a) == set(
        (seven/'residual.txt').read_text().splitlines())
    assert a == json.load(open('start.json'))
    return a


def central():
    e = json.load(open('extensions.json'))
    for t in ['s', 'v']:
        m = setup(t)[1]
        assert e[ID[t]] == [''.join(str(x % 2) for x in r[::2])
                            for r in m[::2]]
        assert all(m[i][1] == m[1][i] == i ^ 1
                   for i in range(len(m)))


def controls(obj):
    # Bind every control and recompute a fixed subsample on each tag.
    rec = {}
    for line in open('run.log'):
        if line.startswith('PASS '):
            _, k, a, b, h = line.split()
            rec[k] = int(a), int(b), h
    counts = dict(a=940, p=6815, q=42584, s=1290, v=42584)
    assert set(rec) == set(counts)
    loops = list(cyclic())
    assert len(loops) == 3049
    d = {}
    for name in ('controls', 'supp'):
        d.update(json.load(open(BASE/'kit'/(name+'.json'))))
    cal = json.load(open('calpd.json'))
    assert len(cal) == 27
    for name, pd in cal.items():
        if name != 'trefoil':
            assert d[name] == pd
    for tag, a in obj.items():
        h = hashlib.sha256()

        def write(name, v):
            line = json.dumps([tag, name, v, 0], separators=(',', ':'))
            h.update((line+'\n').encode())

        k = ID[tag]
        ids = list(a.rows)
        for j, (name, path, t) in enumerate(loops):
            if tag in ('s', 'v'):
                g = 1+j % (len(ids)//2-1)
            else:
                g = ids[1+j % (len(ids)-1)]
            v = [g]*len(t)
            write(name, v)
            if not j % 509:
                assert a.evaluate(path, t, v) == 0
        count = 0
        for name, path, t, v in nonconstant(k):
            if not applicable(tag, k, v):
                continue
            write(name, v)
            if not count % 997:
                assert a.evaluate(path, t, v) == 0
            count += 1
        assert count == counts[tag]
        assert rec[tag] == (3049, count, h.hexdigest())
    print('PASS control ledger', sum(counts.values())+5*3049,
          flush=True)


def screen(obj, source):
    live = []
    counts = Counter()
    arc = {s.split()[0]: list(map(int, s.split()[2:]))
           for s in open('eight/delta.in')}
    for args, data in zip(targets(), rows('values.jsonl'), strict=True):
        j, k, name, path, t, v = args
        assert source[j] == [k, name, v] and arc[name] == t
        result = {tag: a.evaluate(path, t, v) for tag, a in
                  obj.items() if applicable(tag, k, v)}
        assert result and data == [j, k, name, result]
        if any(result.values()):
            counts[k] += 1
        else:
            live.append(j)
    assert counts == dict(s5=9, g7=3, a6=8)
    assert live == [6, 8, 10, 12, 13]+list(range(21, 29))
    names = {source[i][1] for i in live}
    assert names == {'19nh_000122860', '19nh_000642184',
                     '19nh_001064309'}
    print('PASS excluded', counts, 'remaining', sorted(names),
          flush=True)


if __name__ == '__main__':
    manifest()
    if '--top-only' not in sys.argv:
        sp.run([sys.executable, '-B', 'eight/check.py'], check=True)
    source = extract()
    obj = actions()
    central()
    controls(obj)
    screen(obj, source)
    pass
