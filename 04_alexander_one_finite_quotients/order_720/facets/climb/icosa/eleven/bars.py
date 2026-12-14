"""Transfer to C5 for the 24 surviving projective maps."""
from pathlib import Path
from itertools import product
from hashlib import sha256
import sys
import json
import os
from f11 import order, power

HERE = Path(__file__).resolve().parent
B = HERE/'boundary'
if not B.is_dir():
    B = HERE.parent/'boundary'
sys.path.insert(0, str(B))
from eval3 import Action, double, word, ID, setup

ID['t'] = 'g11'
ROOT = B/'eight/six/seven/affine/base/kit'


def action():
    v = next(g for g in range(1, 660) if order(g) == 5)
    h = [power(v, a) for a in range(5)]
    f = [a*((b+c)//5) for a, b, c in product(range(5), repeat=3)]
    print('GROUP', h, flush=True)
    return Action('t', h, f)


def control():
    pd = {}
    for f in ('controls', 'supp'):
        pd.update(json.load(open(ROOT/(f+'.json'))))
    for j, row in enumerate(open('original.in')):
        k, n, *a = row.split()
        path, t = word(pd.pop(k))
        assert t == list(map(int, a))
        yield k, path, t, [1+j % 659]*len(t)
    assert not pd
    cal = json.load(open(B/'calpd.json'))
    for raw in open('controls.ord'):
        w, *r = raw.split()
        if w == 'K':
            k, n = r
            path, t = word(cal.pop(k))
            assert len(t) == int(n)
        if w == 'R':
            v = list(map(int, r[2:]))
            yield k, *double(path, t, v)
    assert not cal


def calibrate(obj, full):
    h = sha256()
    n = 0
    for k, path, t, v in control():
        if full or not n % 401:
            assert obj.evaluate(path, t, v) == 0
        row = json.dumps([k, v, 0], separators=(',', ':'))
        h.update((row+'\n').encode())
        n += 1
        if full and not n % 4000:
            print('CONTROL', n, flush=True)
    assert n == 29683
    return str(n)+' '+h.hexdigest()


def evaluate(obj, k, v):
    if not hasattr(evaluate, 'pd'):
        rows = json.load(open(ROOT/'unknown_census_11383.json'))
        evaluate.pd = {a[0]: a[-1] for a in rows['rows']}
    return obj.evaluate(*word(evaluate.pd[k]), v)


if __name__ == '__main__':
    os.chdir(HERE)
    obj = action()
    print('PASS', calibrate(obj, True), flush=True)
    with open('bars.jsonl', 'x') as o:
        for k, z in map(json.loads, open('delta.m12.241')):
            for v, status, _ in z:
                if status[0] == 'prime':
                    continue
                x = evaluate(obj, k, v)
                print(json.dumps([k, v, x]), file=o)
                print('BAR', k, v[0], x, flush=True)
