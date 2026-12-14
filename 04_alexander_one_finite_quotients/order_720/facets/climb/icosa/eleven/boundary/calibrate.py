"""Test every recorded double and cyclic control on Linux."""
from eval3 import actions, BASE, word, double, applicable, targets
from collections import Counter
import hashlib
import sys
import json

FILES = {'s5': BASE/'out/controls.rep',
         'g7': BASE.parent.parent/'controls.rep',
         'a6': BASE.parent.parent.parent/'controls.rep'}


def cyclic():
    d = {}
    for s in ('controls', 'supp'):
        d.update(json.load(open(BASE/'kit'/(s+'.json'))))
    assert len(d) == 3049
    for row in open('eight/original.in'):
        name, n, *coeff = row.split()
        path, t = word(d.pop(name))
        assert len(t) == int(n) and t == list(map(int, coeff))
        yield name, path, t
    assert not d


def nonconstant(k):
    cal = json.load(open('calpd.json'))
    for row in open(FILES[k]):
        h, *w = row.split()
        if h == 'K':
            name, n = w
            path, t = word(cal.pop(name))
            assert len(t) == int(n)
        elif h == 'R':
            colors = list(map(int, w[2:]))
            assert len(colors) == len(t) and len(set(colors)) > 1
            yield name, *double(path, t, colors)
        else:
            assert h == 'D'
    assert not cal


def controls(obj, which):
    for tag, action in obj.items():
        if tag not in which:
            continue
        ids = list(action.rows)
        counts = Counter()
        h = hashlib.sha256()

        def test(name, path, t, v):
            z = action.evaluate(path, t, v)
            assert z == 0, (tag, name, v, z)
            line = json.dumps([tag, name, v, z], separators=(',', ':'))
            h.update((line+'\n').encode())

        from eval3 import ID
        k = ID[tag]
        for j, (name, path, t) in enumerate(cyclic()):
            # Indices of projective elements precede any double lift.
            if tag in ('s', 'v'):
                g = (j % (len(ids)//2-1))+1
            else:
                g = ids[1+j % (len(ids)-1)]
            test(name, path, t, [g]*len(t))
            counts['cyclic'] += 1
        print('CYCLIC', tag, counts['cyclic'], flush=True)
        for name, path, t, v in nonconstant(k):
            if not applicable(tag, k, v):
                continue
            test(name, path, t, v)
            counts['double'] += 1
            if not counts['double'] % 4000:
                print('CONTROL', tag, counts['double'], flush=True)
        print('PASS', tag, counts['cyclic'], counts['double'],
              h.hexdigest(), flush=True)


def screen(obj):
    with open('values.jsonl', 'x') as h:
        for j, k, name, path, t, v in targets():
            scores = {tag: a.evaluate(path, t, v) for tag, a in
                      obj.items() if applicable(tag, k, v)}
            print(j, k, name, scores, flush=True)
            print(json.dumps([j, k, name, scores],
                             separators=(',', ':')), file=h)


if __name__ == '__main__':
    obj = actions()
    which = sys.argv[1] if len(sys.argv) > 1 else 'apqsv'
    controls(obj, which)
    if len(sys.argv) == 1 or which == 'screen':
        screen(obj)
