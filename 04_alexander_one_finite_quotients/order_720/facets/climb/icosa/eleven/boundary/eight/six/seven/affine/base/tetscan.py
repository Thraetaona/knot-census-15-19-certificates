"""Check lifts of all F4 lines. Never exclude on a zero pencil."""
from collections import Counter
from pathlib import Path
import json
import subprocess
import sys
from tetra import tetra, I
from witness import obstruction

D = Path('out')


def launch():
    return subprocess.Popen(['./pencil'], stdin=subprocess.PIPE,
                            stdout=subprocess.PIPE, text=True)


def fox(p, arcs, mat, d):
    vals = ['x', str(len(arcs)), str(d)]
    vals += [str(s*(k+1)) for k, s in arcs]
    vals += [str(v) for row in mat for v in row]
    p.stdin.write(' '.join(vals)+'\n')
    p.stdin.flush()
    tokens = p.stdout.readline().split()
    assert tokens[0] == 'x'
    a = list(map(int, tokens[1:]))
    assert len(a) == d*(len(arcs)-1)+1
    return a


def decode(s):
    k, n, *r = s.split()
    assert len(r) == int(n)
    return k, [(abs(int(x))-1, -1 if int(x)<0 else 1) for x in r]


def evaluate(p, tag, out, shard=0, n=1):
    ct = Counter()
    for i, line in enumerate(open(D / (tag+'.in'))):
        if i % n != shard:
            continue
        k, arcs = decode(line)
        d, seq = tetra(arcs)
        rows = []
        num = 0
        for word, ok, a in seq:
            if ok:
                poly = fox(p, arcs, a, 2)
                fail = obstruction(poly, 3)
                ct['zeros'] += int(fail is None)
                ct['norm'] += int(bool(fail))
                num += int(not fail)
            else:
                ct['peripheral'] += 1
                poly = fail = None
            rows.append([word, ok, poly, fail])
        ct['knots'] += 1
        ct['lines'] += len(seq)
        ct['active'] += int(bool(seq))
        if seq and not num:
            print('FAILS', k, d, flush=True)
            ct['obstruction'] += 1
        print(json.dumps([k, d, num, rows]), file=out, flush=True)
        if ct['knots'] % 500 == 0:
            print(ct, flush=True)
    print(ct)


if __name__ == '__main__':
    assert __debug__ and sys.dont_write_bytecode
    tag = sys.argv[1]
    ix, m = map(int, sys.argv[2:])
    p = launch()
    f = D / (tag+'.tetra.'+str(ix)+'.jsonl')
    try:
        with open(f, 'x') as out:
            evaluate(p, tag, out, ix, m)
    finally:
        p.stdin.close()
        assert not p.wait()
