from pathlib import Path

D = Path(".")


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


def double(arcs, g):
    n = len(arcs)
    a = [(h or n, s) for h, s in arcs]
    b = [(2*n-(h or n), -s) for h, s in reversed(arcs)]
    return a+b, g+g[:1]+g[:0:-1]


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


