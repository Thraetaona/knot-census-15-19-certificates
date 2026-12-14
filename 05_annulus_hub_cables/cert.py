"""Compute two-sided filtration witnesses with bit-parallel rows."""
import gzip
import sys
import json
from pathlib import Path

ZERO = (0, 0)


def plus(x, y, p):
    a, b = x
    c, d = y
    if p == 2:
        return a ^ c, 0
    return ((a & ~(c|d)) | (c & ~(a|b)) | (b & d),
            (b & ~(c|d)) | (d & ~(a|b)) | (a & c))


def times(x, a, p):
    if a % p == 0:
        return ZERO
    return x if a % p == 1 else x[::-1]


def dot(x, y, p):
    a, b = x
    c, d = y
    return (((a&c) | (b&d)).bit_count()
            - ((a&d) | (b&c)).bit_count()) % p


def seed(j, a, p):
    return times((1 << j, 0), a, p)


def entry(x, j):
    return ((x[0] >> j) & 1) - ((x[1] >> j) & 1)


def pivot(x):
    n = x[0] | x[1]
    assert n
    return (n & -n).bit_length()-1


def load(src, p):
    assert p in (2, 3)
    n, m = map(int, next(src).split())
    v = [tuple(map(int, next(src).split())) for _ in range(n)]
    assert len(v) == n
    ids = [[], []]
    phase = set()
    for i, (h, q, a) in enumerate(v):
        assert h in [-1, 0] and (h == 0 or a == 0)
        ids[h+1].append(i)
        if a:
            assert a in ([9] if p == 2 else [1, 2, 3, 6])
            phase.add(a in [3, 6])
    assert len(phase) == 1
    ids[1].sort(key=lambda i:(v[i][1],i))
    col = {j:i for i,j in enumerate(ids[1])}
    ords = {j:i for i,j in enumerate(ids[0])}
    q = [v[j][1] for j in ids[1]]
    alpha = ZERO
    for i, j in enumerate(ids[1]):
        a = v[j][2]
        a = a//9 if p == 2 else a//3 if a>=3 else a
        alpha = plus(alpha, seed(i, a, p), p)
    rows = [ZERO]*len(ids[0])
    last = (-1,-1)
    for _ in range(m):
        i, j, a = map(int,next(src).split())
        assert last < (i,j)
        last = (i,j)
        assert v[i][0] == -1 and v[j][0] == 0
        assert (v[j][1]-v[i][1])%2 == 0 and v[i][1]<=v[j][1]
        assert a in ([9] if p == 2 else [1, 2])
        b = ords[i]
        if a == 2:
            rows[b] = rows[b][0], rows[b][1] | (1 << col[j])
        else:
            rows[b] = rows[b][0] | (1 << col[j]), rows[b][1]
    assert next(src, None) is None
    return rows, alpha, q, ids, m


def solve(data,p):
    rows, alpha, q, ids, m = data
    basis = {}

    def reduce(x,w):
        while x != ZERO:
            i = pivot(x)
            if i not in basis:
                break
            b, v = basis[i]
            z = -entry(x,i)
            x = plus(x,times(b,z,p),p)
            w = plus(w,times(v,z,p),p)
        return x,w

    order = sorted(range(len(rows)), key=lambda j:
                   (rows[j][0]|rows[j][1]).bit_count())
    for j in order:
        x,w = reduce(rows[j], seed(j,1,p))
        if x == ZERO:
            continue
        i = pivot(x)
        z = entry(x,i)
        basis[i] = times(x,z,p), times(w,z,p)
    x,w = reduce(alpha,ZERO)
    assert x != ZERO
    i = pivot(x)
    g = seed(i,entry(x,i),p)
    for j in sorted(basis, reverse=True):
        if j<i:
            z = -dot(basis[j][0],g,p)
            g = plus(g,seed(j,z,p),p)
    assert dot(alpha,g,p)==1
    assert not any(dot(row,g,p) for row in rows)
    y = alpha
    for j,r in enumerate(rows):
        y = plus(y,times(r,entry(w,j),p),p)
    assert x == y
    assert max(a for j,a in enumerate(q) if entry(g,j)) == q[i]

    def sparse(u,arr):
        return sorted([[v,entry(u,j)%p] for j,v in enumerate(arr)
                       if entry(u,j)])

    return dict(p=p,s=q[i]+1,w=sparse(w,ids[0]),g=sparse(g,ids[1]),
                dims=list(map(len,ids)),entries=m)


def verify(data,rec):
    rows, alpha, q, ids, m = data
    p = rec['p']
    assert rec['dims'] == list(map(len,ids))
    assert rec['entries'] == m

    def vector(r, pool):
        vec = ZERO
        index = {j:i for i,j in enumerate(pool)}
        last = -1
        for j, a in r:
            assert type(j) is int and type(a) is int
            assert j>last and 0<a<p
            last = j
            vec = plus(vec,seed(index[j],a,p),p)
        return vec

    w = vector(rec['w'],ids[0])
    g = vector(rec['g'],ids[1])
    assert dot(alpha,g,p)==1
    x = alpha
    for j,r in enumerate(rows):
        assert dot(r,g,p)==0
        x = plus(x,times(r,entry(w,j),p),p)
    t = rec['s']-1
    assert min(a for j,a in enumerate(q) if entry(x,j))==t
    assert max(a for j,a in enumerate(q) if entry(g,j))==t


def produce(file):
    name = str(file)
    p = int(name.split('.')[-2])
    with file.open('rb') as src:
        data = load(src,p)
    rec = solve(data,p)
    verify(data,rec)
    print(name,'s',rec['s'],rec['dims'],rec['entries'],
          len(rec['w']),len(rec['g']),flush=True)
    path = file.with_suffix('.cert')
    path.write_text(json.dumps(rec,separators=(',',':')))
    import shutil
    with file.open('rb') as src, open(name+'.gz','wb') as dst:
        with gzip.GzipFile(fileobj=dst,filename='',
                           mode='wb',mtime=0,compresslevel=3) as gz:
            shutil.copyfileobj(src,gz)


if __name__ == '__main__':
    assert __debug__
    for arg in sys.argv[1:]:
        produce(Path(arg))
