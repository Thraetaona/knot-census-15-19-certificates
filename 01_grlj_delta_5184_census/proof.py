"""Full lattice replay and short evaluating pairs."""
from pathlib import Path
import sys
from math import gcd
from hashlib import sha256
import gzip
import json
import struct

src = Path(__file__).resolve().parent / 'strata'
sys.path.insert(0, str(src))
sys.path.insert(0, str(src / 'grlj'))
# The closure format is unchanged.  All three consumers share
# one dynamic sparse pivot rule for exact integer kernels.
import lattice
import stable
lattice.kernel = stable.kernel
from pairing import Closure, pairing
from lattice import Binary, mask, support, kernel, apply, dot
from identity import actual, witness, systems, combine, reduce_pair


def rank(matrix):
    # Fraction-free rational rank of the integer pairing.
    basis = {}
    for row in matrix:
        v = list(row)
        for i, t in enumerate(v):
            a = v[i]
            if not a:
                continue
            if i not in basis:
                basis[i] = v
                break
            b = basis[i]
            v = [x*b[i]-a*y for x, y in zip(v, b)]
            d = gcd(*v)
            if d > 1:
                v = [x//d for x in v]
    return len(basis)


def full(c):
    result = pairing(c, extra=True)
    result['r'] = rank(result['matrix'])
    return result


def summary(calc):
    return {k: v for k, v in calc.items()
            if k not in ['matrix', 'relations', 'src', 'dual']}


def pack(v):
    return [[i, str(a)] for i, a in sorted(v.items()) if a]


def pair(c, calc):
    target = calc['delta']
    if not target:
        return None
    mat, gs = calc['matrix'], calc['dual']
    plus = systems(c)[0]
    lifts = [v for v in kernel(plus) if actual(v, c.gr)]
    assert calc['src'] == [actual(v, c.gr) for v in lifts]

    def result(left, right):
        a = actual(left, c.gr)
        b = {i: -x for i, x in left.items() if c.gr[i][0] != 0}
        return dict(w=pack(a), b=pack(b), g=pack(right),
                    p=witness(c, a))

    vectors = []
    for mult, masks in [(1, calc['relations']),
                        (2, [1 << i for i in range(len(lifts))])]:
        for v in masks:
            ids = list(support(v))
            z = combine(lifts, ids, mult)
            for j, g in enumerate(gs):
                a = mult*sum(mat[i][j] for i in ids)
                if abs(a) == target:
                    return result(z, g)
            vectors.append(z)
    d, a, g = reduce_pair(c, vectors, list(gs))
    assert d == target
    return result(a, g)


def certify(c, calc, packet):
    def unpack(data, ids):
        z = {i: int(x) for i, x in data}
        assert pack(z) == data and z.keys() <= set(ids)
        return z

    val = calc['delta']
    if not val:
        assert packet is None
        return
    v = unpack(packet['w'], c.group(0, 1))
    b = unpack(packet['b'], c.group(-3, -3))
    g = unpack(packet['g'], c.group(0, -1))
    assert not apply(v, c.d)
    assert apply(v, c.e) == apply(b, c.d)
    h = packet['p']
    assert h == sorted(set(h)) and set(h) <= set(c.group(1, 1))
    assert c.sq(v) == mask(apply({i: 1 for i in h}, c.d))
    assert not any(dot(g, c.d[i]) for i in c.group(-1, -1))
    for u in kernel({i: c.d[i] for i in c.group(2, 3)}):
        assert dot(g, apply(u, c.e)) == 0
    assert abs(dot(g, apply(v, c.x))) == val


def diagram(pd, order, side):
    assert sorted(order) == list(range(len(pd)))
    rows = [pd[i] for i in order]
    if side:
        rows = [r[1:]+r[:1] for r in rows]
    a = [v for r in rows for v in r]
    assert sorted(a) == [1+i//2 for i in range(4*len(pd))]
    mate = {}
    seen = {}
    for i, v in enumerate(a):
        if v in seen:
            h = seen[v]
            mate[h], mate[i] = i, h
        seen[v] = i
    inc, marks = set(), set()
    j = 0
    for t in range(len(pd)*2):
        assert j not in inc and j ^ 2 not in inc
        inc.add(j)
        if t % 2:
            marks.add(a[j])
        j = mate[j ^ 2]
    assert j == 0
    neg = sum((i in inc) == (i+1 in inc)
              for i in range(0, len(a), 4))
    return rows, neg, next(v for v in rows[-1] if v in marks)


def write_record(f, record, data):
    z = json.dumps(record, separators=(',', ':')).encode()
    f.write(struct.pack('<II', len(z), len(data)))
    f.write(z)
    f.write(data)


def read_record(f):
    i, j = struct.unpack('<II', f.read(8))
    x = json.loads(f.read(i))
    data = gzip.decompress(f.read(j))
    assert sha256(data).hexdigest() == x['sha']
    return x, data
