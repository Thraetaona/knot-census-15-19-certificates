"""Build a zero-framed cable including its orientation."""
from collections import Counter, defaultdict
from itertools import permutations


def cable(pd, anchor=1, framing=0):
    n = len(pd)
    assert n and 1 <= anchor <= 2*n
    nxt = lambda a: a % (2*n)+1
    w = sum(-1 if d == nxt(b) else 1 for a, b, c, d in pd)
    rows = []
    current = 4*n

    def alloc():
        nonlocal current
        a = current
        current += 1
        return a

    def cross(r, flags):
        assert flags[0] != flags[2] and flags[1] != flags[3]
        rows.append([list(r), list(map(int, flags))])

    def edge(a, s):
        return 2*(a-1)+s

    xs = [edge(anchor, i) for i in range(2)]
    for j in range(2*abs(w-framing)):
        ys = [alloc(), alloc()]
        a = [xs[1], xs[0], ys[0], ys[1]]
        b = [j%2, not j%2, not j%2, j%2]
        if w < framing:
            a, b = a[1:]+a[:1], b[1:]+b[:1]
        cross(a, b)
        xs = ys

    def wire(a, s, toward):
        if toward and a == anchor:
            return xs[s]
        return edge(a, s)

    for a, b, c, d in pd:
        assert c == nxt(a) and (b == nxt(d) or d == nxt(b))
        up = d == nxt(b)
        h = [alloc(), alloc()]
        v = [alloc(), alloc()]
        for i in [0, 1]:
            for j in [0, 1]:
                lane = 1-j if up else j
                left = h[i] if j else wire(a, i, True)
                right = wire(c, i, False) if j else h[i]
                low = v[j] if i else wire(b, lane, up)
                high = wire(d, lane, not up) if i else v[j]
                cross([left, low, right, high],
                      [1-i, j, i, 1-j])
    assert current == 2*len(rows)
    return rows


def audit(rows):
    n = len(rows)
    mates = defaultdict(list)
    flags = []
    for i, (row, ins) in enumerate(rows):
        assert len(row) == len(ins) == 4
        assert ins[:2] == [1-x for x in ins[2:]]
        for j, v in enumerate(row):
            mates[v].append(4*i+j)
        flags.extend(ins)
    assert set(mates) == set(range(2*n))
    link = {}
    for a, b in mates.values():
        assert flags[a]+flags[b] == 1
        link[a], link[b] = b, a
    faces = 0
    seen = set()
    for i in range(4*n):
        if i in seen:
            continue
        j = i
        while j not in seen:
            seen.add(j)
            k = link[j]
            j = k//4*4+(k+1)%4
        assert j == i
        faces += 1
    assert faces == n+2
    comp = {}
    size = []
    for i in range(4*n):
        if not flags[i] or i in comp:
            continue
        j, k = i, 0
        while j not in comp:
            assert flags[j]
            comp[j] = comp[j ^ 2] = len(size)
            j = link[j ^ 2]
            k += 1
        assert j == i
        size.append(k)
    assert len(comp) == n*4
    signs = Counter()
    for i, (r, v) in enumerate(rows):
        a, b = comp[4*i], comp[4*i+1]
        signs[min(a, b), max(a, b)] += 1 if v[0] != v[1] else -1
    return size, signs


def prepare(rows):
    # Checkerboard labels.  Crossings join matching colors at
    # oriented smoothings and complementary colors along strands.
    todo = defaultdict(list)
    bits = []
    for r, f in rows:
        b = int(f[0] == f[1])
        bits.append(b)
        for i in range(4):
            todo[r[i]].append((r[i ^ 2], 1))
            todo[r[i]].append((r[i ^ (3 if b else 1)], 0))
    colors = {}
    stack = [(0, 0)]
    while stack:
        j, v = stack.pop()
        if j in colors:
            assert colors[j] == v
        else:
            colors[j] = v
            stack.extend((k, a ^ v) for k, a in todo[j])
    assert len(colors) == 2*len(rows)
    return bits, [colors[i] for i in range(len(colors))]


def width(rows, perm):
    v, cuts = set(), []
    for i in perm:
        for e in rows[i][0]:
            v.symmetric_difference_update([e])
        cuts.append(len(v))
    assert not v
    return cuts


def choose(rows, beam=96):
    n = len(rows)
    edge = []
    for r, f in rows:
        u = 0
        for v in r:
            u ^= 1 << v
        edge.append(u)
    bag = {0: (0, 0, ())}
    for step in range(n):
        best = {}
        for mask, (score, cut, seq) in bag.items():
            for i, u in enumerate(edge):
                if mask >> i & 1 or step and not u & cut:
                    continue
                new = mask | (1 << i)
                x = u ^ cut
                a = score + (1 << (2*x.bit_count()))
                if new not in best or a < best[new][0]:
                    best[new] = (a, x, seq+(i,))
        bag = dict(sorted(best.items(), key=lambda x:x[1])[:beam])
    (cost, cut, order), = bag.values()
    return list(order)


def serialize(rows, perm):
    bits, colors = prepare(rows)
    flat = [v for i in perm for v in rows[i][0]]
    x = [len(rows)] + flat + [bits[i] for i in perm] + colors
    return (' '.join(map(str, x))+'\n').encode('ascii')


def oriented(pd):
    n = len(pd)
    items = []
    for a, b, c, d in pd:
        assert c == a % (2*n)+1
        u = int(d == b % (2*n)+1)
        items.append([[a-1, b-1, c-1, d-1], [1, u, 0, 1-u]])
    return items
