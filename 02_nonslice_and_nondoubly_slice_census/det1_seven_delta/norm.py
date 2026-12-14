def red(a):
    return [x-a[-1] for x in a[:-1]]


def bar(a):
    return red([a[0], 0]+a[:0:-1])


def times(a, b):
    p = len(a)+1
    x = [0]*p
    for i, u in enumerate(a):
        for j, v in enumerate(b):
            x[(i+j) % p] += u*v
    return red(x)


def check_norm(f, g):
    d = len(f[0])
    assert len(f) == 2*len(g)-1 and all(len(x) == d for x in g)
    assert all(type(x) is int for h in g for x in h)
    assert all(map(any, [f[0], f[-1], g[0], g[-1]]))
    prod = [[0]*d for _ in f]
    for i, a in enumerate(g):
        for j, b in enumerate(reversed(g)):
            v = times(a, bar(b))
            prod[i+j] = [x+y for x, y in zip(prod[i+j], v)]
    return all(times(f[0], v) == times(prod[0], u)
               for u, v in zip(f, prod, strict=True))
