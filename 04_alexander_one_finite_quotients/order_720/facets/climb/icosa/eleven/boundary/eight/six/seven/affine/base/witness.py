"""Odd multiplicity self-reciprocal primes away from t^m-1."""
P = 257


def trim(f):
    while f and not f[-1]:
        f.pop()
    return f


def monic(f):
    if not f:
        return []
    c = pow(f[-1], -1, P)
    return [c*x % P for x in f]


def div(f, g):
    assert g
    a = f[:]
    n = len(g)
    c = pow(g[-1], -1, P)
    q = [0]*max(0, len(f)-n+1)
    while len(a) >= n:
        k = len(a)-n
        t = a[-1]*c % P
        q[k] = t
        for j, x in enumerate(g):
            a[k+j] = (a[k+j]-t*x) % P
        trim(a)
    return q, a


def exact(f, g):
    a, r = div(f, g)
    assert not r
    return a


def gcd(a, b):
    while b:
        a, b = b, div(a, b)[1]
    return monic(a)


def mul(a, b):
    if not (a and b):
        return []
    c = [0]*(len(a)+len(b)-1)
    for j, x in enumerate(a):
        if x:
            for i, y in enumerate(b):
                c[j+i] += x*y
    return [v % P for v in c]


def odd(a):
    r = [1]
    while len(a) > 1:
        d = [i*x % P for i, x in enumerate(a)][1:]
        b = gcd(a, d)
        v = exact(a, b)
        a = gcd(b, [i*x % P for i, x in enumerate(b)][1:])
        r = mul(r, exact(v, exact(b, a)))
    return r


def obstruction(poly, period):
    # Includes all reciprocal linear primes retained by the gcd.
    u = trim(poly[:])
    if not u:
        return None
    assert len(u) <= P
    while not u[0]:
        u.pop(0)
    f = odd(monic(u))
    f = gcd(f, f[::-1])
    g = [P-1]+[0]*(period-1)+[1]
    f = exact(f, gcd(f, g))
    if len(f) == 1:
        return []
    x = [0, 1]
    for j in range((len(f)-1)//2+1):
        if j:
            orig = x
            for _ in range(8):
                x = div(mul(x, x), f)[1]
            x = div(mul(x, orig), f)[1]
        t = gcd(f, [P-1]+x)
        if len(t) > 1:
            return [j, t]
    return []


if __name__ == '__main__':
    for c in range(P):
        q = [1, c, 1]
        o = obstruction(q, 6)
        nonsplit = pow((c*c-4) % P, 128, P) == P-1
        assert bool(o) == (nonsplit and c not in (1, P-1))
        assert not obstruction(mul(q, q), 6)
        assert obstruction(mul(q, mul(q, q)), 6) == o
    print('Quadratic controls passed')
