"""Check irreducibility, Hensel precision and residual maps."""
from itertools import product


def noreduction(f, p=7):
    def divides(h):
        z = list(f)
        while len(z) >= len(h):
            q = z.pop()
            for i, b in enumerate(reversed(h[:-1]), 1):
                z[-i] = (z[-i]-q*b) % p
        return not any(z)
    assert f[-1] % p
    for d in range(1, (len(f)-1)//2+1):
        for w in product(range(p), repeat=d):
            assert not divides(w+(1,))


def v(x, p):
    assert x
    n = 0
    while x % p == 0:
        n += 1
        x //= p
    return n


def at(q, x):
    return sum(a*x**i for i, a in enumerate(q))


def place(f, p, b):
    df = [i*a for i, a in enumerate(f)][1:]
    r = v(at(df, b), p)
    e = v(at(f, b), p)
    assert e > 2*r
    bound = e-r

    def residue(a):
        assert len(a) == len(f) and a[-1] > 0
        r = v(a[-1], p)
        assert bound > r
        n = at(a[:-1], b)
        assert not n % (p**r)
        return (n//p**r)*pow(a[-1]//p**r, -1, p) % p

    def matrix(x):
        assert len(x) == 36
        return [[residue(y) for y in x[i:i+6]]
                for i in range(0, 36, 6)]
    return residue, matrix

def irreducible(f):
    # Frobenius orbit test in characteristic seven.
    p = 7
    n = len(f)-1
    assert n in (3, 4, 16) and f[n] % p

    def trim(a):
        while a and not a[-1]:
            a.pop()
        return a

    def rem(x, y):
        a = x[:]
        inv = pow(y[-1], -1, p)
        while len(a) >= len(y):
            c = a[-1]*inv
            for i, v in enumerate(reversed(y)):
                a[-1-i] = (a[-1-i]-c*v) % p
            trim(a)
        return a
    z = [0, 1]
    for k in range(n):
        w = [0]*(p*len(z))
        w[::p] = z
        z = rem(trim(w), f)
        if 2*(k+1) <= n:
            a = f[:]
            b = z+[0, 0]
            b[1] = (b[1]-1) % p
            trim(b)
            while b:
                a, b = b, rem(a, b)
            assert len(a) == 1
    assert z == [0, 1]
