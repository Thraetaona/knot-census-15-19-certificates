"""Sylow counts and centralizer restrictions below 660."""
from math import factorial, isqrt


def primes(n):
    for k in range(2, n+1):
        if n % k == 0 and all(k % d for d in range(2, isqrt(k)+1)):
            yield k


def sylow(n, p):
    u = n
    while not u % p:
        u //= p
    return [r for r in range(p+1, u+1, p)
            if not u % r and not factorial(r) % (2*n)]


def proof():
    good = {}
    for n in range(504, 660):
        ps = list(primes(n))
        if n % 4 == 2 or len(ps) < 3:
            continue
        s = {p: sylow(n, p) for p in ps}
        if all(s.values()):
            good[n] = s
    tests = {504: (7, [8, 36]), 520: (13, [40]), 525: (5, [21]),
             528: (11, [12]), 540: (5, [36]), 552: (23, [24]),
             560: (7, [8]), 612: (17, [18]), 616: (11, [56])}
    assert good.keys() == tests.keys()
    for n, (p, xs) in tests.items():
        assert good[n][p] == xs
    assert good[504][3] == [7, 28]
    assert good[612][3] == [34]
    assert 612-1-18*16-153 < 34*8
    assert 504-1-36*6-28*8 == 63
    print('PASS Sylow arithmetic', len(good))


if __name__ == '__main__':
    proof()
