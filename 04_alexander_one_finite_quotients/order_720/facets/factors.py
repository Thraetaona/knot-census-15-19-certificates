"""Check fixed local prime factors in paired transcripts."""
from functools import lru_cache
from plane import mul, add, inv


def trim(v):
    while v and not v[-1]:
        v.pop()
    return v


class Field:
    def __init__(self, p):
        self.p = p
        if p == 9:
            self.plus = [[add(i, j) for j in range(p)]
                         for i in range(p)]
            self.row = [[mul(i, j) for j in range(p)]
                        for i in range(p)]
            self.neg = self.row[2]
            self.inv = [0]+[inv(j) for j in range(1, 9)]
        else:
            self.plus = [[(i+j) % p for j in range(p)]
                         for i in range(p)]
            self.row = [[i*j % p for j in range(p)]
                        for i in range(p)]
            self.neg = self.row[-1]
            self.inv = [0]+[pow(i, -1, p) for i in range(1, p)]

    def scale(self, f, c):
        q = self.row[c]
        return [q[x] for x in f]

    def normal(self, f):
        assert all(0 <= x < self.p for x in f)
        g = trim(list(f))
        i = next(j for j, x in enumerate(g) if x)
        return self.scale(g[i:], self.inv[g[-1]])

    def divide(self, f, g):
        assert g[-1]
        a = self.row[self.inv[g[-1]]]
        f = trim(list(f))
        out = [0]*max(0, len(f)-len(g)+1)
        while len(f) >= len(g):
            j = len(f)-len(g)
            c = a[f.pop()]
            out[j] = c
            if c:
                v = self.row[self.neg[c]]
                for i in range(len(g)-1):
                    f[j+i] = self.plus[f[j+i]][v[g[i]]]
            trim(f)
        return trim(out), f

    def coprime(self, a, b):
        x, y = trim(list(a)), trim(list(b))
        while y:
            x, y = y, self.divide(x, y)[1]
        assert len(x) == 1

    def times(self, x, y):
        z = [0]*(len(x)+len(y))
        for i, a in enumerate(x):
            if a:
                r = self.row[a]
                for j, b in enumerate(y):
                    z[i+j] = self.plus[z[i+j]][r[b]]
        return trim(z)

    def pluspoly(self, a, b):
        c = a+[0]*max(0, len(b)-len(a))
        for i, v in enumerate(b):
            c[i] = self.plus[c[i]][v]
        return trim(c)

    def det(self, m):
        # det(I - t M), a subset at a time.
        n = len(m)
        q = {0: [1]}
        for i in range(n):
            u = {}
            for s, f in q.items():
                for j, x in enumerate(m[i]):
                    if s >> j & 1 or (i != j and not x):
                        continue
                    h = s | 1 << j
                    w = [int(i == j), self.neg[x]]
                    z = self.times(f, w)
                    if (s >> j).bit_count() & 1:
                        z = [self.neg[a] for a in z]
                    u[h] = self.pluspoly(u.get(h, []), z)
            q = u
        v = q[(1 << n)-1]
        assert v[0] == 1 and len(v) == n+1
        return v

    def frobenius(self, q, h):
        # x -> x^p in the quotient.  Binary powering for the
        # first image, then linear application of Frobenius.
        d = len(q)-1
        if self.p == 9:
            z = self.divide([0, 1], q)[1]
            for _ in range(2*h):
                a = [0]*(3*len(z))
                for j, x in enumerate(z):
                    a[j*3] = mul(mul(x, x), x)
                z = self.divide(a, q)[1]
            return z

        p = self.p
        def product(x, y):
            # Fixed-spaced digits encode a convolution.
            if not x or not y:
                return []
            k = (2*p.bit_length()+d.bit_length()+7)//8
            a = int.from_bytes(b''.join(t.to_bytes(k, 'little')
                                       for t in x), 'little')
            b = int.from_bytes(b''.join(t.to_bytes(k, 'little')
                                       for t in y), 'little')
            n = len(x)+len(y)-1
            u = (a*b).to_bytes(k*n, 'little')
            f = [int.from_bytes(u[i:i+k], 'little')
                 for i in range(0, len(u), k)]
            for i in range(n-1, d-1, -1):
                a = (-f.pop()) % p
                if a:
                    for j, b in enumerate(q[:-1], i-d):
                        f[j] += a*b
            return trim([t % p for t in f])
        x = [1]
        y = self.divide([0, 1], q)[1]
        if not h:
            return y
        for c in bin(p)[2:]:
            x = product(x, x)
            if c == '1':
                x = product(x, y)
        if h == 1:
            return x
        v = [[1], x]
        for _ in range(2, d):
            v.append(product(v[-1], x))
        cols = list(zip(*(z+[0]*(d-len(z)) for z in v)))
        for _ in range(h-1):
            x = [sum(a*b for a, b in zip(r, x)) % p for r in cols]
        return trim(x)

    @lru_cache(None)
    def invariant(self, q, c):
        # This identity implies squarefreeness and stability
        # of every irreducible divisor separately.
        assert len(q) >= 2 and q[-1] == 1 and q[0]
        a = self.frobenius(q, (len(q)-1)//2)
        assert self.divide([0]+a, q)[1] == [self.inv[c]]

    def check(self, f, v, r, avoid, c):
        assert self.normal(f) == self.normal(v)
        label, q, e = r
        assert label == 'prime' and e > 0 and e % 2
        assert all(0 <= z < self.p for z in q)
        self.invariant(tuple(q), c)
        self.coprime(avoid, q)
        for _ in range(e):
            f, rem = self.divide(f, q)
            assert not rem
        self.coprime(f, q)


@lru_cache(None)
def field(p):
    return Field(p)
