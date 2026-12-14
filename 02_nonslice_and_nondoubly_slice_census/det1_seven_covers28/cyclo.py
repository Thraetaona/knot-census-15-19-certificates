"""Exact group-ring products and split-prime certificates."""
from math import isqrt


def prime(p):
    return p>1 and all(p%d for d in range(2,isqrt(p)+1))


def degree(q):
    assert q==25 or prime(q)
    return 20 if q==25 else q-1


def red(v,q):
    n = degree(q)
    assert len(v)==q
    return [x-v[n+i%(q-n)] for i,x in enumerate(v[:n])]


def conjugate(a,q):
    v=a+[0]*(q-len(a))
    return red([v[0]]+v[:0:-1],q)


def product(a,b,q):
    # Decode the signed convolution before reducing the powers.
    bits=(max(map(abs,a)).bit_length()+max(map(abs,b)).bit_length()
          +q.bit_length()+2)
    base=1<<bits
    half=base//2

    def pack(v):
        return sum(x<<(i*bits) for i,x in enumerate(v) if x)

    x=pack(a)*pack(b)
    out=[0]*q
    for j in range(len(a)+len(b)-1):
        v=((x+half)&(base-1))-half
        out[j%q]+=v
        x=(x-v)>>bits
    assert x==0
    return red(out,q)


def proportional(q,f,g):
    if len(f)!=len(g):
        return False
    if not all(map(any,[f[0],f[-1],g[0],g[-1]])):
        return False
    return all(product(f[0],b,q)==product(g[0],a,q)
               for a,b in zip(f,g,strict=True))


def norm(q,f,g):
    if len(f)+1!=2*len(g):
        return False
    n=degree(q)
    out=[[0]*n for _ in f]
    for i,a in enumerate(g):
        for j,b in enumerate(g[::-1]):
            c=product(a,conjugate(b,q),q)
            out[i+j]=[u+v for u,v in zip(out[i+j],c)]
    return proportional(q,f,out)


def irred(c,p):
    assert len(c) in (3,5) and c[-1]
    def rem(a, b):
        r = a[:]
        while r and r[-1] == 0:
            r.pop()
        while len(r) >= len(b):
            k = r[-1]*pow(b[-1], -1, p) % p
            for i, v in enumerate(reversed(b)):
                r[-1-i] = (r[-1-i]-k*v) % p
            while r and not r[-1]:
                r.pop()
        return r

    def mul(a, b):
        d = [0]*7
        for i, u in enumerate(a):
            for j, v in enumerate(b):
                d[i+j] = (d[i+j]+u*v) % p
        return rem(d, c)

    y = [1]
    for bit in bin(p*p if len(c)==5 else p)[2:]:
        y = mul(y, y)
        if bit == '1':
            y = mul(y, [0, 1])
    if len(y)<2:
        y.append(0)
    y[1] = (y[1]-1) % p
    a, b = c, rem(y, c)
    while b:
        a, b = b, rem(a, b)
    return len(a) == 1





def verify(r):
    q,f,g=r['p'],r['poly'],r['factor']
    for v in f+(g or []):
        assert len(v)==degree(q)
        assert all(type(x) is int for x in v)
    if g is not None:
        assert norm(q,f,g) and 'bad' not in r
        return
    assert len(f)==5
    assert proportional(q,f,[conjugate(u,q) for u in f[::-1]])
    l,z=r['bad']
    assert prime(l) and 0<z<l and z!=1 and pow(z,q,l)==1
    assert q!=25 or pow(z,5,l)!=1
    if q==2:
        assert (l-1)%32==0
    poly=[sum(a*pow(z,j,l) for j,a in enumerate(v))%l for v in f]
    assert poly[-1] and irred(poly,l)
