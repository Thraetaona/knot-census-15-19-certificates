"""Integral kernels, including saturation. No rational rounding."""
from collections import Counter
from math import gcd


def linear(a,u,b,v):
    w={k:a*c for k,c in u.items()} if a else {}
    if b:
        for k,x in v.items():
            c=w.get(k,0)+b*x
            if c:
                w[k]=c
            elif k in w:
                del w[k]
    return w


def apply(v,cols):
    dst=Counter()
    for key,s in v.items():
        for i,t in cols[key].items():
            dst[i]+=s*t
    return {i:t for i,t in dst.items()if t}


def dot(a,b):
    if len(b)<len(a):
        a,b=b,a
    return sum(w*b.get(i,0)for i,w in a.items())


def bezout(a,b):
    u,v,x,y=1,0,0,1
    while b:
        q=a//b
        a,b=b,a-b*q
        u,x=x,u-x*q
        v,y=y,v-y*q
    if a<0:
        a,u,v=-a,-u,-v
    return a,u,v


def kernel(cols):
    """Basis of the exact integral kernel, in sparse coordinates.

    Choose a constraint. For two columns with entries a,b, make a
    unimodular change sending that row to (gcd(a,b),0). Propagate
    on both the columns and their coordinate expressions. After
    clearing the row outside the first pivot, only coefficients
    zero at the pivot can participate in the kernel. Delete it.
    """
    a={i:dict(x)for i,x in cols.items()}
    assert all(t!=0 for u in a.values()for t in u.values())
    v={i:{i:1}for i in a}
    rows={}
    for i,x in a.items():
        for j in x:
            rows.setdefault(j,set()).add(i)

    def put(i,new,rep):
        old=a[i]
        for k in old:
            if k not in new:
                rows[k].remove(i)
        for k in new:
            if k not in old:
                rows[k].add(i)
        a[i]=new
        v[i]=rep

    order=sorted(rows,key=lambda j:(len(rows[j]),j))
    for j in order:
        if not rows[j]:
            continue
        p=min(rows[j],key=lambda i:(abs(a[i][j]),len(a[i]),i))
        for i in sorted(rows[j]-{p}):
            x,y=a[p][j],a[i][j]
            if y%x==0:
                q=-y//x
                put(i,linear(1,a[i],q,a[p]),linear(1,v[i],q,v[p]))
                continue
            h,b,c=bezout(x,y)
            assert x*b+y*c==h==gcd(x,y)
            u,w=-y//h,x//h
            t=linear(b,a[p],c,a[i])
            z=linear(b,v[p],c,v[i])
            put(i,linear(u,a[p],w,a[i]),linear(u,v[p],w,v[i]))
            put(p,t,z)
        assert rows[j]=={p}
        for k in a.pop(p):
            rows[k].remove(p)
        del v[p]
    assert not any(a.values())
    assert all(not apply(u,cols)for u in v.values())
    return list(v.values())


def annihilator(ids,cols):
    mat={i:{}for i in ids}
    for j,x in enumerate(cols):
        for k,v in x.items():
            mat[k][j]=v
    return kernel(mat)


class Binary:
    def __init__(self):
        self.pivot={}

    def reduce(self,x,z=0,put=False):
        while x:
            i=x.bit_length()-1
            if i not in self.pivot:
                if put:
                    self.pivot[i]=(x,z)
                return x,z
            h,k=self.pivot[i]
            x^=h
            z^=k
        return 0,z

    def add(self,x,z=0):
        return self.reduce(x,z,True)


def mask(u):
    return sum(1<<i for i,t in u.items()if t%2)


def support(m):
    while m:
        n=m&-m
        yield n.bit_length()-1
        m-=n


class Image:
    """Exact lattice pivots, including divisibility."""
    def __init__(self,columns):
        self.pivots={}
        for col in columns:
            w=col
            while w:
                j=min(w)
                if j not in self.pivots:
                    self.pivots[j]=w
                    break
                u=self.pivots[j]
                a,b=u[j],w[j]
                if b%a==0:
                    w=linear(1,w,-b//a,u)
                else:
                    h,r,s=bezout(a,b)
                    self.pivots[j]=linear(r,u,s,w)
                    w=linear(-b//h,u,a//h,w)

    def contains(self,w):
        while w:
            i=min(w)
            p=self.pivots.get(i)
            if not p or w[i]%p[i]:
                return False
            w=linear(1,w,-w[i]//p[i],p)
        return True

