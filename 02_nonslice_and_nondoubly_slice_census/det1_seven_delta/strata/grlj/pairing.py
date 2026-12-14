"""Integral Grlj pairing on a transported cochain complex."""
from collections import Counter
from math import gcd
from lattice import Binary, mask, support, apply, dot
from lattice import annihilator, kernel, Image


class Closure:
    def __init__(self,data):
        lines=iter(data.decode().splitlines())
        head=next(lines).split()
        assert len(head)==7 and head[0]=='done'
        self.n,self.neg,self.pivots,n,m=map(int,head[1:6])
        self.seconds=float(head[6])
        self.gr=[]
        for _ in range(n):
            tag,h,j,a,r,x=next(lines).split()
            assert tag=='v'
            self.gr.append((int(h),int(j)))
        ops={k:[{}for _ in self.gr] for k in 'dex'}
        self.d,self.e,self.x=[ops[k]for k in 'dex']
        for _ in range(m):
            tag,*p=next(lines).split()
            i,j,c=map(int,p)
            assert 0<=i<n and 0<=j<n and c!=0
            h,t=self.gr[i]
            k,u=self.gr[j]
            di,dq={'d':(1,0),'e':(-2,-4),'x':(0,-2)}[tag]
            assert k-h==di and u-t>=dq and (u-t)%2==0
            if u-t==dq:
                assert j not in ops[tag][i]
                ops[tag][i][j]=c
        self.f=None
        line=next(lines,None)
        if line:
            op,v=line.split()
            assert op=='square'
            self.f=[0]*n
            for _ in range(int(v)):
                tag,i,j=next(lines).split()
                i,j=int(i),int(j)
                h,t=self.gr[i]
                assert tag=='f' and self.gr[j]==(h+2,t)
                assert 0==self.f[i]>>j&1
                self.f[i]|=1<<j
        assert next(lines,None) is None

    def group(self,h,j):
        return [i for i,t in enumerate(self.gr) if t==(h,j)]

    def validate(self):
        for i,u in enumerate(self.d):
            assert not apply(u,self.d)
            assert apply(self.e[i],self.d)==apply(u,self.e)
            assert apply(self.x[i],self.d)==apply(u,self.x)
            if self.pivots==0:
                assert not apply(self.x[i],self.x)
        # X^2 is null-homotopic after transport. On the paired
        # bidegree, test the integral image on a full cycle basis.
        if self.pivots:
            im=Image(self.d[i] for i in self.group(-1,-3))
            z=kernel({i:self.d[i] for i in self.group(0,1)})
            for v in z:
                w=apply(apply(v,self.x),self.x)
                assert im.contains(w)

    def sq(self,v):
        """F plus the ordered quadratic correction at closure."""
        assert self.f is not None
        d=self.d
        prefix=z=0
        for i in support(mask(v)):
            z^=self.f[i]
            if prefix:
                for j in support(mask(d[i])):
                    for k,a in d[j].items():
                        parity=(a//2)&(prefix>>j)&1
                        if a&1:
                            for q in support(prefix>>(j+1)):
                                parity^=d[j+1+q].get(k,0)&1
                        z^=parity<<k
            prefix^=mask(d[i])
        assert prefix==0
        delta=0
        for i in support(z):
            delta^=mask(d[i])
        assert not delta
        return z


def rank(cols):
    b=Binary()
    for v in cols:
        b.add(mask(v))
    return len(b.pivot)


def target(c):
    # HH^(2,1) over the binary field.
    b=c.group(1,1)
    h=c.group(2,1)
    n=len(h)-rank(c.d[i]for i in b)-rank(c.d[i]for i in h)
    assert n>=0
    return n


def pairing(c,extra=False):
    """Use chain lattices directly. No homology basis is required."""
    d,e,x=c.d,c.e,c.x
    ids=c.group
    u=ids(0,1)
    v=ids(0,-1)
    a=ids(2,3)
    b=ids(-3,-3)
    z=kernel({i:d[i]for i in a})
    cols=[d[i]for i in ids(-1,-1)]+[apply(h,e)for h in z]
    gamma=annihilator(v,cols)
    mat={i:d[i]|e[i]for i in u}
    mat.update({i:d[i]for i in b})
    ws=[]
    for w in kernel(mat):
        t={i:j for i,j in w.items()if c.gr[i]==(0,1)}
        if t:
            assert not apply(t,d)
            ws.append(t)
    products=[]
    first=0
    for w in ws:
        y=apply(w,x)
        assert not apply(y,d)
        row=[dot(g,y)for g in gamma]
        products.append(row)
        first=gcd(first,*row)
    t=target(c)
    evidence=dict(chains=len(c.gr),dim_u=len(u),dim_v=len(v),
                  W=len(ws),G=len(gamma),gcd_e=first,target=t)
    if t and c.f is None:
        evidence.update(delta=None,decision=(
            'obstructed' if first!=1 else 'needs_square'))
        return evidence
    # Every even multiple has square zero. It remains to test
    # coefficient combinations in the kernel of Sq^2 on W mod 2.
    span=Binary()
    for i in ids(1,1):
        span.add(mask(d[i]))
    base=len(span.pivot)
    final=2*first
    rel=[]
    for i,w in enumerate(ws):
        y=c.sq(w) if c.f is not None else 0
        residue,word=span.add(y,1<<i)
        if residue==0:
            rel.append(word)
            for j in range(len(gamma)):
                value=sum(products[r][j]for r in support(word))
                final=gcd(final,value)
    k=len(span.pivot)-base
    assert 0<=k<=t and k+len(rel)==len(ws)
    assert final in (first,2*first)
    evidence.update(delta=final,rank_sq_w=k,
                    decision='open' if final==1 else 'obstructed')
    if extra:
        evidence.update(src=ws,dual=gamma,matrix=products,
                        relations=rel)
    return evidence

