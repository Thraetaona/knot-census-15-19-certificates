"""Exact independent small-pencil check of twisted minors."""
from cyclo import prime,red
from math import gcd


def add(a,j,v,p):
    z=(a.get(j,0)+v)%p
    if z:
        a[j]=z
    else:
        a.pop(j,None)


def cancel(row,pivot,basis,p):
    val=row.pop(pivot)
    for j,v in basis[pivot].items():
        add(row,j,-val*v,p)


def pencil(rel,x,m,y,p):
    # The last sheet carries all t terms.  Process the other
    # rows first, leaving a matrix pencil with n-1 rows.
    l=len(rel)-1
    n=m*l
    sign=(-1)**((m-1)*l*(l-1)//2)
    pivots={}
    used=0
    last=[]
    for i,j,k in rel[:-1]:
        for s in range(m):
            a={}
            b={} if s==m-1 else a
            t=(s+1)%m
            if i<l:
                add(a,m*i+s,-1,p)
            if j<l:
                add(a,m*j+s,1,p)
                add(b,m*j+t,-y[x[i*m+s]],p)
            if k<l:
                add(b,m*k+t,y[x[j*m+s]],p)
            if s==m-1:
                last.append((a,b))
                continue
            while a:
                h=min(a)
                if h in pivots:
                    cancel(a,h,pivots,p)
                else:
                    break
            if not a:
                return 0,[],[]
            h=min(a)
            z=a.pop(h)
            lower=h-(used & ((1<<h)-1)).bit_count()
            if lower%2:
                sign=-sign
            sign=sign*z%p
            used|=1<<h
            mult=pow(z,-1,p)
            pivots[h]={j:mult*v%p for j,v in a.items()}
    left=[j for j in range(n) if not used>>j & 1]
    assert len(left)==l
    ax=[]
    bx=[]
    piv=sorted(pivots)
    for a,b in last:
        for row,acc in [(a,ax),(b,bx)]:
            for h in piv:
                if h in row:
                    cancel(row,h,pivots,p)
            acc.append([row.get(j,0) for j in left])
    return sign,ax,bx


def determinant(mat,p):
    n=len(mat)
    h=1
    for j in range(n):
        u=next((k for k in range(j,n) if mat[k][j]),None)
        if u is None:
            return 0
        if u!=j:
            mat[u],mat[j]=mat[j],mat[u]
            h=-h
        a=mat[j]
        h=h*a[j]%p
        z=pow(a[j],-1,p)
        for r in mat[j+1:]:
            if not r[j]:
                continue
            b=r[j]*z%p
            for k in range(j+1,n):
                r[k]=(r[k]-b*a[k])%p
    return h


def representatives(q,spin,f):
    if spin!=1:
        # This equality plus conjugacy of the source presentations
        # reduces evaluation to one per orbit of deck rotations.
        for a in f:
            b=[0]*q
            for j,v in enumerate(a):
                b[spin*j%q]=v
            assert red(b,q)==a
    live={a for a in range(1,q) if gcd(a,q)==1}
    while live:
        a=min(live)
        yield a
        j=a
        while j in live:
            live.remove(j)
            j=j*spin%q
        assert j==a


def verify(rel,r):
    q,m=r['p'],r['m']
    shift,poly=r['shift'],r['poly']
    n=len(rel)
    assert shift>=0 and shift+len(poly)+1<n
    reps=list(representatives(q,r['spin'],poly))
    top=max(abs(x) for u in poly for x in u)
    bound=4**(m*(n-1))+4*top
    prod=1
    p=2**30-(2**30)%q+1
    while prod<=bound:
        p-=q
        while not prime(p):
            p-=q
        prod*=p
        z=2
        while True:
            root=pow(z,(p-1)//q,p)
            if root!=1 and (q!=25 or pow(root,5,p)!=1):
                break
            z+=1
        assert pow(root,q,p)==1
        for a in reps:
            u=pow(root,a,p)
            y=[1]
            for j in range(1,q):
                y.append(y[-1]*u%p)
            coeff=[sum(i*j for i,j in zip(row,y))%p for row in poly]
            h,x,w=pencil(rel,r['x'],m,y,p)
            for t in range(n):
                mat=[[(i+t*j)%p for i,j in zip(row,v)]
                     for row,v in zip(x,w)]
                got=h*determinant(mat,p)%p
                v=sum(c*t**(k+shift) for k,c in enumerate(coeff))
                assert got==v*(t-1)**2%p
