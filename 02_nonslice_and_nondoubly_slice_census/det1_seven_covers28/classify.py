"""All invariant self-annihilating groups in the packet."""
from math import gcd
from itertools import product
from collections import Counter
from mathdet import arcs,ordinary,order_of,equations
import csv


def rotate(v,m):
    return tuple(v[i-i%m+(i+1)%m] for i in range(len(v)))


def factors(n):
    p=2
    while p*p<=n:
        e=0
        while n%p==0:
            e+=1
            n//=p
        if e:
            yield p,e
        p+=1
    if n>1:
        yield n,1


def rank_null(mat,p,n):
    piv={}
    for row in mat:
        a={j:x%p for j,x in row.items() if x%p}
        while a:
            i=max(a)
            if i not in piv:
                h=pow(a[i],-1,p)
                piv[i]={j:t*h%p for j,t in a.items()}
                break
            b=a[i]
            for j,x in piv[i].items():
                v=(a.get(j,0)-x*b)%p
                if v:
                    a[j]=v
                else:
                    a.pop(j,None)
    return n-len(piv)


def orbit(x,m,p):
    values=set()
    for _ in range(m):
        values.update(tuple(t*j%p for j in x)
                      for t in range(1,p) if gcd(t,p)==1)
        x=rotate(x,m)
    return values


def primary(pd,m,p,e,records,ids,weights):
    rel=arcs(pd)
    assert (p,e,m)!=(2,2,3)
    n=(len(pd)-1)*m
    mat=list(equations(rel,m))
    d=rank_null(mat,p,n)
    assert d==(6 if e==6 else 2)
    eig={}
    prim=[]
    lifts=[]
    spaces=[]
    for i in ids:
        r=records[i]
        q,x=r['p'],tuple(r['x'])
        assert q==p or (p==5 and q==25 and e==4 and m==4)
        assert len(x)==n+m and x[-m:]==(0,)*m
        assert all(type(t) is int and 0<=t<q for t in x)
        assert any(t%p for t in x)
        for v in mat:
            assert sum(t*x[j] for j,t in v.items())%q==0
        z=r['spin']
        if z!=1:
            assert 1<z<q and gcd(z*z-1,p)==1
            assert rotate(x,m)==tuple(t*z%q for t in x)
            assert (q,z) not in eig
            eig[q,z]=i
        if q!=p:
            assert z!=1
            lifts.append(i)
            weights[i]=20
            continue
        prim.append(i)
        if e==2:
            assert z!=1
            weights[i]=p-1
        else:
            values=orbit(x,m,p)
            assert all(not values & other for other in spaces)
            weights[i]=len(values)
            spaces.append(values)

    if e==2:
        assert len(eig)==len(prim)==2 and not lifts
        return [[i] for i in prim]
    if m==3:
        assert e==4 and p in (2,5) and not eig
        assert sum(map(len,spaces))==p*p-1
        return [prim]
    if m==4:
        assert e==4 and p==5
        assert len(lifts)==2 and sum(map(len,spaces))==24
        result=[prim]
        for i in lifts:
            x=records[i]
            j=eig[p,x['spin']%p]
            assert tuple(v%5 for v in x['x']) in spaces[prim.index(j)]
            result.append([i,j])
        assert result[1][1]!=result[2][1]
        return result
    assert p==2 and m==7 and e==6 and len(spaces)==2
    types=set()
    for space in spaces:
        assert len(space)==7
        v=next(iter(space))
        w=rotate(v,7)
        u=rotate(w,7)
        t=rotate(u,7)
        diff=tuple(i^j for i,j in zip(v,t))
        assert diff in [w,u]
        types.add(diff==w)
        for a in space:
            for b in space-{a}:
                assert tuple(i^j for i,j in zip(a,b)) in space
    assert len(types)==2
    return [[i] for i in prim]


def classify(db,records):
    assert len(db)==7
    seen=set()
    count=Counter()
    lines=[['knot','m','order','passing','all','usable_orbits',
            'passing_candidates','all_candidates']]
    weights={}
    for k,entry in db.items():
        pd=entry['pd']
        f=ordinary(pd)
        for m in (3,4,5,7):
            order=order_of(f,m)
            assert order>1
            groups=[]
            for p,e in factors(order):
                ids=[i for i,r in enumerate(records)
                     if r['k']==k and r['m']==m and r['p']%p==0]
                assert not seen.intersection(ids)
                seen.update(ids)
                groups.append(primary(pd,m,p,e,records,ids,weights))
            choices=[]
            ok=[]
            ids=set()
            for group in product(*groups):
                flat=sorted(i for part in group for i in part)
                ids.update(flat)
                good=all(records[i]['factor'] is not None for i in flat)
                tag=','.join(str(i) for i in flat)
                choices.append(tag)
                if good:
                    ok.append(tag)
                count['incidences']+=sum(weights[i] for i in flat)
            lines.append([k,str(m),str(order),str(len(ok)),
                          str(len(choices)),str(len(ids)),
                          '|'.join(ok),'|'.join(choices)])
            count['covers']+=1
            count['candidates']+=len(choices)
            count['passing']+=len(ok)
            count['blocked']+=int(not ok)
    assert seen==set(range(len(records)))
    count['characters']=sum(weights.values())
    count['norms']=sum(weights[i] for i,r in enumerate(records)
                       if r['factor'] is not None)
    count['orbits']=len(records)
    count['non_norm_orbits']=sum(r['factor'] is None for r in records)
    return lines,dict(count)
