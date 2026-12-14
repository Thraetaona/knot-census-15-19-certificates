"""Saturated sparse integral elimination with dynamic pivot order."""
from math import gcd
from lattice import apply, linear, bezout


def kernel(cols):
    # Variables of all solutions begin in the original coordinates.
    a = {i:dict(u) for i,u in cols.items()}
    v = {i:{i:1} for i in a}
    rows = {}
    for i,u in a.items():
        for j,b in u.items():
            assert b
            rows.setdefault(j,set()).add(i)

    def setcol(i,u,w):
        for k in a[i]:
            if k not in u:
                rows[k].remove(i)
        for k in u:
            if k not in a[i]:
                rows[k].add(i)
        a[i],v[i] = u,w

    def cost(i):
        top = max(abs(x).bit_length() for x in v[i].values())
        return abs(a[i][j]).bit_length(), top, len(a[i]), len(v[i]), i

    # Clearing an equation restricts all subsequent parameters to
    # its exact kernel. Dividing a homogeneous equation by its content
    # leaves all integral solutions unchanged.
    while rows:
        j = min(rows,key=lambda k:(len(rows[k]),k))
        ids = rows[j]
        if not ids:
            del rows[j]
            continue
        if len(ids)>1:
            d = gcd(*(a[i][j] for i in ids))
            if d>1:
                for i in ids:
                    a[i][j] //= d
        p = min(ids,key=cost)
        for i in sorted(ids-{p},key=cost):
            x,y = a[p][j],a[i][j]
            if y%x == 0:
                z = -(y//x)
                u = linear(1,a[i],z,a[p])
                w = linear(1,v[i],z,v[p])
                setcol(i,u,w)
            else:
                h,s,t = bezout(x,y)
                assert s*x+t*y == h == gcd(x,y)
                r,z = -y//h,x//h
                up = linear(s,a[p],t,a[i])
                wp = linear(s,v[p],t,v[i])
                u = linear(r,a[p],z,a[i])
                w = linear(r,v[p],z,v[i])
                setcol(i,u,w)
                setcol(p,up,wp)
        assert rows[j] == {p}
        for k in a.pop(p):
            rows[k].remove(p)
        del v[p],rows[j]
    assert not any(a.values())
    assert all(not apply(u,cols) for u in v.values())
    return list(v.values())
