"""Evaluate the quadratic closure correction in cube order."""
from proof import Closure, support, mask


def order_key(pd, state, marks):
    # Color every complete resolution circle by its earliest port.
    m = len(pd)*2
    part = [1 << i for i in range(m)]
    for i,row in enumerate(pd):
        step = 3 if state >> i & 1 else 1
        for j in (0,2):
            a = row[j]-1
            b = row[j^step]-1
            u = part[a] | part[b]
            v = u
            while v:
                bit = v & -v
                part[bit.bit_length()-1] = u
                v ^= bit
    seen = set()
    rank = 0
    count = 0
    for row in pd:
        for j in row:
            p = part[j-1]
            if p not in seen:
                seen.add(p)
                rank = 2*rank+int(bool(p & marks))
                count += bool(p & marks)
    assert count==marks.bit_count()
    return state,rank


class Ordered(Closure):
    def __init__(self, data, pd):
        super().__init__(data)
        self.rank = {}
        self.changed = 0
        self.nsq = 0
        x = self.group(0,1)
        middle = {j for i in x for j in support(mask(self.d[i]))}
        self.sensitive = any(mask(self.d[j]) for j in middle)
        if not self.sensitive:
            return
        nodes = data.splitlines()[1:1+len(self.gr)]
        for ids in [x,self.group(1,1)]:
            keys = {}
            for i in ids:
                r,z = map(int,nodes[i].split()[-2:])
                keys[i] = order_key(pd,r,z)
            assert len(keys)==len(set(keys.values()))
            for k,i in enumerate(sorted(ids,key=keys.get)):
                self.rank[i] = k

    def sq(self,v):
        self.nsq += 1
        if not self.sensitive:
            return super().sq(v)
        d = self.d
        old = super().sq(v)
        z = 0
        prior = set()
        for i in sorted(support(mask(v)),key=self.rank.get):
            z ^= self.f[i]
            for j in support(mask(d[i])):
                for k,a in d[j].items():
                    t = (a//2) & int(j in prior)
                    if a & 1:
                        for b in prior:
                            if self.rank[b] > self.rank[j]:
                                t ^= d[b].get(k,0)&1
                    z ^= (t&1)<<k
            prior.symmetric_difference_update(support(mask(d[i])))
        assert not prior
        delta = 0
        for i in support(z):
            delta ^= mask(d[i])
        assert not delta
        self.changed += int(z!=old)
        return z
