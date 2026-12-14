"""Check the supports on which a closure order can matter."""
from collections import Counter
from pathlib import Path
import sys
import json
import hashlib
import struct
import gzip


def records(path):
    with path.open('rb') as f:
        while pre:=f.read(8):
            n,m = struct.unpack('<II',pre)
            r = json.loads(f.read(n))
            raw = gzip.decompress(f.read(m))
            assert hashlib.sha256(raw).hexdigest()==r['sha']
            yield r,raw


def scan(raw):
    it = iter(raw.splitlines())
    _,nc,neg,piv,n,m,_ = next(it).split()
    q = {}
    last = -1
    sorted_ = True
    for i in range(int(n)):
        t,h,j,a,r,x = next(it).split()
        if j==b'1' and h in [b'0',b'1',b'2',b'3']:
            q[i] = int(h)
        state = int(r)
        sorted_ &= state>=last
        last = state
    odd = [set() for _ in range(3)]
    nonzero = set()
    for _ in range(int(m)):
        row = next(it)
        if row[0]!=100:
            continue
        t,i,j,c = row.split()
        h = q.get(int(i))
        if h is None or h==3 or q.get(int(j))!=h+1:
            continue
        if h==1:
            nonzero.add(int(i))
        if int(c)%2:
            odd[h].add((int(i),int(j)))
    a,b,c = odd
    active = {j for _,j in a}
    overlap = {j for j,k in b} & active
    touched = {}
    for j,k in b:
        if j in active:
            touched.setdefault(k,set()).add(j)
    possible = sum(len(v)>1 for v in touched.values())
    return (sorted_,len(a),len(b),len(c),len(overlap),
            possible,len(nonzero & active))


def main():
    src = Path(sys.argv[1])
    values = Counter()
    counts = Counter()
    with Path(sys.argv[2]).open('w') as f:
        for n,(r,raw) in enumerate(records(src),1):
            z = scan(raw)
            row = [r['tag']]+list(map(int,z))
            print(*row,file=f,sep='\t')
            for j,v in enumerate(z):
                if v:
                    counts[j] += 1
                values[j] += v
            if n%500==0:
                print(n,dict(counts),flush=True)
                f.flush()
    print(n,'hands',dict(counts),'totals',dict(values))


if __name__=='__main__':
    main()
