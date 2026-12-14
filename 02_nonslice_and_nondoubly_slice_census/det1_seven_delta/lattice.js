'use strict'
// Column vectors are maps from closure indices to BigInts.
const assert = require('node:assert/strict')
const abs = x=>x<0n ? -x : x
function gcd(x,y) {
  while (y) [x,y]=[y,x%y]
  return abs(x)
}
function put(v,j,t) {
  const z=(v.get(j)||0n)+t
  if (z) v.set(j,z)
  else v.delete(j)
}
function axpy(u,t,v) {
  if (t) for (const [j,x] of v) put(u,j,t*x)
  return u
}
const get=(v,i)=>v.get(i)||0n
const E=i=>new Map([[i,1n]])
function apply(v,op) {
  const w=new Map()
  for (const [i,x] of v) axpy(w,x,op[i])
  return w
}
function dot(a,b) {
  let z=0n
  for (const [i,x] of a) z+=x*get(b,i)
  return z
}
function equal(a,b) {
  assert.equal(a.size,b.size)
  for (const [i,x] of a) assert.equal(get(b,i),x)
}

// Euclidean row operations on [M^T | I].  When the first block
// has distinct leading positions, the zero rows on the left give
// all integral relations, even in the presence of torsion.
function kernel(ids,cols) {
  const pivots=new Map(), ker=[]
  for (const id of ids) {
    let a=new Map(cols[id]), v=E(id)
    while (a.size) {
      let j=-1
      for (const k of a.keys()) if (k>j) j=k
      if (!pivots.has(j)) {
        pivots.set(j,[a,v])
        break
      }
      const [b,w]=pivots.get(j)
      const q=get(a,j)/get(b,j)
      axpy(a,-q,b)
      axpy(v,-q,w)
      if (a.has(j)) {
        assert(abs(get(a,j))<abs(get(b,j)))
        pivots.set(j,[a,v])
        a=b
        v=w
      }
    }
    if (a.size===0) {
      assert(v.size && !apply(v,cols).size)
      ker.push(v)
    }
  }
  assert.equal(ker.length+pivots.size,ids.length)
  return ker
}
function rank(rows) {
  if (!rows.length) return 0
  const m=rows.map(r=>new Map(r.map((x,j)=>[j,x])
    .filter(([,x])=>x!==0n)))
  const ids=m.map((_,i)=>i)
  return m.length-kernel(ids,m).length
}
function mask(v) {
  let s=0n
  for (const [i,t] of v) if (t&1n) s|=1n<<BigInt(i)
  return s
}
class Space {
  constructor() { this.B=new Map() }
  get size() { return this.B.size }
  insert(x,w=0n) {
    while (x) {
      const l=x&-x
      if (!this.B.has(l)) {
        this.B.set(l,[x,w])
        return null
      }
      const [a,b]=this.B.get(l)
      x^=a
      w^=b
    }
    return w
  }
}

function parse(raw,dim,neg) {
  const lines=raw.toString('ascii').trimEnd().split('\n')
  let at=0
  const next=()=>lines[at++].split(' ')
  const [done,n,h,piv,count,num,time]=next()
  assert(done==='done' && +n===dim && +h===neg && +piv>=0)
  assert(time==='0')
  const gr=[], d=[], e=[], x=[], f=[]
  for (let i=0;i<+count;i++) {
    const [v,b,q,a,s,y]=next()
    assert(v==='v' && (+a===0 || +a===1 && +b===0))
    assert(BigInt(s).toString(2).split('1').length-1===+b+neg)
    assert(BigInt(y)>=0n && BigInt(y)<1n<<BigInt(2*dim))
    gr.push([+b,+q])
    d.push(new Map())
    e.push(new Map())
    x.push(new Map())
    f.push(0n)
  }
  for (let k=0;k<+num;k++) {
    const [op,s,t,raw]=next(), a=+s, b=+t
    const [cols,dh,dq]={d:[d,1,0],e:[e,-2,-4],x:[x,0,-2]}[op]
    const v=BigInt(raw)
    assert(v!==0n && !cols[a].has(b))
    assert(op!=='e' || v%2n===0n)
    assert(gr[b][0]-gr[a][0]===dh)
    const u=gr[b][1]-gr[a][1]-dq
    assert(u>=0 && u%2===0)
    if (!u) cols[a].set(b,v)
  }
  const [sq,len]=next()
  assert(sq==='square')
  for (let k=0;k<+len;k++) {
    const [op,s,t]=next(), a=+s, b=+t
    assert(op==='f' && gr[a][0]+2===gr[b][0])
    assert(gr[a][1]===gr[b][1])
    const v=1n<<BigInt(b)
    assert(!(v&f[a]))
    f[a]|=v
  }
  assert.equal(at,lines.length)
  const G=(h,q)=>gr.flatMap(([i,j],k)=>i===h&&j===q?[k]:[])
  return {gr,d,e,x,f,G}
}

// Direct ordered-pair version of the quadratic correction.
function square(w,c) {
  const {d,f,G}=c
  const support=[...w.keys()].filter(i=>get(w,i)&1n)
    .sort((a,b)=>a-b)
  let ans=0n
  for (let j=0;j<support.length;j++) {
    const y=support[j]
    ans^=f[y]
    for (let i=0;i<j;i++) {
      for (const [a,s] of d[support[i]]) if (s&1n)
        for (const [b,t] of d[y]) if ((t&1n) && a>=b)
          for (const [k,z] of d[a]) {
            const ctr=a===b ? z*(z-1n)/2n : z*get(d[b],k)
            if (ctr&1n) ans^=1n<<BigInt(k)
          }
    }
  }
  let rem=ans, test=0n
  for (const i of G(2,1)) {
    const flag=1n<<BigInt(i)
    if (flag&ans) {
      test^=mask(d[i])
      rem^=flag
    }
  }
  assert(rem===0n && !test)
  return ans
}

function verify(raw,dim,neg,claim,cert) {
  const c=parse(raw,dim,neg), {gr,d,e,x,G}=c
  for (let i=0;i<gr.length;i++) {
    assert(!apply(d[i],d).size)
    equal(apply(d[i],e),apply(e[i],d))
    equal(apply(d[i],x),apply(x[i],d))
  }
  const U=G(0,1), V=G(0,-1), T=G(2,3)
  const D=G(-3,-3), Z=kernel(T,d)
  const Eimg=G(-1,-1).map(i=>d[i]).concat(Z.map(z=>apply(z,e)))
  const dual=[]
  for (const i of V) dual[i]=new Map()
  Eimg.forEach((v,j)=>{
    for (const [i,t] of v) dual[i].set(j,t)
  })
  const gamma=kernel(V,dual)
  const system=[]
  for (const i of U) system[i]=axpy(new Map(d[i]),1n,e[i])
  for (const i of D) system[i]=d[i]
  const all=kernel([...D,...U],system)
  const w=all.map(a=>new Map([...a].filter(([i])=>gr[i][0]===0)))
    .filter(a=>a.size)
  for (const z of kernel(U,d)) {
    const y=apply(apply(z,x),x)
    if (!y.size) continue
    const ids=G(-1,-3), m=[...d]
    m.push(y)
    const ker=kernel([...ids,gr.length],m)
    let h=0n
    for (const t of ker) h=gcd(h,get(t,gr.length))
    assert.equal(h,1n)
  }
  let before=0n
  const mat=w.map(a=>{
    const y=apply(a,x)
    assert(!apply(a,d).size && !apply(y,d).size)
    return gamma.map(g=>{
      const v=dot(y,g)
      before=gcd(before,v)
      return v
    })
  })
  const space=new Space(), out=new Space()
  for (const i of G(1,1)) space.insert(mask(d[i]))
  for (const i of G(2,1)) out.insert(mask(d[i]))
  const base=space.size
  const target=G(2,1).length-base-out.size
  let delta=2n*before
  for (let i=0;i<w.length;i++) {
    const rel=space.insert(square(w[i],c),1n<<BigInt(i))
    if (rel===null) continue
    for (let j=0;j<gamma.length;j++) {
      let v=0n
      for (let k=0;k<=i;k++)
        if (rel&(1n<<BigInt(k))) v+=mat[k][j]
      delta=gcd(delta,v)
    }
  }
  assert.equal(before,BigInt(claim.gcd_e))
  assert.equal(delta,BigInt(claim.delta))
  assert.equal(rank(mat),claim.r)
  assert.equal(claim.dim_u,U.length)
  assert.equal(claim.dim_v,V.length)
  assert.equal(claim.G,gamma.length)
  assert.equal(claim.chains,gr.length)
  assert.equal(claim.target,target)
  assert.equal(claim.rank_sq_w,space.size-base)
  assert.equal(claim.decision,delta===1n?'open':'obstructed')
  // A projection may retain redundant vectors.  W is a generator
  // count in the producer's basis, not an invariant dimension.
  if (cert) {
    const vector=arr=>new Map(arr.map(([i,x])=>[i,BigInt(x)]))
    const a=vector(cert.w), b=vector(cert.b), g=vector(cert.g)
    for (const i of a.keys()) assert(U.includes(i))
    for (const i of b.keys()) assert(D.includes(i))
    for (const i of g.keys()) assert(V.includes(i))
    assert(!apply(a,d).size && !apply(g,dual).size)
    equal(apply(a,e),apply(b,d))
    let m=0n
    for (const i of cert.p) {
      assert(G(1,1).includes(i))
      m^=mask(d[i])
    }
    assert.equal(square(a,c),m)
    assert.equal(abs(dot(g,apply(a,x))),delta)
  } else assert(delta===0n)
}
module.exports=verify
