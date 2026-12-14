'use strict'
const assert=require('node:assert/strict')
const fs=require('node:fs')
const eq=(a,b)=>assert.deepStrictEqual(a,b)
const read=f=>fs.readFileSync(f,'utf8')
const data=f=>JSON.parse(read(f))
const N=n=>Array.from({length:n},(_,i)=>i)
const root='icosa/eleven/boundary/'
const seq=data(root+'start.json')
const kit=root+'eight/six/seven/affine/base/kit/'
const rows=data(kit+'unknown_census_11383.json').rows
const pd=rows.find(x=>x[0]==='19nh_000122860').at(-1)
function word(pd) {
  const pairs=new Map(), opp=[]
  pd.flatMap(s=>Array.from(s)).forEach((x,i)=>{
    if (pairs.has(x)) {
      const j=pairs.get(x)
      opp[i]=j
      opp[j]=i
    } else pairs.set(x,i)
  })
  const seq=[]
  let g=0
  for (let i=0; i<2*pd.length; i++) {
    seq.push(g)
    g=opp[g^2]
  }
  eq(g,0)
  eq(new Set(seq).size,2*pd.length)
  return seq.filter(u=>!(u&1)).map(u=>{
    const w=seq.findIndex(v=>(v&1)&&(v>>2)===(u>>2))
    const j=seq.slice(0,w).filter(z=>!(z&1)).length
    const s=(seq[w]-u+4)%4===3?1:-1
    return s*(1+j%pd.length)
  })
}
const t=word(pd)

function matrices(K) {
  const {add,mul,neg,zero,one}=K
  const id=[one,zero,zero,one]
  const tr=g=>add(g[0],g[3])
  const adj=([a,b,c,d])=>[d,neg(b),neg(c),a]
  const det=([a,b,c,d])=>add(mul(a,d),neg(mul(b,c)))
  const sum=(a,b)=>a.map((x,i)=>add(x,b[i]))
  const times=(x,a)=>a.map(y=>mul(x,y))
  const prod=(a,b)=>N(4).map(i=>{
    const j=i&2,k=i&1
    return add(mul(a[j],b[k]),mul(a[j+1],b[2+k]))
  })
  const inv=a=>times(K.inv(det(a)),adj(a))
  const conj=(a,b)=>prod(prod(a,b),inv(a))
  function verify(w,d) {
    let g=id, corr=0, s=one
    for (const [i,x] of t.entries()) {
      const h=w[Math.abs(x)-1]
      const v=w[(i+1)%w.length], u=w[i]
      eq(tr(u),one)
      eq(det(u),d)
      eq(prod(h,x>0?u:v),prod(x>0?v:u,h))
      g=prod(x>0?h:adj(h),g)
      corr+=Math.sign(x)
      if (x<0) s=mul(s,d)
    }
    for (let k=0;k<Math.abs(corr);k++) {
      g=prod(g,corr>0?adj(w[0]):w[0])
      if (corr>0) s=mul(s,d)
    }
    eq(g,times(s,id))
  }
  function evaluate(a,b,d,v,table,index=1) {
    const e=[id,a,b,prod(a,b)]
    eq(tr(e[3]),v)
    const z=times(zero,id)
    const w=table.map(row=>row.map((x,i)=>times(x,e[i]))
      .reduce(sum,z))
    eq(w[0],a)
    eq(w[index],b)
    verify(w,d)
    return w
  }
  return {id,tr,det,prod,sum,times,inv,conj,evaluate}
}

const abs=x=>x<0n?-x:x
const gcd=(x,y)=>y===0n?abs(x):gcd(y,x%y)
function alg(x,y,d=1n) {
  const g=gcd(gcd(x,y),d)
  assert(d>0n)
  return [x/g,y/g,d/g]
}
// Exact arithmetic in Q(sqrt(2)), then adjoin r with r^2 = r-D.
const O=alg(0n,0n), I=alg(1n,0n)
let D=alg(6n,4n)
let disc=2n
const pl=([x,y,d],[a,b,c])=>alg(x*c+a*d,y*c+b*d,d*c)
const tm=([x,y,d],[a,b,c])=>alg(x*a+disc*y*b,x*b+y*a,d*c)
const mn=([x,y,d])=>alg(-x,-y,d)
function C([a,b,d]) {
  if (disc===2n) return alg(BigInt(a+6*b),BigInt(4*b),BigInt(d))
  assert(d%11&&d%2)
  return alg(BigInt(2*a-5*b),BigInt(b),BigInt(2*d))
}
const base=x=>[x,O]
const L={
  zero:base(O),one:base(I),
  neg:([x,y])=>[mn(x),mn(y)],
  add:([x,y],[a,b])=>[pl(x,a),pl(y,b)],
  mul:([x,y],[a,b])=>[pl(tm(x,a),mn(tm(D,tm(y,b)))),
    pl(pl(tm(x,b),tm(y,a)),tm(y,b))]
}
function exact(z,words,i=1) {
  const r=[O,I], {one,zero,add,neg}=L
  const s=add(one,neg(r))
  const v=C(z)
  if (disc===2n) eq(v,alg(22n,15n,2n))
  else eq(v,alg(-95n,-19n,10n))
  const h=base(pl(pl(v,mn(I)),pl(D,D)))
  const a=[r,zero,one,s]
  const b=[r,h,zero,s]
  const w=words.map(row=>row.map(x=>base(C(x))))
  matrices(L).evaluate(a,b,base(D),base(v),w,i)
}

const F={
  zero:0,one:1,
  add:(a,b)=>(a+b)%3+3*((Math.floor(a/3)+Math.floor(b/3))%3),
  mul:(a,b)=>{
    const r=a%3, s=(a-r)/3, x=b%3, y=(b-x)/3
    return (r*x-s*y+6)%3+3*((r*y+s*x)%3)
  },
  neg:x=>F.mul(2,x),
  inv:x=>{
    const a=F.mul(x,x)
    const r=F.mul(F.mul(a,a),F.mul(a,x))
    eq(F.mul(x,r),1)
    return r
  }
}
const M=matrices(F),field9=F
function rank(m,F=field9) {
  const a=m.map(x=>x.slice())
  let r=0
  for (let i=0;i<a[0].length&&r<a.length;i++) {
    const j=a.findIndex((v,k)=>k>=r&&v[i])
    if (j<0) continue
    ;[a[r],a[j]]=[a[j],a[r]]
    const u=F.inv(a[r][i])
    for (let h=r+1;h<a.length;h++) {
      if (!a[h][i]) continue
      const x=F.neg(F.mul(u,a[h][i]))
      for (let k=i;k<a[h].length;k++)
        a[h][k]=F.add(a[h][k],F.mul(x,a[r][k]))
    }
    r++
  }
  return r
}
function baseGroup() {
  const gens=[
    [[1,2,0,3,4,5],[1,1,0,1]],
    [[0,1,2,4,5,3],[1,3,0,1]],
    [[1,3,2,0,4,5],[1,0,1,1]]
  ]
  const norm=g=>M.times(F.inv(g.find(Boolean)),g)
  const seen=new Map([[String(N(6)),M.id]])
  for (const [a,w] of seen) for (const [g,h] of gens) {
    const u=String(a.split(',').map(i=>g[i]))
    const v=norm(M.prod(h,w))
    if (seen.has(u)) eq(seen.get(u),v)
    else seen.set(u,v)
  }
  eq(seen.size,360)
  eq(new Set([...seen.values()].map(String)).size,360)
  return [...seen.keys()].sort().map(k=>seen.get(k))
}
const G=baseGroup()

function infinitesimal(w,M=matrices(field9),F=field9) {
  // Propagate logarithmic derivatives by adjoint transport.
  const {id,prod,inv,sum,conj}=M
  const z=[0,0,0,0]
  const b=[[0,1,0,0],[0,0,1,0],[1,0,0,F.neg(1)]]
  const compose=([g,x],[h,y])=>[prod(g,h),sum(x,conj(g,y))]
  const back=([g,x])=>[inv(g),conj(inv(g),x).map(F.neg)]
  const columns=N(3*w.length).map(j=>{
    const y=w.map((g,k)=>[g,3*k<=j&&j<3*k+3?b[j%3]:z])
    let lon=[id,z], n=0
    const out=[]
    for (const [i,s] of t.entries()) {
      const u=y[Math.abs(s)-1], h=s>0?u:back(u)
      const a=compose(compose(h,y[i]),back(h))
      const v=y[(i+1)%w.length]
      eq(a[0],v[0])
      out.push(...sum(a[1],v[1].map(F.neg)))
      lon=compose(h,lon)
      n+=Math.sign(s)
    }
    for (let i=0;i<Math.abs(n);i++)
      lon=compose(lon,n>0?back(y[0]):y[0])
    eq(lon[0],id)
    return out.concat(lon[1])
  })
  eq(rank(columns,F),54)
}
function nine(ids,z,words) {
  const {times,det,tr,prod,evaluate,id}=M
  const w=ids.map(j=>times(F.inv(tr(G[j])),G[j]))
  const [a,b]=w, d=det(a)
  eq(F.mul(d,d),2)
  const subst=([x,y,n])=>F.mul(F.inv(n%3),
    F.add((x%3+3)%3,F.mul(d,(y%3+3)%3)))
  eq(rank([id,a,b,prod(a,b)]),4)
  eq(evaluate(a,b,d,subst(z),words.map(x=>x.map(subst))),w)
  const args=[a,b]
  const jac=N(8).map(j=>{
    const [x,y]=args.map((_,i)=>N(4).map(k=>+(4*i+k===j)))
    const deriv=(u,h)=>F.add(det(u),F.neg(det(M.sum(u,h))))
    return [tr(x),tr(y),deriv(a,x),deriv(b,y),
      F.add(tr(prod(a,y)),tr(prod(x,b)))]
  })
  eq(rank(jac),5)
  infinitesimal(w)
}
function seven(z,words) {
  const mod=x=>(x%7+7)%7||0
  const K={one:1,zero:0,add:(a,b)=>mod(a+b),
    neg:a=>mod(-a),mul:(a,b)=>mod(a*b)}
  const S=matrices(K)
  function subst([a,b,n]) {
    // 46 is a root of D^2 - 12 D + 4 modulo 49.
    let v=a+46*b
    if (!(n%7)) {
      eq(Math.abs(v%7),0)
      n/=7
      v/=7
    }
    assert(n%7)
    eq(n&(n-1),0)
    return mod(v*n**5)
  }
  eq(subst(z),2)
  const w=S.evaluate([1,3,1,0],[1,4,6,0],4,2,
    words.map(x=>x.map(subst)))
  const seen=new Map([[String(S.id),S.id]])
  const norm=g=>S.times(mod(g.find(Boolean)**5),g)
  for (const u of seen.values()) for (const g of w) {
    const v=norm(S.prod(g,u))
    seen.set(String(v),v)
  }
  eq(seen.size,168)
}
const done=[]
for (const line of read('integral.jsonl').trim().split(/\r?\n/)) {
  const [j,k,ids,s,i,f,z,words]=JSON.parse(line)
  eq(k,'19nh_000122860')
  eq(seq[j],['a6',k,ids])
  eq(i,1)
  eq(f,[4,-12,1])
  eq(z,[-2,15,8])
  eq(s,t)
  exact(z,words)
  nine(ids,z,words)
  seven(z,words)
  done.push(j)
}
eq(done,[22,24,26,28])
console.log('PASS Node exact matrices, ranks and images',done)

// Independent listing of determinant-one projective maps at 11.
const mod=x=>(x%11+11)%11||0
const K={one:1,zero:0,add:(x,y)=>mod(x+y),mul:(x,y)=>mod(x*y),
  neg:x=>mod(-x),inv:x=>N(11).find(y=>mod(x*y)===1)}
const J=matrices(K)
function projective() {
  const h=new Map()
  for (const j of N(11**4)) {
    const g=N(4).map(i=>Math.floor(j/11**i)%11)
    if (J.det(g)!==1) continue
    const [a,b,c,d]=g
    const at=(x,y)=>mod(y)?mod(x*K.inv(mod(y))):11
    const u=N(11).map(x=>at(a*x+b,c*x+d)).concat(at(a,c))
    h.set(String(u),[u,g])
  }
  eq(h.size,660)
  const cmp=([x],[y])=>{
    const i=x.findIndex((s,k)=>s!==y[k])
    return i<0?0:x[i]-y[i]
  }
  return [...h.values()].sort(cmp).map(x=>x[1])
}
const lookup=projective()
function eleven(ids,z,words,i) {
  const w=ids.map(k=>{
    const u=lookup[k]
    assert(J.tr(u))
    return J.times(K.inv(J.tr(u)),u)
  })
  const a=w[0],b=w[i],d=J.det(a)
  eq(mod(d*d+5*d+5),0)
  assert(mod(2*d+5))
  const lift=([x,y,n])=>mod(mod(x+d*y)*K.inv(mod(n)))
  eq(rank([J.id,a,b,J.prod(a,b)],K),4)
  eq(J.evaluate(a,b,d,lift(z),words.map(x=>x.map(lift)),i),w)
  const jac=N(8).map(j=>{
    const x=N(4).map(k=>+(k===j))
    const y=N(4).map(k=>+(k+4===j))
    const det=(g,x)=>mod(J.det(J.sum(g,x))-J.det(g))
    return [J.tr(x),J.tr(y),det(a,x),det(b,y),
      J.tr(J.sum(J.prod(x,b),J.prod(a,y)))]
  })
  eq(rank(jac,K),5)
  infinitesimal(w,J,K)
}
function four(z,words,i) {
  // Nonzero F4 elements are w^j encoded as j+1.
  const H={one:1,zero:0,add:(x,y)=>x^y,neg:x=>x,
    mul:(x,y)=>x*y?(x+y-2)%3+1:0}
  const U=matrices(H)
  const small=([a,b,n])=>{
    assert(n%2)
    return (a&1)+2*(b&1)
  }
  eq(small(z),3)
  const w=U.evaluate([1,2,1,0],[1,1,2,0],2,3,
    words.map(x=>x.map(small)),i)
  const perm=g=>N(5).map(x=>{
    const [a,b,c,d]=g
    const p=x===4?a:H.mul(a,x)^b
    const q=x===4?c:H.mul(c,x)^d
    return q?H.mul(p,H.mul(q,q)):4
  })
  const reps=w.map(perm)
  const group=new Set([String(N(5))])
  for (const g of group) for (const u of reps) {
    eq(new Set(u).size,5)
    group.add(String(g.split(',').map(x=>u[x])))
  }
  eq(group.size,60)
}
D=alg(-5n,1n,2n)
disc=5n
const bars=read('icosa/eleven/bars.jsonl').trim()
  .split(/\r?\n/).map(row=>JSON.parse(row))
const finished=[]
for (const row of read('projective.jsonl').trim().split(/\r?\n/)) {
  const [j,k,ids,s,i,f,z,words]=JSON.parse(row)
  eq(k,'19nh_000122860')
  eq(bars[j],[k,ids,0])
  eq(i,6)
  eq(f,[5,5,1])
  eq(z,[-95,-19,5])
  eq(s,t)
  exact(z,words,i)
  eleven(ids,z,words,i)
  four(z,words,i)
  finished.push(j)
}
eq(finished,[12,13,14,15])
console.log('PASS Node at 11 and 4',finished)
