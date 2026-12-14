'use strict'
const assert=require('node:assert/strict')
const fs=require('node:fs')
const eq=assert.deepStrictEqual
const seq=n=>Array.from({length:n},(_,i)=>i)

// Characteristic zero.  Use a triangular second generator
// over the algebra r=2u, s=2a, r^4=8r^2+4, s^2=rs-4.
const blank=()=>Array(8).fill(0n)
const gcd=(a,b)=>b?gcd(b,a%b):a<0n?-a:a
function frac(v,n) {
  const h=v.reduce(gcd,n)
  assert(n>0n && h>0n)
  return [v.map(y=>y/h),n/h]
}
function unit(c=1,k=0,n=1) {
  const v=blank()
  v[k]=BigInt(c)
  return frac(v,BigInt(n))
}
function from(row) {
  assert(row.length===5 && row.every(Number.isSafeInteger))
  assert(row[4]%11 && row[4]%5)
  const v=blank()
  for (let i=0;i<4;i++) v[i]=BigInt(row[i])<<(3n-BigInt(i))
  return frac(v,8n*BigInt(row[4]))
}
function plus([a,p],[b,q]) {
  return frac(a.map((x,i)=>x*q+b[i]*p),p*q)
}
function neg([a,p]) {
  return [a.map(x=>-x),p]
}
function times([a,p],[b,q]) {
  const v=[blank(),blank(),blank()]
  for (let i=0;i<8;i++) for (let j=0;j<8;j++) {
    v[(i>>2)+(j>>2)][(i&3)+(j&3)]+=a[i]*b[j]
  }
  for (let i=0;i<=6;i++) {
    v[1][i+1]+=v[2][i]
    v[0][i]-=4n*v[2][i]
  }
  for (const row of v.slice(0,2)) for (let i=7;i>=4;i--) {
    row[i-2]+=8n*row[i]
    row[i-4]+=4n*row[i]
  }
  return frac(v[0].slice(0,4).concat(v[1].slice(0,4)),p*q)
}
const zero=unit(0),one=unit(),u=unit(1,1,2),a=unit(1,4,2)
const eye=[one,zero,zero,one]
const adj=([x,y,z,t])=>[t,neg(y),neg(z),x]
function mm(g,h) {
  return seq(4).map(j=>{
    const k=j&1,i=j&2
    return plus(times(g[i],h[k]),times(g[i+1],h[k+2]))
  })
}
function exact(v,weights,t,i) {
  const d=plus(u,neg(a)), b=plus(v,neg(times(u,d)))
  const X=[zero,unit(-1),one,u],Y=[a,b,zero,d]
  const table=[eye,X,Y,mm(X,Y)]
  const A=weights.map(row=>seq(4).map(j=>
    row.map((x,k)=>times(from(x),table[k][j])).reduce(plus)))
  eq(A[0],X)
  eq(A[i],Y)
  const h=mm(X,Y)
  eq(plus(h[0],h[3]),v)
  let pref=eye,exp=0
  for (let j=t.length-1;j>=0;j--) {
    const g=A[j]
    eq(plus(g[0],g[3]),u)
    eq(mm(g,adj(g)),eye)
    const q=A[Math.abs(t[j])-1]
    const z=t[j]>0?q:adj(q)
    eq(mm(mm(z,g),adj(z)),A[(j+1)%t.length])
    pref=mm(pref,z)
    exp+=Math.sign(t[j])
  }
  for (let j=0;j<Math.abs(exp);j++)
    pref=mm(exp>0?adj(X):X,pref)
  eq(pref,eye)
}

function field(p) {
  const m=x=>(x%p+p)%p||0
  const inv=x=>seq(p).find(r=>m(x*r)===1)
  const sub=(a,b)=>a.map((x,i)=>m(x-b[i]))
  const det=([a,b,c,d])=>m(a*d-b*c)
  const adj=([a,b,c,d])=>[d,m(-b),m(-c),a]
  const mul=([a,b,c,d],[e,f,g,h])=>
    [a*e+b*g,a*f+b*h,c*e+d*g,c*f+d*h].map(m)
  const tr=g=>m(g[0]+g[3])
  const val=(r,w)=>m(r.slice(0,4).reduceRight((x,c)=>
    m(x*w+c),0)*inv(r[4]))
  const sl=seq(p**4).map(j=>seq(4).map(i=>
    Math.floor(j/p**i)%p)).filter(x=>det(x)===1)
  const specialize=(W,t,r,A,B)=>{
    const z=[ [1,0,0,1],A,B,mul(A,B) ]
    eq(rank(z),4)
    const s=W.map(row=>seq(4).map(j=>m(row.reduce((x,g,i)=>
      x+val(g,r)*z[i][j],0))))
    for(const [j,x] of t.entries()) {
      eq(det(s[j]),1)
      const b=s[Math.abs(x)-1],h=x>0?b:adj(b)
      eq(mul(h,s[j]),mul(s[(j+1)%s.length],h))
    }
    return s
  }
  function rank(rows) {
    const v=rows.map(row=>row.map(m))
    let i=0
    for(let j=0;j<v[0].length && i<v.length;j++) {
      const k=v.findIndex((r,h)=>h>=i && r[j])
      if(k<0)continue
      ;[v[i],v[k]]=[v[k],v[i]]
      const z=inv(v[i][j])
      for(let h=i+1;h<v.length;h++) {
        const f=v[h][j]*z
        v[h]=v[h].map((x,r)=>m(x-f*v[i][r]))
      }
      i++
    }
    return i
  }
  return {m,inv,sub,det,adj,mul,tr,val,sl,specialize,rank}
}

const five=field(5), eleven=field(11)
function reduce(v,W,t) {
  const {sl,specialize,val,mul,tr}=five
  const X=[0,4,1,1]
  const Y=sl.find(g=>tr(g)===1 && tr(mul(X,g))===val(v,1))
  const s=specialize(W,t,1,X,Y)
  const todo=[[1,0,0,1]], done=new Set(todo.map(String))
  for (const g of todo) for (const h of s) {
    const w=mul(g,h)
    if (!done.has(String(w))) {
      todo.push(w)
      done.add(String(w))
    }
  }
  eq(done.size,120)
}

const F=eleven
const E=[1,0,0,1]
function adjoint(gs,t) {
  const {m,rank,adj,sub,mul}=F
  const sum=(a,b)=>a.map((x,j)=>m(x+b[j]))
  const ad=(x,y)=>mul(mul(x,y),adj(x))
  const n=t.length,z=[0,0,0,0]
  const basis=[[1,0,0,10],[0,1,0,0],[0,0,1,0]]
  function delta(j) {
    const w=seq(n).map(i=>i===(j/3|0)?basis[j%3]:z)
    let r=z
    const out=[]
    let b=0
    for (const [i,x] of t.entries()) {
      const h=Math.abs(x)-1
      const l=x>0?i:(i+1)%n
      const k=x>0?(i+1)%n:i
      const a=sum(w[h],ad(gs[h],w[l]))
      const c=sum(w[k],ad(gs[k],w[h]))
      out.push(...sub(a,c).slice(0,3))
      r=x>0?sum(w[h],ad(gs[h],r)):ad(adj(gs[h]),sub(r,w[h]))
      b+=Math.sign(x)
    }
    for(let i=0;i<Math.abs(b);i++) r=b>0?
        ad(adj(gs[0]),sub(r,w[0])):sum(w[0],ad(gs[0],r))
    return out.concat(r.slice(0,3))
  }
  eq(rank(seq(3*n).map(delta)),3*n-3)
}

function cmp(a,b) {
  for(let i=0;i<a.length;i++) if(a[i]!==b[i]) return a[i]-b[i]
  return 0
}
function action([a,b,c,d]) {
  return seq(12).map(i=>{
    const x=i===11?a:a*i+b, y=i===11?c:c*i+d
    return F.m(y)===0?11:F.m(x*F.inv(y))
  })
}
const signed=F.sl.slice().sort((a,b)=>
  cmp(action(a),action(b))||cmp(a,b))
const position=new Map(signed.map((g,i)=>[String(g),i>>1]))
function find(W,t,v,ids,j) {
  const {m,mul,tr,rank,val,specialize}=F
  for (let h=0;h<2;h++) for(let w=0;w<2;w++) {
    const a=signed[2*ids[0]+h],b=signed[2*ids[j]+w]
    const u=tr(a)
    if (tr(b)!==u || tr(mul(a,b))!==val(v,u)) continue
    eq(m(4*u**4-8*u**2-1),0)
    assert(m(16*u**3-16*u))
    const g=specialize(W,t,u,a,b)
    eq(g.map(x=>position.get(String(x))),ids)
    const der=([i,j,k,l])=>[l,-k,-j,i]
    const cov=([i,j,k,l])=>[i,k,j,l]
    const z=[0,0,0,0]
    eq(rank([der(a).concat(z),z.concat(der(b)),E.concat(z),
             z.concat(E),cov(b).concat(cov(a))]),5)
    adjoint(g,t)
    return
  }
  assert.fail('no lifted point')
}
function proof(remaining) {
  const raw=fs.readFileSync('integral.jsonl','utf8')
  const records=raw.trim().split(/\r?\n/).map(JSON.parse)
  eq(records.length,8)
  for (const [r,row] of records.entries()) {
    const [i,k,y,t,j,f,v,w]=row
    eq(i,r)
    eq(remaining[i],[k,t,y])
    eq(f,[-1,0,-8,0,4])
    exact(from(v),w,t,j)
    find(w,t,v,y,j)
    reduce(v,w,t)
  }
  console.log('PASS Node, exact quadratic matrices over quartic,',
              'Fox tangent ranks, reductions at 11 and 5')
}
module.exports={proof}
