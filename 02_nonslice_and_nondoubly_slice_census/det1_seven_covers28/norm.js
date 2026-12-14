'use strict'
const assert=require('node:assert/strict')
const {power,prime,range,gauss,mod,value,primitive}=
  require('./fox.js')

function norm({p:q,poly:f,factor:g,bad}) {
  assert(q===25 || prime(q))
  const step=q===25?5:1
  const zero=()=>Array(q).fill(0n)
  const vanishes=a=>a.every((x,i)=>x===a[i%step])
  function lift(a) {
    assert(a.length===q-step && a.every(Number.isSafeInteger))
    return a.map(BigInt).concat(Array(step).fill(0n))
  }
  function acc(y,u,v,conj=false) {
    const live=range(q).filter(j=>v[j]!==0n)
    for (let i=0;i<q;i++) {
      if (u[i]===0n) continue
      for (const j of live) {
        const k=(i+(conj?q-j:j))%q
        y[k]+=u[i]*v[j]
      }
    }
    return y
  }
  const F=f.map(lift)
  let Y
  if (g!==null) {
    assert(bad===undefined)
    const G=g.map(lift)
    assert.equal(2*G.length-1,F.length)
    Y=F.map(zero)
    G.forEach((a,i)=>G.forEach((b,j)=>{
      acc(Y[i+G.length-1-j],a,b,true)
    }))
  } else {
    Y=F.slice().reverse().map(a=>[a[0],...a.slice(1).reverse()])
    quartic(f,q,...bad)
  }
  for (const v of [Y[0],Y.at(-1),F[0],F.at(-1)]) {
    assert(!vanishes(v))
  }
  F.forEach((v,i)=>{
    const a=acc(zero(),Y[0],v), b=acc(zero(),F[0],Y[i])
    assert(vanishes(a.map((x,j)=>x-b[j])))
  })
}

function quartic(f,q,p,z) {
  assert(prime(p) && p<10000 && primitive(z,q,p))
  if (q===2) assert.equal((p-1)%32,0)
  const c=f.map(r=>value(r,z,p))
  assert.equal(c.length,5)
  assert(c[4]!==0)
  // The quotient is a field iff x^(p^4) = x and the fixed
  // subspace of Frobenius has dimension 1 (squarefree case).
  function prod(a,b) {
    const y=Array(7).fill(0)
    a.forEach((u,i)=>b.forEach((v,j)=>y[i+j]+=u*v))
    for (let k=6;k>=4;k--) {
      const t=mod(y[k],p)*power(c[4],p-2,p)%p
      c.forEach((v,j)=>y[k-4+j]-=v*t)
    }
    return y.slice(0,4).map(x=>mod(x,p))
  }
  const x=[0,1,0,0]
  let a=x
  for (let i=1;i<p;i++) a=prod(a,x)
  const b=prod(a,a)
  const cols=[a,b,prod(a,b)]
  const matrix=cols.map((v,j)=>v.map((t,i)=>mod(t-+(j+1===i),p)))
  assert(range(4).some(k=>gauss(matrix.map(
    row=>row.filter((_,i)=>i!==k)),p)!==0))
  let tmp=x
  for (let i=0;i<4;i++)
    tmp=range(4).map(j=>mod((j?0:tmp[0])+
      cols.reduce((s,v,h)=>s+v[j]*tmp[h+1],0),p))
  assert.deepEqual(tmp,x)
}

module.exports=norm
