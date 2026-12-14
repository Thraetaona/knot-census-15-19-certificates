'use strict'
const assert=require('node:assert/strict')
const eq=assert.deepStrictEqual
const {N,conj,plus,mul,neg,det,inv,product,scale,inverse}
  =require('./facets/project')
const mod=(x,p)=>(x%p+p)%p||0
const transpose=A=>A[0].map((_,j)=>A.map(r=>r[j]))
const mm=(X,Y,p=3)=>X.map(r=>transpose(Y).map(s=>
  mod(s.reduce((a,t,i)=>a+t*r[i],0),p)))
function rank(A,p=3) {
  const a=A.map(r=>r.slice())
  let n=0
  for (let j=a[0].length-1;j>=0;j--) {
    const k=a.findIndex((r,i)=>i>=n && mod(r[j],p))
    if (k<0) continue
    const z=a[k]
    a[k]=a[n]
    a[n]=z
    for (let i=n+1;i<a.length;i++) if (a[i][j]) {
      const u=a[i][j]
      for (let h=0;h<=j;h++) {
        a[i][h]=mod(a[i][h]*z[j]-z[h]*u,p)
      }
    }
    n++
  }
  return n
}

function tangent(Y,t,e) {
  // Work projectively over (Z/9)[i] and differentiate by
  // comparing a lift to its 3-times-matrix-unit perturbations.
  const hi=x=>Math.floor(x/9)
  const code=(x,y)=>mod(x,9)+9*mod(y,9)
  const a=(u,v)=>code(u+v,hi(u)+hi(v))
  const opposite=u=>code(-u,-hi(u))
  const b=(u,v)=>code(u*v-hi(u)*hi(v),u*hi(v)+v*hi(u))
  const sigma=x=>code(x,-hi(x))
  const pp=(x,y,z)=>{
    if (z) y=y.map(sigma)
    return [0,1,2,3].map(i=>
      a(b(x[i&2],y[i&1]),b(x[(i&2)+1],y[(i&1)+2])))
  }
  const adj=([x,y,z,h])=>[h,opposite(y),opposite(z),x]
  const back=x=>e?adj(x).map(sigma):adj(x)
  const G=Y.map(g=>g.map(v=>v%3+9*Math.floor(v/3)))
  function diff(A) {
    const out=[]
    const defect=([r,s,t,u])=>{
      const q=inv(u%3+3*(hi(u)%3))
      assert(q>0)
      for (const y of [a(r,opposite(u)),s,t]) {
        eq(y%3,0)
        eq(hi(y)%3,0)
        const x=mul(q,y%9/3+hi(y))
        out.push(x%3,Math.floor(x/3))
      }
    }
    let L=[1,0,0,1], w=0,h=0
    for (const [i,z] of t.entries()) {
      let g=A[Math.abs(z)-1]
      if (z<0) g=back(g)
      const M=pp(g,A[i],e)
      const B=pp(A[(i+1)%t.length],g,e)
      defect(pp(M,adj(B),0))
      L=pp(g,L,e)
      h^=e
      w+=Math.sign(z)
    }
    for (let i=0;i<Math.abs(w);i++) {
      L=pp(L,w>0?back(A[0]):A[0],h)
      h^=e
    }
    eq(h,0)
    defect(L)
    return out
  }
  const base=diff(G)
  const C=[]
  for (const j of N(t.length)) for (const k of N(6)) {
    const s=[1,0,0,1], v=k%3
    s[v]+=k<3?3:27
    const A=G.slice()
    A[j]=pp(s,G[j],false)
    C.push(diff(A).map((x,i)=>mod(x-base[i],3)))
  }
  const n=C.length-6
  // Principal dimensions are checked with stacked block rows.
  const blocks=[]
  for (const g of Y) {
    const D=basis.map(x=>unpack(ad(g,x,e)).map((a,k)=>
      mod(a-unpack(x)[k],3)))
    blocks.push(...transpose(D))
  }
  eq(rank(blocks),6)
  return [n-rank(C.map(x=>x.slice(0,-6))),n-rank(C)]
}

const three=[[1,0,0,2],[0,1,0,0],[0,0,1,0]]
const basis=three.concat(three.map(a=>scale(3,a)))
function ad(g,x,e=1) {
  return product(product(g,x,e),inverse(g))
}
const unpack=a=>a.slice(0,3).flatMap(x=>[x%3,Math.floor(x/3)])
const tr=a=>plus(a[0],a[3])
function compare(Y,words,A,J,B) {
  const g=Y[0], H=product(g,g,1)
  const x=scale(2,H)
  x[0]=plus(x[0],neg(tr(H)))
  x[3]=plus(x[3],neg(tr(H)))
  eq(ad(g,x),x)
  const U=words.map(w=>w.reduceRight((y,i)=>ad(Y[i],y),x))
  const T=transpose(U.map(unpack))
  eq(rank(T),6)
  for (const [i,h] of Y.entries()) {
    const L=transpose(U.map(v=>unpack(ad(h,v))))
    eq(mm(T,A[i]),L)
  }
  const D=transpose(U.map(v=>unpack(scale(3,v))))
  const form=U.map(s=>U.map(t=>tr(product(s,t))%3))
  const up=(a,b)=>{
    const test=h=>b.map(r=>r.map(t=>(t*h)%3))
    const k=a.flat().findIndex(Boolean)
    assert(k>=0)
    eq(a,test(a.flat()[k]===b.flat()[k]?1:2))
  }
  up(mm(T,J),D)
  up(B,form)
  eq(rank(B),6)
}

module.exports={mod,transpose,mm,rank,tangent,compare}
