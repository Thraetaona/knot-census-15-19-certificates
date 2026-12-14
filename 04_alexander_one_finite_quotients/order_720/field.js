'use strict'
const assert=require('node:assert/strict')
const eq=assert.deepStrictEqual
const {N}=require('./facets/project')
const {transpose}=require('./infinitesimal')
const add=(a,b)=>a.map((v,i)=>v+b[i])
const scale=(a,k)=>a.map(v=>v*k)
function gcd(a,b) {
  if (a<0n) a=-a
  if (b<0n) b=-b
  while (b) [a,b]=[b,a%b]
  return a
}
const lcm=(a,b)=>a/gcd(a,b)*b

function expand(f,s,r) {
  // s*x = w + r
  let g=[f.at(-1)], a=1n
  for (const v of f.slice(0,-1).reverse()) {
    a*=s
    g=add(scale(g,r).concat(0n),[0n].concat(g))
    g[0]+=v*a
  }
  return g.map(x=>{
    eq(x%f.at(-1),0n)
    return x/f.at(-1)
  })
}

function field(f,s,r) {
  const n=f.length-1
  const g=expand(f,s,r)
  eq(g.at(-1),1n)
  const h=g.slice(0,-1)
  const zero=h.map(()=>0n)
  const real=x=>[x,...zero.slice(1)]
  const one=real(1n)
  const degree=N(n)
  const dot=(a,b)=>{
    const t=Array(n+n-1).fill(0n)
    for (let q=0;q<a.length;q++) {
      const x=a[q], y=b[q]
      for (let i=0;i<n;i++) if (x[i]) {
        for (let j=0;j<n;j++) t[i+j]+=x[i]*y[j]
      }
    }
    for (let i=n-2;i>=0;i--) {
      const c=t.pop()
      for (let j=0;j<n;j++) t[i+j]-=h[j]*c
    }
    return t
  }
  const times=(a,b)=>dot([a],[b])
  const decode=(v,D)=>{
    eq(v.length,n+1)
    const den=v.at(-1)
    assert(den>0n)
    let a=real(0n), t=D/den
    eq(t*den,D)
    const w=[r,1n,...zero.slice(2)]
    let q=one
    for (let i=0;i<n;i++) {
      if (i) {
        eq(t%s,0n)
        t/=s
        q=times(q,w)
      }
      a=add(a,scale(q,t*v[i]))
    }
    return a
  }
  const factor=v=>v.reduce((q,a)=>lcm(q,a.at(-1)),1n)
    *s**BigInt(n-1)
  const decodeM=(v,D)=>{
    eq(v.length,36)
    const u=v.map(x=>decode(x,D))
    return N(6).map(i=>u.slice(6*i,6*i+6))
  }
  const mm=(a,b)=>{
    const t=transpose(b)
    return a.map(r=>t.map(c=>dot(r,c)))
  }
  const ident=(u,d=6)=>N(d).map(i=>N(d).map(j=>i===j?u:zero))
  const tr=a=>a.reduce((v,r,i)=>add(v,r[i]),zero)
  const map=(x,fun)=>x.map(r=>r.map(fun))
  const stretch=(x,k)=>map(x,v=>scale(v,k))
  return {n,degree,g,zero,real,one,dot,times,factor,decode,
          decodeM,mm,ident,tr,map,stretch}
}

function exact(f,rows,t,J,B,d,cubic) {
  const n=f.length-1
  const s=n===4?4n:f.at(-1)
  const r=n===4?-15n:n===16?1n:0n
  const {g,real,one,mm,ident,tr,map,stretch,decode,decodeM,
         factor}=field(f,s,r)
  if (n===4) eq(g,[45n,0n,34n,0n,1n])
  if (n===3) eq(g,[625n,-25n,-1n,1n])
  const D=factor(rows.flat())
  const A=rows.map(x=>decodeM(x,D))
  const m=factor(J), b=factor(B), a=factor([d])
  const P=decodeM(J,m), H=decodeM(B,b)
  eq(transpose(H),H)
  eq(mm(P,P).map(x=>x.map(y=>scale(y,a))),
     ident(scale(decode(d,a),m*m)))
  eq(mm(H,P),mm(transpose(P),H))
  const S=stretch(H,D*D)
  for (const [i,v] of t.entries()) {
    const x=A[i], y=A[(i+1)%A.length]
    const h=A[Math.abs(v)-1]
    eq(mm(mm(transpose(x),H),x),S)
    eq(mm(x,P),stretch(mm(P,x),-1n))
    eq(mm(h,v>0?x:y),mm(v>0?y:x,h))
  }
  if (cubic) {
    eq(tr(mm(A[0],A[0])),[-2n*D**2n,2n*D**2n/25n,0n])
    eq(2n*D**2n%25n,0n)
  }

  // Faddeev-LeVerrier. Make an inverse of each scaled matrix.
  const inv=new Map()
  function inverse(i) {
    if (inv.has(i)) return inv.get(i)
    let a=ident(one)
    for (let k=1;k<=5;k++) {
      a=mm(A[i],a)
      const c=tr(a).map(x=>{
        eq(x%BigInt(k),0n)
        return -x/BigInt(k)
      })
      for (const u of N(6)) a[u][u]=add(a[u][u],c)
    }
    eq(mm(a,A[i]),ident(real(D**6n)))
    const q=D**5n
    const g=a.flat(2).reduce(gcd,q)
    const val=[map(a,v=>v.map(x=>x/g)),q/g]
    inv.set(i,val)
    return val
  }
  let X=ident(one), w=0, b0=1n
  function next(v) {
    const i=Math.abs(v)-1
    const [Y,k]=v<0?inverse(i):[A[i],D]
    X=mm(Y,X)
    b0*=k
    const g=X.flat(2).reduce(gcd,b0)
    b0/=g
    X=map(X,v=>v.map(x=>x/g))
  }
  for (const z of t) {
    next(z)
    w+=Math.sign(z)
  }
  for (let i=0;i<Math.abs(w);i++) next(-Math.sign(w))
  eq(X,ident(real(b0)))
}

module.exports={add,scale,field,exact,gcd,lcm}
