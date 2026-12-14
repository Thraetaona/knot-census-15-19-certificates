'use strict'
const assert=require('node:assert/strict')
const eq=assert.deepStrictEqual
const {M,P,mul,conj,plus,N}=require('./project')
const cache=new Map()
const trim=a=>{
  while (a.length && !a.at(-1)) a.pop()
  return a
}

function field(p) {
  if (cache.has(p)) return cache.get(p)
  const l=N(p)
  const A=p===9?P:l.map(i=>l.map(j=>(i+j)%p))
  const B=p===9?M:l.map(i=>l.map(j=>i*j%p))
  const minus=A.map(r=>r.indexOf(0))
  const recip=B.map(r=>r.indexOf(1))
  const checked=new Set()
  function monic(f) {
    assert(f.some(Boolean) && f.every(x=>Number.isInteger(x)&&
      x>=0 && x<p))
    const a=trim(f.slice(f.findIndex(Boolean)))
    return a.map(x=>B[x][recip[a.at(-1)]])
  }
  function div(a,b) {
    const f=trim(a.slice())
    const u=b.length-1
    assert(u>=0 && b[u])
    const t=B[recip[b[u]]]
    const q=Array(Math.max(0,f.length-u)).fill(0)
    for (let i=f.length-u-1;i>=0;i--) {
      const c=t[f.pop()]
      q[i]=c
      if (c) {
        const r=B[minus[c]]
        for (let j=0;j<u;j++) f[i+j]=A[f[i+j]][r[b[j]]]
      }
    }
    return [trim(q),trim(f)]
  }
  function coprime(a,b) {
    while (b.length) [a,b]=[b,div(a,b)[1]]
    eq(a.length,1)
  }
  function times(u,v) {
    const w=Array(u.length+v.length).fill(0)
    for (let i=0;i<u.length;i++) if (u[i]) {
      const r=B[u[i]]
      for (let j=0;j<v.length;j++) w[i+j]=A[w[i+j]][r[v[j]]]
    }
    return trim(w)
  }
  function fixed(f,c) {
    const label=c+':'+f
    if (checked.has(label)) return
    const d=f.length-1
    eq(monic(f),f)
    assert(d>0 && f[0] && c)
    let e=BigInt(p)**BigInt(d>>1)+1n
    let x=[0,1],a=[1]
    while (e) {
      if (e&1n) a=div(times(x,a),f)[1]
      e>>=1n
      if (e) x=div(times(x,x),f)[1]
    }
    eq(a,[recip[c]])
    checked.add(label)
  }
  function verify(u,v,r,den,c) {
    const [tag,f,n]=r
    eq(tag,'prime')
    eq(monic(u),monic(v))
    fixed(f,c)
    coprime(den,f)
    let k=0, h=monic(v)
    while (h.length>=f.length) {
      const [q,a]=div(h,f)
      if (a.length) break
      h=q
      k++
    }
    assert(k%2===1)
    eq(k,n)
    coprime(f,h)
  }
  const answer={verify,times,div}
  cache.set(p,answer)
  return answer
}

function permutation(g) {
  const f=field(241)
  const seen=new Set()
  let a=[1]
  for (let i=0;i<g.length;i++) if (!seen.has(i)) {
    let j=i,r=0
    do {
      seen.add(j)
      j=g[j]
      r++
    } while (j!==i)
    a=f.times(a,[1,...Array(r-1).fill(0),240])
  }
  const [b,t]=f.div(a,[1,240])
  eq(t,[])
  return b
}

function coeff(A) {
  // Expand the elementary coefficients as principal minors.
  const n=A.length, cols=N(n), out=Array(n+1).fill(0)
  for (let u=0;u<(1<<n);u++) {
    const sel=cols.filter(k=>u&(1<<k))
    const h=sel.map(i=>sel.map(k=>A[i][k]))
    let d=sel.length%2?2:1
    for (let i=0;i<h.length;i++) {
      const j=h.findIndex((r,k)=>k>=i&&r[i])
      if (j<0) {
        d=0
        break
      }
      if (i!==j) {
        ;[h[i],h[j]]=[h[j],h[i]]
        d=mul(d,2)
      }
      d=mul(d,h[i][i])
      const q=M[h[i][i]].indexOf(2)
      for (let j=i+1;j<h.length;j++) {
        let a=mul(q,h[j][i])
        for (let k=i+1;k<h.length;k++) {
          h[j][k]=plus(h[j][k],mul(a,h[i][k]))
        }
      }
    }
    out[sel.length]=plus(out[sel.length],d)
  }
  assert(out.at(-1))
  return out
}

function sym(g,k) {
  // Multiply k linear polynomials column by column.
  const a=N(k+1).map(j=>{
    let z=[1]
    for (let i=0;i<k;i++) {
      const b=Number(i<j)
      const t=field(9).times(z,[g[b],g[b+2]])
      z=t.concat(Array(i+2-t.length).fill(0))
    }
    return z
  })
  return a.map((_,i)=>a.map(v=>v[i]))
}
function tensor(u,v) {
  return u.flatMap(a=>v.map(b=>a.flatMap(x=>b.map(y=>mul(x,y)))))
}
function twins(g,j,tag) {
  const [l,r]=Array.from(tag,Number)
  const a=j===2?1:4
  const pw=n=>N(n).reduce(b=>mul(b,a),1)
  const u=tensor(sym(g,l),sym(g.map(conj),r))
  let c=pw(l+3*r)
  if (j===1) return [coeff(u),c]
  if (l===r) {
    const m=r+1
    const V=u.map(v=>v.map((_,k)=>v[(k%m)*m+Math.floor(k/m)]))
    return [coeff(V),c]
  }
  const v=tensor(sym(g.map(conj),l),sym(g,r))
  const z=Array(u.length).fill(0)
  const D=u.map(x=>z.concat(x)).concat(v.map(x=>x.concat(z)))
  const b=mul(c,pw(3*l+r))
  c=N(9).find(x=>mul(x,x)===b)
  return [coeff(D),c]
}

function six(g,j,p,tag) {
  let n=0,h=g.map((_,i)=>i), a=1
  do {
    h=h.map(x=>g[x])
    n++
    assert(n<=720)
  } while (!h.every((v,i)=>i===v))
  const spin=j===2?tag>=2:tag===1
  const c=j===2&&spin?3:1
  if (spin && j===3 && n===8) a=p-1
  else if (spin) {
    for (let i=0;i<n;i++) a=a*c%p
    n*=2
  }
  return [[1,...Array(n-1).fill(0),p-a],c]
}

module.exports={field,twins,permutation,six}
