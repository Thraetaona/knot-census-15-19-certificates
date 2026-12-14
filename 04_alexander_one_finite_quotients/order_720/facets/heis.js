'use strict'
const assert=require('node:assert/strict')
const eq=assert.deepStrictEqual
const {geometry,key,m3,N,longitude}=require('./project')
const {orbit,table,cocycle,detector}=require('./chains')

function lift(t,v,F,sig) {
  // Fix the central component on the last meridian.
  const n=t.length
  const rows=t.map((s,k)=>{
    let a=k,b=(k+1)%n,h=Math.abs(s)-1
    if (s<0) [a,b]=[b,a]
    const u=Array(n+1).fill(0)
    u[b]++
    u[a]-=sig
    u[h]+=sig-1
    u[n]=F[v[h]][v[a]]-F[v[b]][v[h]]
    return u.map(m3)
  })
  const last=Array(n+1).fill(0)
  last[n-1]=1
  rows.push(last)
  const w=v.map(x=>3*x)
  const basis=[]
  for (const r of rows) {
    let i=r.findIndex(Boolean)
    while (i>=0 && basis[i]) {
      const y=r[i]
      for (let j=i;j<=n;j++) r[j]=m3(r[j]-y*basis[i][j])
      i=r.findIndex(Boolean)
    }
    assert(i<n)
    if (i>=0) basis[i]=r.map(x=>m3(x*r[i]))
  }
  for (let k=n-1;k>=0;k--) {
    const r=basis[k]
    eq(r[k],1)
    let s=r[n]
    for (let j=k+1;j<n;j++) s-=r[j]*w[j]
    w[k]+=m3(s)
  }
  return w
}

function triple({m,S,ids,j},traces) {
  const n=N(720), l=N(9)
  const sig=S.map(x=>j===3||!x?1:-1)
  const H=l.map(x=>ids.get(key(geometry([1,x,0,1],0))))
  const {rep,next,last}=orbit(m,H)
  const T=m.map(row=>rep.map(r=>m[r][row[0]]))
  const R=rep.map(x=>sig[x])
  const F=T.map(a=>{
    const u=a.map(x=>next[x])
    const v=a.map((x,k)=>last[x]%3*R[k])
    const w=a.map((x,k)=>Math.floor(last[x]/3)*R[k])
    return Uint8Array.from(T,b=>{
      let z=0
      for (let i=0;i<u.length;i++) {
        const y=last[b[u[i]]]
        z+=v[i]*Math.floor(y/3)-w[i]*(y%3)
      }
      return m3(z)
    })
  })
  const L=N(2160)
  const e=L.map(a=>{
    const i=Math.floor(a/3)
    return Uint16Array.from(L,b=>{
      const k=Math.floor(b/3)
      return 3*m[i][k]+m3(a+sig[i]*b+F[i][k])
    })
  })
  const iv=e.map(row=>row.indexOf(0))
  for (const a of L) eq(e[iv[a]][a],0)
  const x=H[1]*3,y=H[3]*3
  const z=e[e[x][y]][iv[e[y][x]]]
  assert(z===1||z===2)
  const E=[],xyz=[]
  for (const a of [0,1,2]) for (const b of [0,1,2]) {
    for (const c of [0,1,2]) {
      const h=e[[0,y,iv[y]][b]][[0,x,iv[x]][a]]
      E.push(e[h][[0,z,iv[z]][c]])
      xyz.push([a,b,c])
    }
  }
  const h=table(e,E)
  for (const [i,[a,b,c]] of xyz.entries()) {
    for (const [k,[u,v,w]] of xyz.entries()) {
      eq(xyz[h[i][k]],[m3(a+u),m3(b+v),m3(c+w+a*v)])
    }
  }
  const f=(i,k,l)=>{
    const [a,,c]=xyz[i], [u,v]=xyz[k], t=xyz[l][1]
    return m3(t*(u*(c+a*v)-a*a*v))
  }
  cocycle(h,f,3)
  const D=detector(e,iv,orbit(e,E),3)
  return (k,v,a,b)=>{
    const [path,t]=traces(k)
    const g=lift(t,v,F,j===3?1:-1)
    const l=longitude(e,iv,t,g)
    eq(l,a)
    if (l) eq(b,0)
    else eq(D(path,t,g,f),b)
    return a||b
  }
}

module.exports=triple
