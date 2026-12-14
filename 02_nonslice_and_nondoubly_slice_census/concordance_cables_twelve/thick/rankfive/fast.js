// Full local replay with a single elimination of the constant rows.
'use strict'
const fs=require('node:fs')
const assert=require('node:assert/strict')
const eq=assert.strictEqual
process.chdir(process.argv[2] || __dirname)
const read=f=>fs.readFileSync(f,'utf8')
const rows=f=>read(f).trim().split(/\r?\n/).map(JSON.parse)
const Q=30977
const W=5678
const mod=x=>((x%Q)+Q)%Q
const iv=new Int32Array(Q)
iv[1]=1
for(let i=2;i<Q;i++) {
  iv[i]=Q-Math.floor(Q/i)*iv[Q%i]%Q
  eq(iv[i]*i%Q,1)
}
const pw=[1]
for(let i=1;i<=11;i++) pw.push(pw[i-1]*W%Q)
eq(pw[11],1)
const mat=(n,k)=>Array.from({length:n},()=>new Int32Array(k))

function val(a,r,q) {
  const b=a[3*r+q%3]
  return pw[q<3?b:11-b]
}

function determinant(a,n) {
  let y=1
  for(let k=0;k<n;k++) {
    let i=k
    while(i<n && !a[i][k]) i++
    if(i===n) return 0
    const u=a[i]
    if(i!==k) {
      a[i]=a[k]
      a[k]=u
      y=-y
    }
    const s=iv[u[k]]
    y=y*u[k]%Q
    for(let l=k+1;l<n;l++) {
      const v=a[l]
      if(!v[k]) continue
      const t=Q-v[k]*s%Q
      for(let j=k+1;j<n;j++) v[j]=(v[j]+t*u[j])%Q
    }
  }
  return mod(y)
}

function verify(t,tests) {
  const n=t.length-1,N=6*n,M=5*n,H=7*n
  const a=mat(H,N),r=mat(n,n)
  const js=new Int32Array(N),sel=new Int32Array(n)
  let count=0
  for(const line of tests) for(const [c,f] of line) {
    count++
    for(const row of a) row.fill(0)
    for(let i=0;i<n;i++) {
      let h=t[i]
      const x=h>0?i:i+1,y=h>0?i+1:i
      h=Math.abs(h)-1
      for(let j=0;j<6;j++) {
        const v=a[j===5?M+i:5*i+j]
        const u=j===5?a[N+i]:v
        const k=(j+1)%6
        if(y) v[6*y+j-6]=1
        if(h) {
          const b=6*h+j-6
          v[b]=(v[b]+Q-1)%Q
          u[6*h+k-6]=val(c,y,j)
        }
        if(x) {
          const b=6*x+k-6
          u[b]=(u[b]+Q-val(c,h,j))%Q
        }
      }
    }
    let m=0,l=0
    for(let j=0;j<N;j++) {
      let i=m
      while(i<M && !a[i][j]) i++
      if(i===M) {
        sel[l++]=j
        continue
      }
      const u=a[i]
      a[i]=a[m]
      a[m++]=u
      const inv=iv[u[j]]
      let z=0
      for(let k=0;k<N;k++) if(u[k]) {
        js[z++]=k
        u[k]=u[k]*inv%Q
      }
      for(let k=m;k<H;k++) {
        const v=a[k]
        if(!v[j]) continue
        const y=Q-v[j]
        for(let d=0;d<z;d++) {
          const b=js[d]
          v[b]=(v[b]+y*u[b])%Q
        }
      }
    }
    eq(m,M)
    eq(l,n)
    let adj=0
    for(let z=0;z<=n;z++) {
      for(let j=0;j<n;j++) {
        const v=a[M+j],u=a[N+j],w=r[j]
        for(let k=0;k<n;k++) {
          const b=sel[k]
          w[k]=(v[b]+z*u[b])%Q
        }
      }
      let d=0
      for(let j=n;j>=0;j--) d=(d*z+f[j])%Q
      const actual=determinant(r,n)
      if(!adj && d) {
        adj=actual*iv[d]%Q
        assert(adj)
      }
      eq(adj*d%Q,actual)
    }
    assert(adj)
  }
  return count
}

function traceEval(f,u) {
  // At X+1/X = -u, remove half the degree.
  const n=(f.length-1)>>1
  let prev=2,val=Q-u,result=f[n],deriv=0,dp=0,dv=1
  for(let i=n+1;i<f.length;i++) {
    result=(result+val*f[i])%Q
    deriv=(deriv+dv*f[i])%Q
    const v2=mod((Q-u)*val-prev)
    const d2=mod(val+(Q-u)*dv-dp)
    prev=val
    val=v2
    dp=dv
    dv=d2
  }
  return [result,deriv]
}

function residue(lines,marks,allSets) {
  const fns=[]
  const present=new Set()
  for(const line of lines) for(const [c,f] of line) {
    const p=f.slice()
    while(p.length && !p.at(-1)) p.pop()
    while(p.length && !p[0]) p.shift()
    assert(p.length%2===1)
    eq(p[0],1)
    for(let j=0;j<p.length;j++) eq(p[j],p[p.length-1-j])
    fns.push(p)
  }
  for(let i=0;i<marks.length;i++) {
    const [j,b]=marks[i]
    const disc=mod(b*b-4)
    assert(disc)
    let v=disc,u=1
    for(let e=(Q-1)/2;e;e>>=1) {
      if(e%2) u=u*v%Q
      v=v*v%Q
    }
    eq(u,Q-1)
    for(let k=0;k<fns.length;k++) {
      const [h,r]=traceEval(fns[k],b)
      eq(h===0,k===20*i+j)
      if(!h) assert(r)
    }
  }
  // Record which of the few separating markers occurs at all.
  for(const b of allSets)
    if(fns.some(f=>!traceEval(f,b)[0])) present.add(b)
  return present
}

const arcs=new Map(rows('arcs.jsonl'))
const marks=new Map(rows('markers.jsonl'))
const chosen=Array.from(marks.values(),v=>v[0][1])
const present=new Map()
let total=0
for(const [k,table] of rows('packets.jsonl')) {
  const n=verify(arcs.get(k),table)
  const use=marks.get(k)
  eq(table.length,use.length)
  present.set(k,residue(table,use,chosen))
  total+=n
  console.log('PASS sparse',k,n)
}
eq(total,7500)
for(const [k,a] of marks) {
  const b=a[0][1]
  for(const [l,c] of marks) {
    if(k===l || (a.length===1 && c.length===1)) continue
    if(a.length===122 && a[0][2]) assert(!present.get(l).has(b))
  }
}
