'use strict'
const fs=require('node:fs')
const assert=require('node:assert/strict')
const eq=assert.deepStrictEqual
const read=f=>fs.readFileSync(f,'utf8')
const rows=f=>read(f).trim().split(/\r?\n/).map(JSON.parse)
const markers=JSON.parse(read('markers.json'))
const Q=294911
const m=(x,q=Q)=>((x%q)+q)%q
const e=x=>m(x,11)
const inv=[0,1]
for (let i=2;i<Q;i++) {
  inv[i]=Q-(Math.floor(Q/i)*inv[Q%i])%Q
  eq(m(inv[i]*i),1)
}
function coefficients(ys) {
  let a=ys.slice()
  for (let j=1;j<a.length;j++)
    for (let i=a.length-1;i>=j;i--)
      a[i]=m((a[i]-a[i-1])*inv[j])
  let f=[a.pop()]
  while (a.length) {
    const j=a.length-1
    const u=f.map(x=>m(-j*x))
    u.push(0)
    f.forEach((x,i)=>u[i+1]=m(u[i+1]+x))
    u[0]=m(u[0]+a.pop())
    f=u
  }
  return f
}
function interpolate(ys) {
  const f=coefficients(ys)
  while (f.length && f[0]===0) f.shift()
  while (f.length && f.at(-1)===0) f.pop()
  assert(f.length)
  return f.map(x=>m(x*inv[f[0]]))
}

function next([a,b,c,d]) {
  return [b,c,d,e(-a+2*b-3*c+2*d)]
}
const number=w=>w.reduce((z,x)=>11*z+x,0)
function times([a,b],[c,d]) {
  return [e(a*c-b*d),e((a-b)*d+b*c)]
}
function moments(a,b,[x,y]) {
  const [r,s]=times(a,x)
  const [f,g]=times(a,y),[h,k]=times(b,x)
  const c=e(f+h),d=e(g+k)
  return [c,e(d+s),e(d-c+2*(s-r)),e(-c-3*r)]
}
function orbit(z) {
  const seen=new Set()
  let best=14641,shift=0,j=0
  let v=z
  do {
    const u=number(v)
    assert(u && !seen.has(u))
    seen.add(u)
    if (u<best) {
      best=u
      shift=j
    }
    v=next(v)
    ++j
  } while(number(v)!==number(z))
  assert(j===6 || j===66)
  return [best,shift,j]
}

const power=(Q*Q-Q+1)/3
function tracePolynomial(f) {
  const n=(f.length-1)/2
  assert([2,3,4].includes(n))
  const h=Array(n+1).fill(0)
  h[0]=f[n]
  let a=[2],b=[0,1]
  for(let j=1;j<=n;j++) {
    b.forEach((x,i)=>h[i]=m(h[i]+x*f[n+j]))
    const d=[0,...b]
    a.forEach((x,i)=>d[i]=m(d[i]-x))
    a=b
    b=d
  }
  eq(h[n],1)
  return h
}

function multiply(f,g,h) {
  const n=h.length-1
  const w=Array(2*n-1).fill(0)
  for(let i=0;i<f.length;i++)
    for(let j=0;j<g.length;j++) w[i+j]=m(w[i+j]+f[i]*g[j])
  for(let j=n-2;j>=0;j--)
    for(let i=0;i<n;i++) w[i+j]=m(w[i+j]-h[i]*w[n+j])
  return w.slice(0,n)
}

function cheb(n,h) {
  if(n===0) return [[2],[0,1]]
  const [a,b]=cheb(Math.floor(n/2),h)
  const v=multiply(a,b,h)
  v[1]=m(v[1]-1)
  const c=n%2?b:a
  const u=multiply(c,c,h)
  u[0]=m(u[0]-2)
  return n%2?[v,u]:[u,v]
}

function det(a) {
  let s=1
  for (let i=0;i<a.length;i++) {
    const j=a.findIndex((v,k)=>k>=i && v[i])
    if(j<0) return 0
    if(j!==i) {
      s=-s
      const t=a[i]
      a[i]=a[j]
      a[j]=t
    }
    s=m(s*a[i][i])
    for(let k=i+1;k<a.length;k++) {
      const z=m(a[k][i]*inv[a[i][i]])
      for(let l=i;l<a.length;l++) a[k][l]=m(a[k][l]-z*a[i][l])
    }
  }
  return s
}

function convert(f) {
  const h=tracePolynomial(f)
  let v=cheb(power,h)[0]
  const a=[]
  for(let i=0;i<h.length-1;i++) {
    a.push(v)
    v=multiply(v,[0,1],h)
  }
  const result=coefficients(h.map((_,j)=>det(a.map((row,i)=>
    row.map((z,k)=>m((i===k?j:0)-z))))))
  eq(result.at(-1),1)
  return result
}

function root(h,x) {
  let a=0,b=0
  for(let i=h.length-1;i>=0;i--) {
    b=m(x*b+a)
    a=m(x*a+h[i])
  }
  if(!a) assert(b)
  return !a
}

const short=new Map(rows('thick/rankfive/packets.jsonl'))
const full=new Map(rows('thick/run.11.30977')
  .map(([k,g,table])=>[k,[g,table]]))
const both={6:new Map(),66:new Map()}
let total=0
for (const [d,k,pos,a,b] of rows('both.jsonl')) {
  let index=a.map((_,i)=>i)
  if(d===66) {
    const [g,tab]=full.get(k)
    eq(g[pos],[[1,0],[0,0]])
    const tags=tab.map(([v,w])=>orbit(moments(v,w,g[pos]))[0])
    eq(new Set(tags).size,240)
    const keys=[...tags].sort((x,y)=>x-y)
    index=tags.map(x=>keys.indexOf(x))
  } else {
    eq(d,6)
    eq(pos,-1)
    eq(a.length,20*short.get(k).length)
  }
  eq(a.length,b.length)
  const table=a.map((v,j)=>{
    eq(interpolate(b[index[j]]),v)
    eq(v,v.slice().reverse())
    ++total
    return convert(v)
  })
  both[d].set(k,table)
}
eq(total,9660)
const squares=new Set()
for(let i=0;i<Q;i++) squares.add(m(i*i))
let numberChecked=0
for(const d of [6,66]) {
  const table=both[d]
  for(const [k,values] of table) {
    const chosen=markers[d][k]
    eq(chosen.length,d===6?values.length/20:2)
    let solos=0
    for(const [r,[i,x]] of chosen.entries()) {
      assert(!squares.has(m(x*x-4)))
      if(d===6) eq(Math.floor(i/20),r)
      const found=[]
      values.forEach((v,j)=>{ if(root(v,x)) found.push(j) })
      eq(found,[i])
      if(d===66 || chosen.length>1 && !solos) {
        let only=true
        for(const [name,other] of table) {
          if(name!==k && other.some(v=>root(v,x))) only=false
        }
        if(only) ++solos
      }
      ++numberChecked
    }
    if(d===66) {
      eq(solos,2)
      const [v,w]=chosen.map(([i])=>full.get(k)[1][i])
      eq(v[0],w[0])
      const [a,b]=v[0]
      assert(e(a*(v[1][1]-w[1][1])-b*(v[1][0]-w[1][0])))
    } else if(chosen.length>1) assert(solos)
  }
}
eq(numberChecked,393)
console.log('PASS Node',total,'interpolations',numberChecked,'markers')
