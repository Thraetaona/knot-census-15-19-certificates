'use strict'
const fs=require('node:fs')
const assert=require('node:assert/strict')
const eq=assert.deepStrictEqual
const read=f=>fs.readFileSync(f,'utf8')
const rows=f=>read(f).trim().split(/\r?\n/).map(JSON.parse)
const markers=JSON.parse(read('separate.json'))
const Q=30977
const m=(x,q=Q)=>((x%q)+q)%q
const e=x=>m(x,11)
const inv=[0,1]
for (let i=2;i<Q;i++) {
  inv[i]=Q-(Math.floor(Q/i)*inv[Q%i])%Q
  eq(m(inv[i]*i),1)
}
function interpolate(ys) {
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
  while (f.length && f[0]===0) f.shift()
  while (f.length && f.at(-1)===0) f.pop()
  assert(f.length)
  return f.map(x=>m(x*inv[f[0]]))
}

function marker(h,u) {
  const d=(h.length-1)/2
  assert(Number.isInteger(d))
  let v=h[d],s=0,x=m(-u)
  let a=2,b=x,c=0,f=1
  for (let i=1;i<=d;i++) {
    v=m(v+b*h[d+i])
    s=m(s+f*h[d+i])
    const g=m(x*b-a), r=m(b+x*f-c)
    a=b
    b=g
    c=f
    f=r
  }
  if (!v) assert(s)
  return !v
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

function change(b,pos) {
  const w=b.map(v=>v.slice())
  for (let i=0;i<4;i++) {
    const j=4*pos+i
    const k=w.findIndex((v,r)=>r>=i && v[j])
    assert(k>=i)
    const v=w[k]
    w[k]=w[i]
    const c=[0,1,6,4,3,9,2,8,7,5,10][v[j]]
    w[i]=v.map(x=>e(x*c))
    for (let r=0;r<4;r++) if(r!==i) {
      w[r]=w[r].map((x,h)=>e(x-w[r][j]*w[i][h]))
    }
  }
  return z=>w[0].map((_,i)=>{
    let v=0
    for (let u=0;u<4;u++) v+=w[u][i]*z[u]
    return e(v)
  })
}

const table=new Map()
for (const [k,pos,b,lines] of rows('samples.jsonl')) {
  const samples=new Map(lines.map(([x,v])=>[number(x),v]))
  eq(lines.length,240)
  eq(samples.size,240)
  table.set(k,[pos,change(b,pos),samples])
}
let count=0
const hits=new Map()
const squares=new Set()
for(let i=0;i<Q;i++) squares.add(m(i*i))
for(const [k,[j,u]] of Object.entries(markers)) {
  assert(!squares.has(m(u*u-4)))
  hits.set(k,[])
}
for (const [k,gen,batch] of rows('run.11.30977')) {
  const [pos,combine,samples]=table.get(k)
  let total=0
  for (const [i,[a,b,h]] of batch.entries()) {
    const [tag,time,size]=orbit(moments(a,b,gen[pos]))
    total+=size
    let v=gen.map(w=>moments(a,b,w))
    for (let j=0;j<time;j++) v=v.map(next)
    eq(number(v[pos]),tag)
    eq(v.flat(),combine(v[pos]))
    eq(interpolate(samples.get(tag)),h)
    assert(samples.delete(tag))
    for(const [name,[j,u]] of Object.entries(markers)) {
      if (marker(h,u)) {
        eq(size,66)
        hits.get(name).push([k,i])
      }
    }
    count++
  }
  eq(total,14640)
  eq(samples.size,0)
  assert(table.delete(k))
}
eq(table.size,0)
eq(count,2160)
for(const [k,[j]] of Object.entries(markers))
  eq(hits.get(k),[[k,j]])
console.log('PASS Node',count,'interpolations',hits.size,'markers')
