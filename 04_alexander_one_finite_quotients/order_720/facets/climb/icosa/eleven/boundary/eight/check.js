'use strict'
const assert = require('node:assert/strict')
const fs = require('node:fs')
const eq = (x,y)=>assert.deepStrictEqual(x,y)
const seq = n=>Array.from({length:n},(_,j)=>j)
const rows = f=>fs.readFileSync(f,'utf8').trim().split(/\r?\n/)
const field = p=>{
  const mod = z=>(z%p+p)%p || 0
  const inv = x=>{
    assert(mod(x))
    let a=1, y=x
    for (let t=p-2; t; t>>=1) {
      if (t&1) a=mod(a*y)
      y=mod(y*y)
    }
    return a
  }
  function cut(f) {
    while (f.length && !f.at(-1)) f.pop()
    return f
  }
  function norm(f) {
    const q = cut([...f])
    assert(q.length)
    const z = inv(q.at(-1))
    return q.slice(q.findIndex(x=>x!==0)).map(x=>mod(z*x))
  }
  function division(a,b) {
    const c = cut([...a]), out=[]
    const lc = b.at(-1)===1?1:inv(b.at(-1))
    while (c.length>=b.length) {
      const d = c.length-b.length
      const t = mod(lc*c.pop())
      out[d]=t
      for (let i=0; i<b.length-1; i++)
        c[d+i]=mod(c[d+i]-t*b[i])
    }
    return [cut(out),cut(c)]
  }
  function multiply(a,b) {
    if (!a.length || !b.length) return []
    const c = Array(a.length+b.length-1).fill(0)
    for (let i=0; i<a.length; i++)
      for (let j=0; j<b.length; j++)
        c[i+j] += a[i]*b[j]
    return cut(c.map(mod))
  }
  function gcd(a,b) {
    while (b.length) [a,b]=[b,division(a,b)[1]]
    return a.length-1
  }
  const done = new Set()
  function prime(q) {
    const id = String(q)
    if (done.has(id)) return
    const d = q.length-1
    assert(d>=2 && q[0] && q[d]===1)
    for (let i=0;i<=d;i++) eq(mod(q[0]*q[i]),q[d-i])
    const prod = (a,b)=>division(multiply(a,b),q)[1]
    const frob = x=>{
      let y = [1]
      for (let s=p; s>0; s>>=1) {
        if (s&1) y = prod(y,x)
        x = prod(x,x)
      }
      return y
    }
    let t = [0,1]
    for (let j=1;j<=d;j++) {
      t = frob(t)
      if (d%j || j===d) continue
      const f = t.slice()
      if (f.length===1) f.push(0)
      f[1]=mod(f[1]-1)
      eq(gcd(q,cut(f)),0)
    }
    eq(t,[0,1])
    done.add(id)
  }
  function check(v,h,test,avoid) {
    eq(norm(v),norm(h))
    const [label,q,e] = test
    eq(label,'prime')
    assert(e>0 && e%2===1)
    prime(q)
    eq(gcd(avoid,q),0)
    for (let j=0; j<e; j++) {
      const [w,r] = division(v,q)
      assert(!r.length)
      v = w
    }
    assert(division(v,q)[1].length)
  }
  // Newton identities for det(I - t R), using power traces.
  function char(d,trace) {
    const c=[1]
    for (let i=1; i<=d; i++) {
      let t = 0
      for (let j=1; j<=i; j++) t -= c[i-j]*trace[j-1]
      c.push(mod(inv(i)*t))
    }
    return cut(c)
  }
  return {check,char,mod}
}

const p=337
const {mod,char,check} = field(p)
const digits=seq(8)
const points=seq(9)
const names=seq(504)
const mul=(x,y)=>{
  let z=0
  for (let i=0;i<3;i++) if (y>>i&1) z^=x<<i
  for (let i=4;i>=3;i--) if (z>>i&1) z^=11<<(i-3)
  return z
}
const index=(x,y)=>{
  if (!y) {
    assert(x)
    return 8
  }
  return digits.find(i=>mul(i,y)===x)
}
const group=[]
for (const i of seq(4096)) {
  const [a,b,c,d]=seq(4).map(j=>(i>>(3*j))&7)
  if ((mul(a,d)^mul(b,c))!==1) continue
  const g=[], scale=[]
  for (const j of points) {
    const r=j===8?a:mul(a,j)^b
    const s=j===8?c:mul(c,j)^d
    g.push(index(r,s))
    scale.push(s||r)
  }
  group.push([g,scale])
}
group.sort((x,y)=>x[0].join('').localeCompare(y[0].join('')))
const Id=new Map(group.map(([g],i)=>[g.join(''),i]))
eq(group.length,504)
eq(Id.size,504)
const find=g=>Id.get(g.join(''))
const comp=(g,h)=>h.map(i=>g[i])
const muls=group.map(([g])=>Uint16Array.from(group,([h])=>
    find(comp(g,h))))
const inv=muls.map(x=>x.indexOf(0))
const C=muls.map((r,i)=>r.map(x=>muls[x][inv[i]]))
const F=points.map(i=>i===8?8:mul(i,i))
const phi=group.map(([g])=>find(comp(F,comp(g,comp(F,F)))))
const choose=names.map(i=>{
  const a=Math.min(...C.map(x=>x[i]))
  return names.filter(h=>C[h][i]===a)
})
const canon=v=>{
  let a
  for (const h of choose[v[0]]) {
    const b=v.map(x=>C[h][x])
    if (!a) a=b
    else {
      const i=b.findIndex((x,j)=>x!==a[j])
      if (i>=0 && b[i]<a[i]) a=b
    }
  }
  return a
}
function peripheral(v,t) {
  let w=0,z=0
  for (const [j,s] of t.entries()) {
    let u=v[Math.abs(s)-1]
    if (s<0) u=inv[u]
    eq(C[u][v[j]],v[(j+1)%t.length])
    w+=Math.sign(s)
    z=muls[u][z]
  }
  for (let j=0;j<Math.abs(w);j++)
    z=muls[z][w<0?v[0]:inv[v[0]]]
  return z
}

const chi=[0,1]
const base=seq(p-2).map(i=>i+2).find(x=>{
  let y=1
  for(let i=0;i<7;i++) y=y*x%p
  return y===1
})
for(let i=1,x=1;i<7;i++) {
  chi[mul(2,x)]=chi[x]*base%p
  x=mul(x,2)
}
const cache=new Map()
function avoid(v,d) {
  const key=d+'_'+v
  if (cache.has(key)) return cache.get(key)
  let u=0
  const tr=seq(d).map(()=>{
    u=muls[u][v]
    const [g,s]=group[u]
    let t=d===8?-1:0
    for (const i of points) if (g[i]===i)
      t+=d===8?1:chi[s[i]]
    return mod(t)
  })
  const h=char(d,tr)
  cache.set(key,h)
  return h
}

function led(tag) {
  const a=rows(tag+'.gpu'), b=rows(tag+'.rep')
  const out=[]
  let i=0,j=0,total=0
  for (const line of rows(tag+'.in')) {
    const [key,n,...tt]=line.split(' ')
    const t=tt.map(Number)
    eq(t.length,Number(n))
    eq(a[i++],'K '+key+' '+n)
    eq(b[j++],'K '+key+' '+n)
    const keep=[], words=new Set()
    while (a[i][0]==='R') {
      const z=a[i++]
      assert(!words.has(z))
      words.add(z)
      const [h,l,...v]=z.slice(2).split(' ').map(Number)
      eq(v.length,t.length)
      eq(v,canon(v))
      eq(l,peripheral(v,t))
      if (tag==='delta') eq(h,504)
      if (!l) keep.push(v)
      total++
    }
    const na=words.size
    while (b[j][0]==='R') assert(words.delete(b[j++]))
    eq(words.size,0)
    for (const z of [a[i++],b[j++]]) {
      const u=z.split(' ')
      eq(u.slice(0,2),['D',key])
      eq(Number(u.at(-1)),na)
    }
    out.push([key,keep])
  }
  eq(i,a.length)
  eq(j,b.length)
  eq(total,tag==='delta'?39483:13306)
  return out
}

function normStage(d,tag) {
  const f='delta.m'+d+'.337'
  const ret=rows(f),dual=rows(f+'.dual')
  eq(ret.length,tag.length)
  eq(dual.length,tag.length)
  let n=0
  const live=tag.map(([k,gs],i)=>{
    const [a,b]=JSON.parse(ret[i])
    const [c,r]=JSON.parse(dual[i])
    eq(a,k)
    eq(c,k)
    const pool=new Set(gs.map(String))
    const fail=[]
    let j=0
    for (const [v,test,y] of b) {
      assert(pool.delete(String(v)))
      if (test[0]==='prime') {
        check(y,r[j++],test,avoid(v[0],d))
        n++
      } else {
        assert(['skip','pass'].includes(test[0]))
        eq(y,[])
        fail.push(v)
      }
    }
    eq(pool.size,0)
    eq(j,r.length)
    return [k,fail]
  })
  eq(n,d===8?4890:593)
  return live
}

led('controls')
const one=led('delta')
const two=normStage(8,one)
const last=normStage(9,two)
let all=0,remain=0
for (const [i,[k,l]] of last.entries()) {
  eq(k,one[i][0])
  const arena=new Set(one[i][1].map(String))
  const holes=new Set(l.map(String))
  all+=arena.size
  remain+=holes.size
  for (const v of l) {
    assert(arena.has(String(v)))
    let u=v,hit=false
    for(let j=0;j<3;j++) {
      u=canon(u.map(x=>phi[x]))
      assert(arena.has(String(u)))
      if (!holes.has(String(u))) hit=true
    }
    eq(u,v)
    assert(hit)
  }
}
eq([all,remain],[5553,70])
console.log('PASS Node, 5483 norm witnesses, 70 orbit partners')
