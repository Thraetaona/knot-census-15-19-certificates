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

function testAll(G) {
  const fields = new Map(), mem = new Map(), spin = new Map()
  for (const p of [521,241,601,1201,1801]) fields.set(p,field(p))
  function avoid(g,p,d) {
    const key = [g,p,d].join()
    if (mem.has(key)) return mem.get(key)
    const {mod,char} = fields.get(p)
    const traces = []
    if (d===4) {
      if (!spin.has(p))
        spin.set(p,JSON.parse(fs.readFileSync('spin'+p+'.json')))
      const a=spin.get(p)[g]
      let b=a
      for (let j=0; j<4; j++) {
        traces.push(b[0]+b[5]+b[10]+b[15])
        const z = Array(16).fill(0)
        for (let i=0; i<16; i++)
          for (let k=0; k<4; k++)
            z[i] += a[(i&~3)+k]*b[4*k+i%4]
        b = z.map(mod)
      }
    } else {
      const masks = seq(64).filter(x=>
        x.toString(2).split('1').length===4 && (x&1))
      let h = seq(6)
      for (let j=0; j<d; j++) {
        h = h.map(x=>G[g][x])
        if (d===5) {
          traces.push(h.filter((x,i)=>x===i).length-1)
        } else {
          eq(d,9)
          const fixed = masks.filter(x=>{
            let y=0
            for (const i of seq(6)) if (x&(1<<i)) y|=1<<h[i]
            return x===y || (x^y)===63
          })
          traces.push(fixed.length-1)
        }
      }
    }
    const v = char(d,traces)
    mem.set(key,v)
    return v
  }
  let count = 0
  const verify = (g,p,d,t,v,h)=>{
    fields.get(p).check(v,h,t,avoid(g[0],p,d))
    count++
  }
  const independent = f=>new Map(rows(f).map(x=>{
    const [k,g,...r] = JSON.parse(x)
    return [[k,...g].join(),r]
  }))
  const std = independent('independent.rows')
  const sec = independent('spincheck.rows')
  for (const line of rows('delta.sieve')) {
    const [k,l] = JSON.parse(line)
    for (const [g,,t] of l) {
      if (!t || t[0][0]!=='prime') continue
      const id = [k,...g].join()
      verify(g,521,5,t[0],t[1],std.get(id)[0])
      assert(std.delete(id))
    }
  }
  for (const line of rows('delta.spin')) {
    const [k,g,trials] = JSON.parse(line)
    const [p,t,v] = trials.at(-1)
    if (t[0]!=='prime') continue
    const id = [k,...g].join()
    const [q,h] = sec.get(id)
    eq(p,q)
    verify(g,p,4,t,v,h)
    assert(sec.delete(id))
  }
  for (const line of rows('delta.ten')) {
    const [,g,trials] = JSON.parse(line)
    const [p,t,v,h] = trials.at(-1)
    if (t[0]==='prime') verify(g,p,9,t,v,h)
  }
  eq([count,std.size,sec.size],[4994,0,0])
  console.log('PASS Node two minors per exclusion',count)
}

module.exports = testAll
