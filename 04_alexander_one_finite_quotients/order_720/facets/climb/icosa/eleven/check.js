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

const p=11
const q=241
const names=seq(660), points=seq(p+1)
const mod=x=>(x%p+p)%p||0
const pos=(x,y)=>{
  if (!mod(y)) return p
  return seq(p).find(j=>!mod(j*y-x))
}
const mul=([a,b,c,d],[r,s,t,u])=>
  [a*r+b*t,a*s+b*u,c*r+d*t,c*s+d*u].map(mod)
const back=([a,b,c,d])=>[d,-b,-c,a].map(mod)
const cmp=(a,b)=>{
  const k=a.findIndex((x,i)=>x!==b[i])
  return k<0?0:a[k]-b[k]
}
const group=[]
for (const i of seq(p**4)) {
  const mat=seq(4).map(j=>Math.floor(i/p**j)%p)
  const [a,b,c,d]=mat
  if (mod(a*d-b*c)!==1) continue
  const g=[], scale=[]
  for (const j of points) {
    const r=j===p?a:mod(a*j+b)
    const s=j===p?c:mod(c*j+d)
    g.push(pos(r,s))
    scale.push(s||r)
  }
  group.push([g,scale,mat])
}
group.sort((x,y)=>cmp(x[0],y[0])||cmp(x[2],y[2]))
eq(group.length,names.length*2)
const nums=new Map(group.map(([,s,g],i)=>[g.join(','),i]))
const find=g=>nums.get(String(g))
const matrix=i=>group[i][2]
const mprod=(i,j)=>find(mul(matrix(i),matrix(j)))
const muls=names.map(i=>Uint16Array.from(names,j=>
  mprod(i*2,j*2)>>1))
const inv=muls.map(row=>row.indexOf(0))
const C=muls.map((r,i)=>r.map(x=>muls[x][inv[i]]))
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

function central(v,t) {
  const n=t.length, h=[v[0]*2]
  for (let i=n-1;i>=0;i--) {
    const g=matrix(v[Math.abs(t[i])-1]*2)
    const a=t[i]>0?back(g):g
    const x=mul(mul(a,matrix(h[(i+1)%n])),back(a))
    const k=find(x)
    eq(k>>1,v[i])
    if (i) h[i]=k
    else eq(k,h[0])
  }
  let w=0,m=matrix(0)
  for (const s of t) {
    const a=matrix(h[Math.abs(s)-1])
    m=mul(s>0?a:back(a),m)
    w+=Math.sign(s)
  }
  const a=matrix(h[0])
  for (let j=0;j<Math.abs(w);j++) m=mul(m,w<0?a:back(a))
  assert(find(m)===0||find(m)===1)
  return find(m)===0
}

const chi=[0,1]
const base=seq(q-2).map(i=>i+2).find(x=>{
  let y=x
  for (let i=1;i<10;i++) {
    if (y===1) return false
    y=y*x%q
  }
  return y===1
})
for(let i=1,x=1;i<p-1;i++) {
  chi[mod(2*x)]=chi[x]*base%q
  x=mod(2*x)
}
const small=field(p), large=field(q)
const cache=new Map()
function avoid(v,d) {
  const key=d+'_'+v
  if (cache.has(key)) return cache.get(key)
  let u=0
  const tr=seq(d).map(()=>{
    u=mprod(u,v*2)
    const [g,s,[a,b,c,e]]=group[u]
    if (d<p) {
      let r=1,x=a+e
      for (let j=2;j<d;j++) [r,x]=[x,mod((a+e)*x-r)]
      return mod(x)
    }
    let t=d===p?-1:0
    for (const i of points) if (g[i]===i)
      t+=d===p?1:chi[s[i]]
    return large.mod(t)
  })
  const h=(d<p?small:large).char(d,tr)
  cache.set(key,h)
  return h
}

function led(tag) {
  const a=rows(tag+'.gpu'), b=rows(tag+'.ord')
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
      if (tag==='delta') assert(h===660||h===60)
      if (!l && h===660 && central(v,t)) keep.push(v)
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
  eq(total,tag==='delta'?103430:26634)
  return out
}

function normStage(d,tag) {
  const {check}=d<p?small:large
  const f='delta.m'+d+'.'+(d<p?p:q)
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
  eq(n,[,,3088,2290,538,236,52,24,8,,,2,0][d])
  return live
}


led('controls')
let pool=led('delta')
eq(pool.reduce((u,[,a])=>u+a.length,0),6262)
for (const d of [2,3,4,5,6,7,8,11,12]) pool=normStage(d,pool)
const pending=new Set()
for (const [k,ys] of pool) for (const y of ys) pending.add(k+' '+y)
eq(pending.size,24)
console.log('PASS Node, 6238 dual odd factor witnesses')

const read=f=>fs.readFileSync(f,'utf8')
const data=f=>JSON.parse(read(f))
const A='boundary/eight/six/seven/affine/base/kit/'
const pd=new Map(data(A+'unknown_census_11383.json').rows
  .map(x=>[x[0],x.at(-1)]))
const N=n=>Array.from({length:n},(_,i)=>i)
const coc={t:[[0,1,3,4,2],N(125).map(i=>
  Math.floor(i/25)*Math.floor((Math.floor(i/5)%5+i%5)/5))]}
function diagram(d) {
  const n=d.length, ends=new Map(), next=[]
  for (let i=0;i<n;i++) for (let j=0;j<4;j++) {
    const u=d[i][j], k=i*4+j
    if (ends.has(u)) {
      next[k]=ends.get(u)
      next[next[k]]=k
    } else ends.set(u,k)
  }
  const path=[]
  let pos=0
  for (const _ of N(2*n)) {
    path.push(pos)
    pos=next[pos^2]
  }
  eq(pos,0)
  eq(new Set(path).size,2*n)
  const a=path.filter(x=>!(x&1))
  eq(a.length,n)
  const events=path.map(x=>[x&1,a.findIndex(y=>(x>>2)===(y>>2))])
  const t=a.map(x=>{
    const s=path.includes((x&~3)|((x+3)&3))?1:-1
    const j=path.findIndex(y=>(y>>2)===(x>>2) && (y&1))
    const b=path.slice(0,j).filter(y=>!(y&1)).length%n
    return s*(b+1)
  })
  return [events,t]
}
function detector(tag) {
  const m=muls
  const inv=m.map(row=>row.indexOf(0))
  assert(inv.every(x=>x>=0))
  const conjugate=(g,x)=>m[m[g][x]][inv[g]]
  const allowed=N(m.length)
  const [H,f]=coc[tag]
  const l=H.length
  eq(H[0],0)
  eq(new Set(H).size,l)
  const h=H.map(a=>H.map(b=>H.indexOf(m[a][b])))
  assert(h.flat().every(x=>x>=0))
  const F=(a,b,c)=>f[(a*l+b)*l+c]
  eq(f.length,l**3)
  const r=N(l)
  for (const x of r) for (const y of r) for (const z of r) {
    if (!(x*y*z)) eq(F(x,y,z),0)
    for (const w of r) {
      const a=F(y,z,w)-F(h[x][y],z,w)+F(x,h[y][z],w)
      const b=F(x,y,h[z][w])-F(x,y,z)
      assert((a-b)%l===0)
    }
  }
  // Use largest representatives, independent of the generator.
  const T=[], loc=new Map()
  for (const g of allowed.slice().reverse()) {
    if (loc.has(g)) continue
    for (const j of r) {
      const u=m[H[j]][g]
      assert(!loc.has(u))
      loc.set(u,[T.length,j])
    }
    T.push(g)
  }
  eq(loc.size,allowed.length)
  function triple(a,b,c) {
    let x=0
    for (const u of T) {
      const [j,s]=loc.get(m[u][a])
      const [v,t]=loc.get(m[T[j]][b])
      const [,w]=loc.get(m[T[v]][c])
      x+=F(s,t,w)
    }
    return x
  }

  return function(path,t,v) {
    const n=t.length, u=v, mu=u[0]
    eq(v.length,n)
    const X=[],Y=[],R=[],H=[]
    for (const [i,s] of t.entries()) {
      const j=(i+1)%n
      const a=u[Math.abs(s)-1]
      X[i]=u[s>0?i:j]
      Y[i]=u[s>0?j:i]
      H[i]=a
      eq(conjugate(a,X[i]),Y[i])
    }
    // Solve the right-region edge equations in the planar graph.
    const e=N(n).map(()=>[])
    for (let z=0;z<path.length;z++) {
      const [a,i]=path[z],[b,j]=path[(z+1)%path.length]
      const after=a?(t[i]>0?Y[i]:0):(t[i]>0?0:H[i])
      const before=b?(t[j]>0?0:Y[j]):(t[j]>0?H[j]:0)
      const g=m[after][inv[before]]
      e[i].push([j,g])
      e[j].push([i,inv[g]])
    }
    const todo=[0]
    R[0]=mu
    for (const i of todo) for (const [j,g] of e[i]) {
      const r=m[R[i]][g]
      if (R[j]===undefined) {
        R[j]=r
        todo.push(j)
      } else eq(R[j],r)
    }
    eq(todo.length,n)
    const C=(g,h,x)=>{
      const y=conjugate(h,x)
      return triple(g,h,x)-triple(g,y,h)+triple(conjugate(g,y),g,h)
    }
    let score=0,w=0
    const steps=[]
    for (const [i,s] of t.entries()) {
      const r=R[i], h=H[i], x=X[i], y=Y[i]
      score+=Math.sign(s)*(triple(r,h,x)-triple(r,y,h))
      if (s<0) score+=C(h,inv[h],u[i])
      steps.push([s<0?inv[h]:h,u[i]])
      w+=Math.sign(s)
    }
    for (let i=0;i<Math.abs(w);i++) {
      if (w>0) score+=C(mu,inv[mu],mu)
      steps.push([w>0?inv[mu]:mu,mu])
    }
    function merge(i,j) {
      if (j-i===1) return steps[i]
      const mid=(i+j)>>1
      const [b,x]=merge(i,mid),[a,y]=merge(mid,j)
      eq(conjugate(b,x),y)
      score-=C(a,b,x)
      return [m[a][b],x]
    }
    eq(merge(0,steps.length),[0,mu])
    return (score%l+l)%l||0
  }
}

const measure=detector('t')
const remaining={}
for (const [i,row] of rows('bars.jsonl').entries()) {
  const [k,v,z]=JSON.parse(row)
  assert(pending.delete(k+' '+v))
  const [path,t]=diagram(pd.get(k))
  eq(measure(path,t,v),z)
  if (!z) remaining[i]=[k,t,v]
}
eq(pending.size,0)
eq(Object.keys(remaining).map(Number),seq(8).concat([12,13,14,15]))
for(const i of [12,13,14,15]) eq(remaining[i][0],'19nh_000122860')
console.log('PASS Node, 24 bar evaluations, 12 nonzero')
require('./rigidity.js').proof(remaining)
