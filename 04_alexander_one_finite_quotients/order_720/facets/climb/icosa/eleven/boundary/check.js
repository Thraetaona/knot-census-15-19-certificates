'use strict'
const fs=require('node:fs')
const assert=require('node:assert/strict')
const eq=assert.deepStrictEqual
const read=f=>fs.readFileSync(f,'utf8')
const data=f=>JSON.parse(read(f))
const ext=data('extensions.json')
const coc=data('cocycles.json')
const A='eight/six/seven/affine/base/kit/'
const pd=new Map(data(A+'unknown_census_11383.json').rows
  .map(x=>[x[0],x.at(-1)]))
const N=n=>Array.from({length:n},(_,i)=>i)
const odd=a=>a.reduce((u,x,i)=>
  u^a.slice(0,i).filter(y=>y>x).length%2,0)
function perms(xs) {
  if (!xs.length) return [[]]
  return xs.flatMap(x=>perms(xs.filter(y=>y!==x)).map(y=>[x,...y]))
}
function gl() {
  // Translation, a primitive multiplier and inversion.
  const gens=[[1,2,3,4,5,6,0,7],[0,3,6,2,5,1,4,7],
              [7,1,4,5,2,3,6,0]]
  const queue=[N(8)], seen=new Set([String(queue[0])])
  for (const g of queue) for (const h of gens) {
    const t=h.map(i=>g[i])
    if (!seen.has(String(t))) {
      seen.add(String(t))
      queue.push(t)
    }
  }
  eq(queue.length,336)
  return queue.sort()
}

const models={}
for (const [k,G] of [['s5',perms(N(5))],['g7',gl()],
                      ['a6',perms(N(6)).filter(g=>!odd(g))]]) {
  const n=G.length
  const pos=new Map(G.map((g,i)=>[String(g),i]))
  const rows=G.map(x=>Uint16Array.from(G,y=>{
    const i=pos.get(String(y.map(j=>x[j])))
    assert(i>=0)
    return i
  }))
  models[k]=[G,rows]
  if (!ext[k]) continue
  const s=ext[k].map(v=>Uint8Array.from(v,Number))
  eq(s.length,n)
  for (const i of N(n)) {
    eq(s[i].length,n)
    assert(s[i].every(t=>t<2))
    eq(s[i][0]|s[0][i],0)
    for (let j=0;j<n;j++) for (let h=0;h<n;h++) {
      const a=s[i][j]^s[rows[i][j]][h]
      const b=s[j][h]^s[i][rows[j][h]]
      if (a!==b) assert.fail('factor set')
    }
  }
  const lift=N(2*n).map(i=>Uint16Array.from(N(2*n),j=>{
    const x=i>>1,y=j>>1
    return 2*rows[x][y]+(((i^j)&1)^s[x][y])
  }))
  models[k].push(lift)
}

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
  const k={a:'s5',s:'s5',p:'g7',q:'a6',v:'a6'}[tag]
  const [G,base,cover]=models[k]
  const lift=tag==='s'||tag==='v'
  const m=lift?cover:base
  const inv=m.map(row=>row.indexOf(0))
  assert(inv.every(x=>x>=0))
  const conjugate=(g,x)=>m[m[g][x]][inv[g]]
  const allowed=N(m.length).filter(i=>tag!=='a'||!odd(G[i]))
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

  function colors(t,v) {
    if (!lift) return v
    // Lift backwards, fixing the representative at meridian zero.
    const w=[2*v[0]], n=t.length
    for (let i=n-1;i>=0;i--) {
      const a=2*v[Math.abs(t[i])-1]
      const g=t[i]>0?inv[a]:a
      const z=conjugate(g,w[(i+1)%n])
      eq(z>>1,v[i])
      if (i) w[i]=z
      else eq(w[0],z)
    }
    return w
  }
  return function(path,t,v) {
    if (tag==='a' && v.some(i=>odd(G[i]))) return null
    const n=t.length, u=colors(t,v), mu=u[0]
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

const evaluate=Object.fromEntries(Object.keys(coc)
  .map(k=>[k,detector(k)]))
const rec=read('values.jsonl').trim().split(/\r?\n/).map(JSON.parse)
const start=data('start.json')
eq(rec.length,33)
eq(start.length,rec.length)
const types={s5:'as',g7:'p',a6:'qv'}
const live=[]
for (const [i,[k,name,v]] of start.entries()) {
  const [p,t]=diagram(pd.get(name))
  const scores={}
  for (const tag of types[k]) {
    const z=evaluate[tag](p,t,v)
    if (z!==null) scores[tag]=z
  }
  eq(rec[i],[i,k,name,scores])
  if (!Object.values(scores).some(Boolean)) live.push(i)
}
console.log('PASS Node region graph, balanced products, lifts,',
            'transfer, all 33 records. Surviving indices',live)
