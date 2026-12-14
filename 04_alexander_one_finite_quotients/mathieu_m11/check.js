'use strict'
const assert=require('node:assert/strict')
const eq=assert.deepStrictEqual
const fs=require('node:fs')
const {diagram,table,orbit,expand,detector}=require('./chains')
const {field}=require('./polys')
const text=f=>fs.readFileSync(f,'utf8')
const read=f=>JSON.parse(text(f))
const lines=f=>text(f).trimEnd().split(/\r?\n/)
const N=n=>Array.from({length:n},(_,i)=>i)
const size=7920, which=N(size)

function generator(...cycles) {
  const y=N(11)
  for (const v of cycles)
    v.forEach((x,i)=>y[x-1]=v[(i+1)%v.length]-1)
  return y
}
const U=generator([2,10],[4,11],[5,7],[8,9])
const V=generator([1,4,3,8],[2,5,6,9])
const code=x=>String.fromCharCode(...x)
const key=g=>(((g[3]*11+g[5])*11+g[9])*11+g[8])
const G=[N(11)]
const seen=new Set([code(G[0])])
for (const g of G) for (const a of [U,V]) {
  const p=g.map(i=>a[i])
  if (!seen.has(code(p))) {
    seen.add(code(p))
    G.push(p)
  }
}
eq(G.length,size)
G.sort((g,h)=>code(g)<code(h)?-1:code(g)>code(h)?1:0)
const idx=new Int16Array(14641).fill(-1)
G.forEach((g,i)=>{
  eq(idx[key(g)],-1)
  idx[key(g)]=i
})
const inv=new Uint16Array(size)
const M=G.map((x,i)=>{
  const r=new Uint16Array(size)
  for (let j=0;j<size;j++) {
    const y=G[j]
    const a=(x[y[3]]*11+x[y[5]])*11+x[y[9]]
    const k=idx[11*a+x[y[8]]]
    assert(k>=0)
    r[j]=k
    if (!k) inv[i]=j
  }
  return r
})
for (const i of which) eq(M[inv[i]][i],0)
const con=(a,b)=>M[M[a][b]][inv[a]]
const cent=new Map()
const sizes=new Set([1])
const unused=new Set(which.slice(1))
function take() {
  const x=unused.values().next().value
  const orbit=new Set(which.map(i=>con(i,x)))
  for (const i of orbit) assert(unused.delete(i))
  cent.set(x,which.filter(i=>con(i,x)===x))
  eq(cent.get(x).length*orbit.size,size)
  for (const y of [...sizes]) sizes.add(y+orbit.size)
}
while (unused.size) take()
eq(cent.size,9)
eq([...sizes].filter(i=>size%i===0),[1,size])
const mark=new Uint32Array(size)
const todo=new Uint16Array(size)
let ticket=0
function groupOrder(v,bound) {
  let n=1
  mark[0]=++ticket
  const steps=[]
  for (const x of v) {
    if (mark[x]===ticket) continue
    steps.push(M[x])
    for (let i=0;i<n;i++) {
      const a=todo[i]
      for (let j=0;j<steps.length;j++) {
        const y=steps[j][a]
        if (mark[y]!==ticket) {
          mark[y]=ticket
          todo[n++]=y
          if (bound && n>720) return size
        }
      }
    }
  }
  return n
}

function twelve() {
  const a=[9,80,153,4769,5513,5959,2870,2844,1994,2269,6935,
    2889,89]
  eq(groupOrder(a,false),660)
  const H=todo.slice(0,660)
  const rep=[], pos=[]
  for (const g of which) if (pos[g]===undefined) {
    for (const h of H) {
      eq(pos[M[g][h]],undefined)
      pos[M[g][h]]=rep.length
    }
    rep.push(g)
  }
  eq(rep.length,12)
  const perm=M.map(r=>rep.map(j=>pos[r[j]]))
  eq(new Set(perm.map(code)).size,size)
  return perm
}
const images={11:G,12:twelve()}
const raw=read('unknown_census_11383.json')
const all=new Map(raw.rows.map(r=>[r[0],r]))
eq(all.size,11382)
const W=lines('census_5590.jsonl')
const selected=new Set(W.map(s=>JSON.parse(s).name)
  .filter(k=>all.get(k)[4]))
eq(selected.size,5184)
const traces=new Map()
for (const s of lines('delta.in')) {
  const [k,n,...t]=s.split(' ')
  assert(selected.delete(k))
  const q=diagram(all.get(k).at(-1))
  eq(q[1],t.map(Number))
  eq(+n,t.length)
  traces.set(k,q)
}
eq(selected.size,0)
function review(t,v) {
  let u=0,w=0
  const m=v[0]
  for (let i=0;i<v.length;i++) {
    const g=v[Math.abs(t[i])-1]
    const a=t[i]>0?g:inv[g]
    eq(con(a,v[i]),v[(i+1)%v.length])
    u=M[a][u]
    w+=Math.sign(t[i])
  }
  for (let j=0;j<Math.abs(w);j++) u=M[w>0?inv[m]:m][u]
  return u
}
function least(v) {
  for (const h of cent.get(v[0])) {
    if (!h) continue
    for (const x of v) {
      const r=con(h,x)
      assert(r>=x)
      if (x!==r) break
    }
  }
}

function bank(src,visit) {
  let k,t,ct
  for (const s of lines(src)) {
    const parts=s.split(' ')
    if (parts[0]==='K') {
      k=parts[1]
      t=traces.get(k)[1]
      eq(+parts[2],t.length)
      ct=0
    } else if (parts[0]==='D') {
      eq(parts[1],k)
      eq(+parts.at(-1),ct)
    } else {
      eq(parts[0],'R')
      ct++
      visit(s,k,t,parts)
    }
  }
}
const mapId=(k,v)=>k+'|'+v.join(',')
function maps() {
  const remaining=new Set(), cand=new Set()
  for (const n of [3,4,5]) {
    bank('bank'+n+'.join',(line,k)=>{
      const id=k+' '+line
      assert(!remaining.has(id))
      remaining.add(id)
    })
  }
  eq(remaining.size,230929)
  let onto=0
  bank('delta.torus',(line,k,t,row)=>{
    assert(remaining.delete(k+' '+line))
    const [ord,lo,...v]=row.slice(1).map(Number)
    eq(v.length,t.length)
    assert(v.every(u=>u>0 && u<size))
    assert(v.some(x=>x!==v[0]))
    eq(review(t,v),lo)
    least(v)
    eq(groupOrder(v,true),ord)
    if (ord===size) {
      onto++
      if (!lo) cand.add(mapId(k,v))
    }
  })
  eq(remaining.size,0)
  eq(onto,52746)
  eq(cand.size,6430)
  return cand
}
function denominator(d,a,p) {
  const q=field(p),g=images[d][a]
  const used=new Set()
  let h=[1]
  for (const i of N(d)) if (!used.has(i)) {
    let j=i,n=0
    do {
      used.add(j)
      n++
      j=g[j]
    } while (j!==i)
    h=q.times(h,[1,...Array(n-1).fill(0),p-1])
  }
  const [y,z]=q.div(h,[1,p-1])
  eq(z,[])
  eq(y.length,d)
  return y
}

function first(tag,d,keep,all) {
  const list=lines(tag+'.dual'), todo=new Set(all)
  let j=0,ct=0
  for (const line of lines(tag)) {
    const [k,items]=JSON.parse(line)
    const [s,dual]=JSON.parse(list[j++])
    eq(s,k)
    let i=0
    for (const [v,r,f] of items) {
      const key=mapId(k,v)
      assert(todo.delete(key))
      if (r[0]==='prime') {
        const den=denominator(d,v[0],241)
        field(241).verify(f,dual[i++],r,den,1)
        keep.delete(key)
        ct++
      } else assert(['pass','skip'].includes(r[0]))
    }
    eq(i,dual.length)
  }
  eq(list.length,j)
  eq(todo.size,0)
  eq(ct,d===11?5648:5699)
}
function transfer(keep,all) {
  const [p,H,gen,raw]=read('hom2.bank')
  eq(p,2)
  eq(H.length,16)
  const tab=table(M,H)
  const D=detector(M,inv,orbit(M,H),16)
  const f=raw.map(v=>expand(tab,gen,v))
  eq(f.length,90)
  let ct=0
  const todo=new Set(all)
  for (const line of lines('hom2.jsonl')) {
    const [k,v,r,i]=JSON.parse(line)
    const key=mapId(k,v)
    assert(todo.delete(key))
    if (r) {
      eq(r,8)
      assert(i>=0 && i<f.length)
      ct++
      eq(D(...traces.get(k),v,f[i]),8)
      keep.delete(key)
    } else eq(i,-1)
  }
  eq(ct,5416)
  eq(todo.size,0)
}
function extras(d,p,keep,old) {
  const tag='zmore.'+d+'.0.'+p
  const list=lines(tag+'.dual'), todo=new Set(old)
  let i=0
  for (const line of lines(tag)) {
    const [k,v,r,f]=JSON.parse(line)
    const key=mapId(k,v)
    assert(todo.delete(key))
    if (r[0]!=='prime') continue
    const [s,w,y]=JSON.parse(list[i++])
    eq(s,k)
    eq(v,w)
    field(p).verify(f,y,r,denominator(d,v[0],p),1)
    keep.delete(key)
  }
  eq(todo.size,0)
  eq(i,list.length)
}
function controls() {
  const dr=lines('controls.in')
  const [z]=dr.filter(x=>x.startsWith('mxcap_00004 '))
  const t=z.split(' ').slice(2).map(Number)
  eq(t,[10,-8,-5,-3,-4,9,-3,7,11,2,-14,1,-12,13])
  const base=lines('splice.torus').filter(s=>s.startsWith('R '))
    .map(s=>s.split(' ').slice(1).map(Number))
    .sort((a,b)=>{
      for (let i=0;i<a.length;i++) if (a[i]!==b[i]) return a[i]-b[i]
      return 0
    }).map(a=>a.slice(2))
  eq(base.length,9235)
  for (const i of [0,...cent.keys()]) base.push(Array(11).fill(i))
  let zero=0,count=0
  for (const row of lines('mxextra.jsonl')) {
    const [j,u,y]=JSON.parse(row)
    eq(y.length,14)
    eq(y.slice(0,3).concat(y.slice(6)),base[j])
    eq(y[2],y[5])
    eq(review(t,y),u)
    if (!u) zero++
    count++
  }
  eq(count,182684)
  eq(zero,100083)
}

const cand=maps()
console.log('Node maps and image orders confirmed')
const keep=new Set(cand)
first('delta.d241',12,keep,cand)
first('delta.n241',11,keep,cand)
eq(keep.size,132)
transfer(keep,cand)
eq(keep.size,40)
const old=new Set(keep)
for (const [d,p] of [[12,5],[11,5],[11,3]]) extras(d,p,keep,old)
eq(keep.size,27)
const left=read('left.json')
eq(new Set(left.map(r=>r[0])).size,5)
for (const [k,v] of left) assert(keep.delete(mapId(k,v)))
eq(keep.size,0)
controls()
console.log('Node factors, bar witnesses and 27 holdouts confirmed')
