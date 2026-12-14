'use strict'
const fs=require('node:fs')
const assert=require('node:assert/strict')
const eq=assert.deepStrictEqual
const {build,longitude,cmp,N}=require('./project')
const {diagram,sylow}=require('./chains')
const heis=require('./heis')
const {field,twins,permutation,six}=require('./polys')
const read=f=>fs.readFileSync(f,'utf8')
const lines=f=>read(f).trim().split(/\r?\n/)
const rows=f=>lines(f).map(JSON.parse)
const data=f=>JSON.parse(read(f))
const B='climb/icosa/eleven/boundary/'
const home=B+'eight/six/seven/affine/base/kit/'
const pd=new Map(data(home+'unknown_census_11383.json')
  .rows.map(a=>[a[0],a.at(-1)]))
const traces=k=>diagram(pd.get(k))
const key=(k,v)=>k+' '+v

function readbank(f) {
  const s=lines(f)
  let i=0
  return (name,n)=>{
    eq(s[i++],'K '+name+' '+n)
    const out=[]
    while (s[i]?.startsWith('R ')) out.push(s[i++])
    const d=s[i++].split(' ')
    eq(d[0],'D')
    eq(d[1],name)
    eq(+d.at(-1),out.length)
    eq(new Set(out).size,out.length)
    if (i===s.length) i=-1
    return [out.sort(),d.slice(2).map(Number)]
  }
}

function search(g) {
  const {m,iv,j,S,G,central}=g
  const N0=N(720)
  const C=N0.map(z=>m[z].map(x=>m[x][iv[z]]))
  const classInfo=new Map()
  for (const b of N0) if (S[b]) {
    const x=C.map(u=>u[b])
    if (Math.min(...x)!==b) continue
    const D=C.filter(u=>u[b]===b)
    const r=new Set(x).size
    eq(D.length*r,720)
    classInfo.set(b,[D,r])
  }
  function order(v) {
    const t=new Set([0]),q=[0]
    for (const a of new Set(v)) {
      if (t.has(a)) continue
      // Enlarge by the new generator and all old generators.
      const gens=[a,...v.filter(x=>t.has(x))]
      for (const r of q) for (const s of gens) {
        const z=m[s][r]
        if (!t.has(z)) {
          t.add(z)
          if (t.size>360) return 720
          q.push(z)
        }
      }
    }
    return t.size
  }

  function audit(tag,kits,expected) {
    const A=readbank(tag+j+'.gpu'), C=readbank(tag+j+'.ord')
    const left=new Set()
    let count=0,trials=0,hits=0
    const plan=lines(tag+'.plan')
    const raw=lines(tag+'.in')
    const lifts=tag==='controls'?null:rows(tag+j+'.lift')
    eq(plan.length,raw.length)
    for (const [i,s] of raw.entries()) {
      const [k,len,...word]=s.split(' ')
      const t=word.map(Number)
      eq(t,diagram(kits.get(k))[1])
      const [u,d,...a]=plan[i].split(' ')
      eq(u,k)
      eq(+d,a.length)
      const reach=new Set(a.map(Number))
      for (let h=0;h<t.length;h++) {
        for (const [r,s] of t.entries()) {
          if (!reach.has(Math.abs(s)-1)) continue
          let z=(r+1)%t.length
          if (reach.has(z)) reach.add(r)
          if (reach.has(r)) reach.add(z)
        }
      }
      eq(reach.size,t.length)
      const [v,stats]=A(k,+len)
      eq(v,C(k,+len)[0])
      const w=[...classInfo.values()]
      eq(stats[0],w.reduce((n,[_,r])=>n+r**(a.length-1),0))
      trials+=stats[0]
      let multiplicity=w.length
      const survive=[]
      for (const row of v) {
        const [r,h,...y]=row.split(' ').slice(1).map(Number)
        eq(longitude(m,iv,t,y),h)
        eq(order(y),r)
        count++
        const [D]=classInfo.get(y[0])
        let z=0
        for (const c of D) {
          const d=cmp(y,y.map(a=>c[a]))
          assert(d<=0)
          if (d===0) z++
        }
        assert(z>0 && D.length%z===0)
        multiplicity+=D.length/z
        if (lifts && r===720 && !h && central(t,y)) {
          left.add(key(k,y))
          survive.push(y)
        }
      }
      eq(multiplicity,stats[1])
      hits+=stats[1]
      if (lifts) {
        eq(lifts[i][0],k)
        eq(lifts[i][1].sort(cmp),survive.sort(cmp))
      }
    }
    eq(raw.length,expected)
    console.log('ENUM',j,tag,trials,count,hits,left.size)
    return left
  }
  audit('controls',new Map(Object.entries(data(B+'calpd.json'))),27)
  const test=audit('three',pd,3)
  const S0=audit('delta',pd,5184)
  for (const s of test) assert(S0.has(s))
  return S0
}

function test(g) {
  const {j,G,m,iv,T}=g
  const bank=search(g)
  const name='o'+j+'.m9.241'
  const dual=rows(name+'.dual')
  const pool=new Set()
  let n=0,count=0
  for (const [k,values] of rows(name)) {
    const [u,out]=dual[n++]
    eq(u,k)
    let i=0
    for (const [v,r,f] of values) {
      const id=key(k,v)
      assert(bank.delete(id))
      if (r[0]==='prime') {
        field(241).verify(f,out[i++],r,permutation(G[v[0]]),1)
      } else pool.add(id)
    }
    eq(i,out.length)
    count+=i
  }
  eq(n,5184)
  eq(bank.size,0)
  console.log('DELETED',j,count,pool.size)
  const left=new Set(pool)
  for (const p of [2,3,5]) {
    const tag=j+'.'+p
    const test=sylow(m,iv,traces,tag)
    const seen=new Set(pool)
    for (const [k,v,y,i] of rows('measure'+tag)) {
      const id=key(k,v)
      assert(seen.delete(id))
      if (test(k,v,y,i)) left.delete(id)
    }
    eq(seen.size,0)
  }
  eq(left,new Set(data('pool'+j).map(r=>key(...r))))
  const L=new Set(left)
  const tri=heis(g,traces)
  for (const [k,v,a,b] of rows('trio'+j)) {
    const id=key(k,v)
    assert(L.delete(id))
    if (tri(k,v,a,b)) left.delete(id)
  }
  eq(L.size,0)
  let twinsDone=0,sixDone=0
  const params=new Map()
  for (const tag of ['10','11','20','21','22']) {
    const file='ztwins'+j+'.'+tag
    const q=rows(file+'.dual')
    for (const [k,v,r,f] of rows(file)) {
      if (r[0]!=='prime') continue
      const [u,y,a]=q.shift()
      eq([u,y],[k,v])
      const t=v[0]+tag
      if (!params.has(t)) params.set(t,twins(T[v[0]],j,tag))
      field(9).verify(f,a,r,...params.get(t))
      left.delete(key(k,v))
      twinsDone++
    }
    eq(q.length,0)
  }
  const before=new Set(left)
  for (const p of (j===3?[7,17,23,29,241]:[7])) {
    const file='sixstep.'+j+'.'+p+'.0'
    const q=rows(file+'.dual')
    const seen=new Set(before)
    for (const [k,v,tests] of rows(file)) {
      const id=key(k,v)
      assert(seen.delete(id))
      const [u,y,H]=q.shift()
      eq([u,y],[k,v])
      for (const [tag,[r,f]] of tests.entries()) {
        if (r[0]!=='prime') continue
        const [w,z,a]=H.shift()
        eq(w,tag)
        assert(z>=0 && z<4)
        field(p).verify(f,a,r,...six(G[v[0]],j,p,tag))
        left.delete(id)
        sixDone++
      }
      eq(H.length,0)
    }
    eq(q.length+seen.size,0)
  }
  console.log('TENSOR',j,twinsDone,'SIX',sixDone,'LEFT',left.size)
  return left
}

require('./order')()
const answer=data('left.json')
eq(answer.length,22)
for (const j of [1,2,3]) {
  const want=answer.filter(a=>a[0]===j).map(a=>key(...a.slice(1)))
  eq(test(build(j)),new Set(want))
}
console.log('PASS Node order-720 transcript')
