'use strict'
const assert=require('node:assert/strict')
const eq=assert.deepEqual
const fs=require('node:fs')
const {arcs,coverOrder,prime,mod,power,range,key}=
  require('./fox.js')

function system(rel,m,q,lift=false) {
  const n=m*rel.length, R=[]
  function add(plus,minus) {
    const v=Array(n).fill(0)
    plus.forEach(i=>v[i]++)
    minus.forEach(i=>v[i]--)
    R.push(v.map(x=>mod(x,q)))
  }
  for (let a=0;a<n;a+=m) add(range(m).map(s=>a+s),[])
  for (let s=0;s<m;s++) {
    add([n-m+s],[])
    const t=(s+1)%m
    for (const [i,j,k] of rel)
      add([m*i+s,m*j+t],[m*j+s,m*k+t])
  }
  const equations=R.map(row=>[...row])
  if (lift) return {equations}
  let h=0
  const free=[], pivot=[]
  for (let j=n-1;j>=0;j--) {
    let i=h
    while (i<R.length && !R[i][j]) i++
    if (i===R.length) {
      free.push(j)
      continue
    }
    const z=power(R[i][j],q-2,q)
    const tmp=R[h]
    R[h]=R[i].map(x=>x*z%q)
    if (i!==h) R[i]=tmp
    for (let a=0;a<R.length;a++) {
      if (a===h || !R[a][j]) continue
      const b=R[a][j]
      R[a]=R[a].map((x,t)=>mod(x-b*R[h][t],q))
    }
    pivot.push(j)
    h++
  }
  return {n,free,equations}
}

const rotate=x=>m=>x.map((_,i)=>x[i%m===m-1?i+1-m:i+1])
const multiple=(v,a,p)=>v.map(x=>x*a%p)
const unit=(x,p)=>x.some(t=>t%p!==0)

function subgroup(rel,m,p,e,items,weights) {
  const {n,free,equations}=system(rel,m,p)
  const d=free.length
  eq(d,e===6?6:2)
  const basic=new Map()
  const lifted=[]
  for (const [i,r] of items) {
    const {x,p:q,spin}=r
    assert(q===p || q===25 && p===5 && m===4 && e===4)
    eq(x.length,n)
    assert(x.every(t=>Number.isInteger(t)&&0<=t&&t<q))
    assert(unit(x,p))
    // Regenerate the relations mod q, including primitive lifts.
    const rows=q===p?equations:system(rel,m,q,true).equations
    for (const row of rows) {
      const t=row.reduce((s,v,j)=>s+v*x[j],0)
      eq(t%q,0)
    }
    if (spin!==1) {
      assert(Number.isInteger(spin) && spin>1 && spin<q)
      assert((spin*spin-1)%p!==0)
      eq(rotate(x)(m),multiple(x,spin,q))
    }
    if (q>p) {
      lifted.push(i)
      weights.set(i,20)
      continue
    }
    basic.set(i,r)
  }
  const ids=[...basic.keys()]
  if (e===2) {
    eq(ids.length,2)
    eq(lifted,[])
    const eig=ids.map(i=>basic.get(i).spin)
    assert(!eig.includes(1))
    eq(eig[0]*eig[1]%p,1)
    for (const i of ids) weights.set(i,p-1)
    return ids.map(i=>[i])
  }

  const who=new Map()
  const subspaces=new Map()
  const project=v=>free.map(j=>v[j]%p)
  for (const [i,r] of basic) {
    const vectors=new Map()
    let v=r.x
    for (let j=0;j<m;j++) {
      for (let a=1;a<p;a++) {
        const c=multiple(v,a,p)
        const tag=key(project(c))
        assert(unit(project(c),p))
        if (vectors.has(tag)) eq(vectors.get(tag),c)
        if (who.has(tag)) eq(who.get(tag),i)
        vectors.set(tag,c)
        who.set(tag,i)
      }
      v=rotate(v)(m)
    }
    weights.set(i,vectors.size)
    subspaces.set(i,vectors)
  }
  if (e===6) {
    eq([p,m,ids.length,lifted.length],[2,7,2,0])
    const polynomials=new Set()
    for (const vectors of subspaces.values()) {
      eq(vectors.size,7)
      for (const x of vectors.values()) {
        const y=rotate(x)(m),z=rotate(y)(m),w=rotate(z)(m)
        const u=x.map((s,j)=>s^w[j])
        assert(key(u)===key(y)||key(u)===key(z))
        polynomials.add(key(u)===key(y))
        for (const b of vectors.values()) {
          if (b===x) continue
          const t=x.map((a,j)=>a^b[j])
          eq(vectors.get(key(project(t))),t)
        }
      }
    }
    eq(polynomials.size,2)
    return ids.map(i=>[i])
  }
  eq(e,4)
  eq(who.size,p*p-1)
  if (m===3) {
    assert(p===2 || p===5)
    eq(lifted.length,0)
    for (const i of ids) {
      const x=basic.get(i).x
      // There are no F_p lines stabilized by a nontrivial
      // order-three automorphism for these two primes.
      for (let a=1;a<p;a++) {
        assert(key(rotate(x)(m))!==key(multiple(x,a,p)))
      }
    }
    return [ids]
  }
  eq([m,p,lifted.length],[4,5,2])
  const choices=[ids]
  const reduced=[]
  for (const i of lifted) {
    const r=items.get(i),s=r.spin
    eq(s*s%25,24)
    const a=who.get(key(project(r.x)))
    eq(basic.get(a).spin,s%5)
    reduced.push(a)
    choices.push([i,a])
  }
  assert(reduced[0]!==reduced[1])
  return choices
}

function factors(n) {
  const f=[]
  for (let j=2;j*j<=n;j++) {
    if (n%j) continue
    let e=0
    while (n%j===0) {
      n/=j
      e++
    }
    f.push([j,e])
  }
  if (n>1) f.push([n,1])
  return f
}

function classify(knots,rows) {
  const weights=new Map()
  const tab=['knot m order passing all usable_orbits '+
             'passing_candidates all_candidates']
  tab[0]=tab[0].split(' ').join('\t')
  const cnt={incidences:0,covers:0,candidates:0,
    passing:0,blocked:0,characters:0,norms:0,orbits:rows.length,
    non_norm_orbits:0}
  eq(Object.keys(knots).length,7)
  for (const [k,v] of Object.entries(knots)) {
    const rel=arcs(v.pd)
    eq(coverOrder(rel,2),1n)
    for (const m of [3,4,5,7]) {
      const size=coverOrder(rel,m)
      const n=Number(size)
      assert(Number.isSafeInteger(n) && n>1)
      let groups=[[]]
      for (const [p,e] of factors(n)) {
        assert(prime(p))
        const items=new Map()
        rows.forEach((r,i)=>{
          if (r.k===k && r.m===m && r.p%p===0) {
            assert(!weights.has(i))
            items.set(i,r)
          }
        })
        const opts=subgroup(rel,m,p,e,items,weights)
        groups=groups.flatMap(x=>opts.map(y=>x.concat(y)))
      }
      for (const g of groups) {
        g.sort((a,b)=>a-b)
        for (const i of g) cnt.incidences+=weights.get(i)
      }
      const ok=groups.filter(g=>g.every(i=>rows[i].factor!==null))
      cnt.covers++
      cnt.passing+=ok.length
      cnt.candidates+=groups.length
      if (!ok.length) cnt.blocked++
      tab.push([k,m,size,ok.length,groups.length,
                new Set(groups.flat()).size,
                ok.map(key).join('|'),groups.map(key).join('|')]
               .join('\t'))
    }
  }
  eq(weights.size,rows.length)
  for (const [i,n] of weights) {
    cnt.characters+=n
    if (rows[i].factor===null) cnt.non_norm_orbits++
    else cnt.norms+=n
  }
  eq(tab.join('\n')+'\n',fs.readFileSync('atlas.tsv','ascii'))
  eq(cnt,JSON.parse(fs.readFileSync('summary.json')))
  return cnt
}

module.exports=classify
