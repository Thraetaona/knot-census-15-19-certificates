'use strict'
const assert=require('node:assert/strict')
const eq=assert.deepStrictEqual
const {N}=require('./facets/project')
const {mod,mm,transpose,rank}=require('./infinitesimal')

function frobenius(f) {
  const n=f.length-1
  const u=Number(f[n]%7n)
  assert(u)
  const k=N(7).find(a=>mod(u*a,7)===1)
  const c=f.slice(0,-1).map(x=>mod(-Number(x%7n)*k,7))
  let z=N(n).map(i=>Number(!i))
  const A=[]
  for (const i of N(n)) {
    A.push(z.slice())
    for (let j=0;j<7;j++) {
      const h=z.pop()
      z.unshift(0)
      z=z.map((y,w)=>mod(y+h*c[w],7))
    }
  }
  eq(rank(A,7),n)
  eq(rank(A.map((a,i)=>a.map((x,j)=>mod(x-Number(i===j),7))),
          7),n-1)
}

function local(f,p,b) {
  const P=BigInt(p), fix=x=>(x%P+P)%P
  const evalp=v=>v.reduceRight((u,x)=>b*u+x,0n)
  const part=x=>{
    assert(x)
    let c=1n
    while (x%P===0n) {
      c*=P
      x/=P
    }
    return c
  }
  const s=part(evalp(f))
  const r=part(evalp(f.slice(1).map((z,i)=>z*BigInt(i+1))))
  assert(s>r*r)
  function value(row) {
    eq(row.length,f.length)
    const d=row.at(-1)
    assert(d>0n)
    const q=part(d)
    assert(q*r<s)
    const u=evalp(row.slice(0,-1))
    eq(u%q,0n)
    const k=Number(fix(d/q))
    const a=N(p).find(t=>t*k%p===1)
    return Number(fix(u/q*BigInt(a)))
  }
  const mat=v=>{
    eq(v.length,36)
    return N(6).map(i=>v.slice(i*6,i*6+6).map(value))
  }
  return {value,mat}
}

function quotient(A,U) {
  const pick=[]
  for (let i=0;i<6;i++) {
    const k=pick.concat(i)
    if (rank(k.map(h=>transpose(U)[h]),5)>pick.length) {
      pick.push(i)
    }
  }
  eq(pick.length,3)
  const prod=(x,y)=>mm(x,y,5)
  const G=N(125).map(x=>N(3).map(i=>Math.floor(x/5**i)%5))
  const B=G.map(x=>prod([x],U)[0].join(''))
  eq(new Set(B).size,125)
  const perms=A.map(h=>{
    const a=prod(U,h).map(row=>G[B.indexOf(row.join(''))])
    assert(a.every(Boolean))
    eq(prod(a,U),prod(U,h))
    const y=prod(G,transpose(a)).map(([x,u,v])=>x+5*u+25*v)
    eq(new Set(y).size,125)
    return y
  })
  const times=(x,y)=>x.map(i=>y[i])
  const pool=[N(125)], seen=new Set(pool.map(String))
  for (const g of pool) for (const x of perms) {
    const z=times(g,x)
    const k=String(z)
    if (!seen.has(k)) {
      pool.push(z)
      seen.add(k)
      assert(pool.length<=60)
    }
  }
  eq(pool.length,60)
  assert(perms.some(h=>perms.some(g=>
    String(times(g,h))!==String(times(h,g)))))
}

module.exports={frobenius,local,quotient}
