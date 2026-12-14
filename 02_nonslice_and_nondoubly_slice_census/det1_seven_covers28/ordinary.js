'use strict'
const assert=require('node:assert/strict')
const {gauss,value,power,mod,prime,range}=require('./fox.js')

function ordinary(rel) {
  const l=rel.length-1
  const halves=[[-1,-1,1],[2,-2,-2,1],[-2,-1,2],[3,-1,-2,1]]
  const choices=[]
  for (const g of halves) {
    const f=Array(2*g.length-1).fill(0)
    g.forEach((u,i)=>g.forEach((v,j)=>f[i+g.length-1-j]+=u*v))
    for (const sign of [1,-1]) {
      for (let shift=0;shift+f.length<=l+1;shift++) {
        choices.push([f.map(t=>t*sign),shift])
      }
    }
  }
  let surviving=choices
  let product=1n
  for (const p of [1000003,1000033,1000037]) {
    assert(prime(p))
    product*=BigInt(p)
    for (let t=0;t<=l;t++) {
      const a=rel.slice(0,l).map(([i,j,k])=>{
        const r=new Float64Array(l)
        if (i<l) r[i]=p-1
        if (j<l) r[j]=mod(r[j]+1-t,p)
        if (k<l) r[k]=(r[k]+t)%p
        return r
      })
      const d=gauss(a,p)
      surviving=surviving.filter(([f,s])=>
        d===power(t,s,p)*value(f,t,p)%p)
    }
  }
  assert(product>4n**BigInt(l)+100n)
  assert.equal(surviving.length,1)
  const [f]=surviving[0]
  assert(f.length>1)
  for (const t of [1,-1]) {
    const val=f.reduce((a,v,j)=>a+v*(t**j),0)
    assert.equal(Math.abs(val),1)
  }
}

module.exports=ordinary
