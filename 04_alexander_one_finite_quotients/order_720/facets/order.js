'use strict'
const assert=require('node:assert/strict')
const eq=assert.deepStrictEqual
const {geometry,N,key,plus,mul}=require('./project')
const seq=N(10)
const compose=(a,b)=>b.map(i=>a[i])
const inv=a=>seq.map(i=>a.indexOf(i))
const same=(a,b)=>key(a)===key(b)
const even=a=>a.flatMap((x,i)=>
  a.slice(i+1).filter(y=>x>y)).length%2===0
const conj=(a,b)=>compose(a,compose(b,inv(a)))
function group(G) {
  const bank=new Set([key(seq)]),q=[seq]
  for (const x of q) for (const g of G) {
    let z=compose(g,x)
    if (bank.has(key(z))) continue
    q.push(z)
    bank.add(key(z))
    if (q.length>720) return q
  }
  return q
}
function sign(G,j) {
  const values=new Map([[key(seq),0]]),q=[seq]
  for (const x of q) for (const [i,g] of G.entries()) {
    let y=compose(g,x), c=values.get(key(x))^((j>>i)&1)
    if (values.has(key(y))) {
      if (values.get(key(y))!==c) return false
    } else {
      values.set(key(y),c)
      q.push(y)
    }
  }
  return q.length===720
}

function orders() {
  const a=geometry([1,1,0,1],0)
  const b=geometry([1,3,0,1],0)
  const u=geometry([0,1,1,0],0)
  const K=new Set(group([a,b,u]).map(key))
  eq(K.size,360)
  const L=[]
  function visit(z,r) {
    if (r.length) {
      for (let i of r) visit([...z,i],r.filter(h=>h!==i))
      return
    }
    const y=[0,...z,9]
    if (N(9).every(x=>N(9).every(t=>
      y[plus(x,t)]===plus(y[x],y[t])))) L.push(y)
  }
  const list=N(9).slice(1)
  visit([],list)
  eq(L.length,48)
  eq(L.filter(x=>K.has(key(conj(x,u)))).length,16)
  const sl=L.filter(even)
  eq(sl.length,24)
  const pair=[]
  for (const x of sl) for (const y of sl) {
    if (group([x,y]).length===8) pair.push([x,y])
  }
  const [x,y]=pair[0],S=group([x,y])
  const gen=new Set(S.map(key))
  assert(sl.every(z=>S.every(t=>gen.has(key(conj(z,t))))))
  eq(new Set(S.map(z=>z[1])).size,8)
  const seen=new Set()
  let count=0
  for (const [r,t] of pair) {
    // Recover e on 1,...,8 from the two conjugation equations.
    let e=seq.slice(), q=[1], ok=true
    e[0]=9
    e[9]=0
    for (const i of q) for (const [g,h] of [[x,r],[y,t]]) {
      const z=g[i], value=h[e[i]]
      if (q.includes(z)) ok=ok && e[z]===value
      else {
        e[z]=value
        q.push(z)
      }
    }
    if (!ok || !even(e) || seen.has(key(e))) continue
    seen.add(key(e))
    eq(q.length,8)
    eq(new Set(e).size,10)
    const G=[a,b,x,y,e]
    if (group(G).length>720) continue
    assert(N(32).slice(1).some(j=>sign(G,j)))
    count++
  }
  eq(count,3)
  console.log('PASS Node automorphisms and index two',count)
}
module.exports=orders
if (require.main===module) orders()
