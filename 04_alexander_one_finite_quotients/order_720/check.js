'use strict'
const fs=require('fs')
const assert=require('node:assert/strict')
const eq=assert.deepStrictEqual
const {diagram}=require('./facets/chains')
const {build,longitude}=require('./facets/project')
const {verify}=require('./linear')
const {exact}=require('./field')
const {tangent,compare}=require('./infinitesimal')
const {frobenius,local,quotient}=require('./special')
process.chdir(__dirname)
const read=f=>JSON.parse(fs.readFileSync(f,'ascii')
  .replace(/-?\d{15,}/g,'"$&"'))
const big=a=>Array.isArray(a)?a.map(big):BigInt(a)
const left=read('facets/left.json')
const root='facets/climb/icosa/eleven/boundary/'
const kit=root+'eight/six/seven/affine/base/kit/'
const file=kit+'unknown_census_11383.json'
const census=JSON.parse(fs.readFileSync(file))
const pd=new Map(census.rows
  .map(x=>[x[0],x.at(-1)]))
eq(pd.size,11382)
const rest=[]
const fields=[]
const twin=(m,y,z)=>{
  const graph=[[0,0]], D=new Map(graph)
  for (const [a,b] of graph) for (const [j,k] of y.entries()) {
    const c=m[a][k], q=m[b][z[j]]
    if (!D.has(c)) {
      D.set(c,q)
      graph.push([c,q])
    }
    eq(D.get(c),q)
  }
  eq(D.size,720)
  eq(new Set(D.values()).size,720)
}
for (const j of [1,2,3]) {
  const {T,m,iv,sig}=build(j)
  const rows=left.filter(r=>r[0]===j)
  eq(rows.length,j===3?10:6)
  for (const [i,[_,k,y]] of rows.entries()) {
    const t=diagram(pd.get(k))[1]
    eq(longitude(m,iv,t,y),0)
    const g=y.map(h=>T[h])
    const h=j===1?2:1
    const rigid=j===1?i<4:j===2?i<2:true
    eq(tangent(g,t,sig),[h,rigid?0:h])
    if (!rigid || j===3 && i>=8) rest.push(rows[i])
    if (!rigid) continue
    if (j===1) {
      const v=read('clean.164.'+i+'.'+(1+i%2))
      eq(v.slice(0,4),[i,k,y,t])
      verify(v,g)
      continue
    }
    if (j===2 && i===1) {
      twin(m,y,rows[0][2])
      continue
    }
    const f0=j===2?'fixed.6750.2.0':'fixed.1490.3.'+i
    const b0=j===2?'sixform.0.json':'form.'+i+'.json'
    const r=read(f0)
    eq(r.slice(0,5),[j,i,k,y,t])
    const f=big(r[5]), w=r[6], A=big(r[8])
    eq(f.length,j===2?17:i<8?5:4)
    if (i>=8) eq(f,[1n,-1n,-1n,25n])
    const [a,J,B,d,U]=read(b0)
    const P=big(J), H=big(B)
    eq(A.length,y.length)
    frobenius(f)
    const z=local(f,3,BigInt(a))
    eq(z.value(big(d)),2)
    compare(g,w,A.map(z.mat),z.mat(P),z.mat(H))
    exact(f,A,t,P,H,big(d),i>=8)
    if (i<8) {
      const R=local(f,5,j===2?1n:24n)
      quotient(A.map(R.mat),U)
    } else {
      eq(U,[])
    }
    fields.push(f.length-1)
  }
}
eq(fields,[16,4,4,4,4,4,4,4,4,3,3])
eq(rest,read('remaining.json'))
eq(rest.length,8)
eq(new Set(rest.map(r=>r[1])).size,4)
console.log('Node OK. Verified 22 tangents and 14 exclusions.')
