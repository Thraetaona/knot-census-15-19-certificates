'use strict'
const fs = require('node:fs')
const assert = require('node:assert/strict')
const eq = assert.deepStrictEqual
const read = f=>fs.readFileSync(f,'utf8')
const load = f=>JSON.parse(read(f))
const seq = n=>Array.from({length:n},(_,j)=>j)
const p=19
const m=x=>(x%p+p)%p||0
const inv=x=>seq(p).find(y=>m(x*y)===1)
function perms(xs) {
  if (!xs.length) return [[]]
  return xs.flatMap(x=>perms(xs.filter(y=>y!==x))
    .map(z=>[x,...z]))
}
const S=perms(seq(5))
const A=load('images.json')
const [tag,name,c]=load('eleven/boundary/start.json')[6]
eq(tag,'s5')
eq(name,'19nh_000122860')
const ls=read('eleven/delta.in').split(/\r?\n/)
  .filter(t=>t.startsWith(name+' '))
eq(ls.length,1)
const t=ls[0].trim().split(' ').slice(2).map(Number)
eq([c.length,t.length,A.length],[19,19,19])
const mm=([a,b,c,d],[e,f,g,h])=>
  [a*e+b*g,a*f+b*h,c*e+d*g,c*f+d*h].map(m)
const adj=([a,b,c,d])=>[d,-b,-c,a].map(m)
const E=[1,0,0,1]
const comp=(a,b)=>b.map(x=>a[x])
const actions=A.map(([a,b,c,d])=>seq(p+1).map(j=>{
  const x=j===p?a:m(a*j+b),y=j===p?c:m(c*j+d)
  return y?m(x*inv(y)):p
}))
// Generate the graph by left multiplication as permutations.
const id=seq(5), point=seq(p+1), list=[[id,point]]
const seen=new Map([[String(point),id]])
for (const [s,h] of list) for (const j of seq(t.length)) {
  const g=comp(actions[j],h)
  const label=comp(S[c[j]],s)
  const key=String(g)
  if (!seen.has(key)) {
    seen.set(key,label)
    list.push([label,g])
  } else eq(seen.get(key),label)
}
eq(list.length,60)
eq(new Set(list.map(([g])=>String(g))).size,60)
for (const [g] of list) {
  const n=g.reduce((v,x,i)=>v+g.slice(i+1).filter(y=>y<x)
    .length,0)
  eq(n%2,0)
}
let long=E,w=0
for (let i=t.length-1;i>=0;i--) {
  const g=A[Math.abs(t[i])-1]
  const h=t[i]<0?adj(g):g
  eq(mm(A[i],adj(A[i])),E)
  eq(mm(mm(h,A[i]),adj(h)),A[(i+1)%t.length])
  long=mm(long,h)
  w+=Math.sign(t[i])
}
for (const _ of seq(Math.abs(w)))
  long=mm(w<0?A[0]:adj(A[0]),long)
eq(long,E)

// Cubic forms at the points (0,1), ..., (3,1).
const u=seq(4)
function action(g) {
  const [a,b,c,d]=adj(g)
  return u.map(x=>u.map(i=>{
    const r=a*x+b,s=c*x+d
    return u.reduce((v,j)=>j===i?v:m(v*(r-j*s)*inv(i-j)),1)
  }))
}
const G=A.map(action)
function rank(a) {
  let i=0
  for (let j=0;j<a[0].length;j++) {
    let y=i
    while (y<a.length && !a[y][j]) y++
    if (y===a.length) continue
    const x=a[y]
    a[y]=a[i]
    a[i]=x
    const k=inv(x[j])
    for (let h=i+1;h<a.length;h++) {
      const c=m(a[h][j]*k)
      if (!c) continue
      for (let l=j;l<x.length;l++) a[h][l]=m(a[h][l]-c*x[l])
    }
    i++
  }
  return i
}

// Multiply by t in F19[t]/(t^2+1)^2, columns in ascending powers.
const T=[[0,0,0,18],[1,0,0,0],[0,1,0,17],[0,0,1,0]]
const id4=action(E)
const matrix=n=>seq(n).map(()=>new Uint8Array(n))
function add(a,r,c,x,y,sgn) {
  for(const i of u) for(const j of u) if(x[i][j])
    for(const h of u) for(const k of u) if(y[h][k]) {
      const l=r*16+4*i+h,v=c*16+4*j+k
      a[l][v]=m(a[l][v]+sgn*x[i][j]*y[h][k])
    }
}
const mu=matrix(16)
add(mu,0,0,id4,id4,1)
add(mu,0,0,G[0],T,-1)
eq(rank(mu),16)
const a=matrix(288)
for (const i of seq(18)) {
  const x=t[i]>0?i:i+1,y=2*i+1-x,h=Math.abs(t[i])-1
  if(y) add(a,i,y-1,id4,id4,1)
  if(x) add(a,i,x-1,G[h],T,-1)
  if(h) {
    add(a,i,h-1,id4,id4,-1)
    add(a,i,h-1,G[y],T,1)
  }
}
eq(rank(a),286)
console.log('PASS Node, A5 graph, longitude, quotient rank 286/288')
