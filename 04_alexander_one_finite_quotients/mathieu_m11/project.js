'use strict'
const assert=require('node:assert/strict')
const eq=assert.deepStrictEqual
const N=n=>Array.from({length:n},(_,i)=>i)
const digits=N(9)
const m3=x=>(x%3+3)%3||0
const vec=(a,b)=>m3(a)+3*m3(b)
const i=x=>Math.floor(x/3)
const P=digits.map(x=>digits.map(y=>vec(x+y,i(x)+i(y))))
const M=digits.map(x=>digits.map(y=>
  vec(x*y-i(x)*i(y),x*i(y)+i(x)*y)))
const plus=(x,y)=>P[x][y]
const mul=(x,y)=>M[x][y]
const neg=x=>M[2][x]
const conj=x=>vec(x,-i(x))
const inv=x=>M[x].indexOf(1)
const ratio=(x,y)=>y?mul(x,inv(y)):9
const matrix=[1,0,0,1]
const scale=(h,a)=>a.map(v=>mul(h,v))
const det=([a,b,c,d])=>plus(mul(a,d),neg(mul(b,c)))
function geometry([a,b,c,d],s) {
  const x=digits.map(k=>s?conj(k):k)
  return x.map(k=>ratio(plus(mul(a,k),b),plus(mul(c,k),d)))
    .concat(ratio(a,c))
}
function product(a,b,s=0) {
  if (s) b=b.map(conj)
  return N(4).map(k=>plus(mul(a[k&2],b[k&1]),
                           mul(a[(k&2)+1],b[(k&1)+2])))
}
function inverse([a,b,c,d],s=0) {
  let r=scale(inv(det([a,b,c,d])),[d,neg(b),neg(c),a])
  return s?r.map(conj):r
}
function cmp(a,b) {
  for (let i=0;i<a.length;i++) if (a[i]!==b[i]) return a[i]-b[i]
  return 0
}
const key=a=>a.join('')
const all=[]
for (let c=0;c<9**4;c++) {
  const g=N(4).map(k=>Math.floor(c/9**k)%9)
  const h=det(g)
  if (!h || g.find(Boolean)!==1) continue
  for (const s of [0,1]) {
    let cls=2*s+Number(!digits.some(x=>mul(x,x)===h))
    all.push([geometry(g,s),cls,g])
  }
}
eq(all.length,1440)
all.sort((a,b)=>cmp(a[0],b[0]))
eq(new Set(all.map(a=>key(a[0]))).size,1440)

function build(j) {
  const t=all.filter(x=>x[1]===0||x[1]===j)
  const G=t.map(x=>x[0])
  const ids=new Map(G.map((w,i)=>[key(w),i]))
  const S=t.map(([x,c])=>Number(!!c))
  const sig=Number(j>1)
  const odd=j===2?1:4
  const T=t.map(([x,c,g])=>{
    const d=c?odd:1
    const choices=digits.slice(1).map(r=>scale(r,g))
      .filter(a=>det(a)===d).sort(cmp)
    eq(choices.length,2)
    return choices[0]
  })
  eq(G.length,720)
  const m=G.map(g=>Uint16Array.from(G,h=>{
    const k=ids.get(key(h.map(x=>g[x])))
    assert(k!==undefined)
    return k
  }))
  const iv=m.map(x=>x.indexOf(0))
  const project=a=>ids.get(key(geometry(a,sig)))
  const central=(t,v)=>{
    // Work backwards. The section need only fix the first lift.
    let g=T[v[0]], l=matrix, e=0, w=0
    const lift=[]
    for (let k=t.length-1;k>=0;k--) {
      const s=t[k], h=T[v[Math.abs(s)-1]]
      const a=s>0?h:inverse(h,sig)
      g=product(inverse(a,sig),product(g,a,sig),sig)
      lift[k]=g
      eq(project(g),v[k])
    }
    eq(g,T[v[0]])
    for (const s of t.slice().reverse()) {
      const h=lift[Math.abs(s)-1]
      l=product(l,s>0?h:inverse(h,sig),e)
      e^=sig
      w+=Math.sign(s)
    }
    const u=w>0?inverse(g,sig):g
    for (let k=0;k<Math.abs(w);k++) {
      l=product(l,u,e)
      e^=sig
    }
    eq(e,0)
    if (cmp(l,matrix)===0) return true
    eq(l,matrix.map(neg))
    return false
  }
  return {G,S,T,m,iv,sig,ids,j,central}
}

function longitude(m,iv,t,v) {
  const n=t.length
  eq(v.length,n)
  let u=0,w=0
  for (let i=0;i<n;i++) {
    const a=v[Math.abs(t[i])-1]
    const h=t[i]>0?a:iv[a]
    eq(m[h][v[i]],m[v[(i+1)%n]][h])
    u=m[h][u]
    w+=Math.sign(t[i])
  }
  for (let i=0;i<Math.abs(w);i++) u=m[u][w<0?v[0]:iv[v[0]]]
  return u
}

module.exports={build,longitude,geometry,product,inverse,cmp,key,
  det,inv,plus,mul,neg,conj,P,M,N,m3,scale,vec}
