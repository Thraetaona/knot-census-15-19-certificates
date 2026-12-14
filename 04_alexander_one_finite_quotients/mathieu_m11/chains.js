'use strict'
const assert=require('node:assert/strict')
const eq=assert.deepStrictEqual
const N=n=>Array.from({length:n},(_,i)=>i)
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

// Choose last representatives in each right coset.
function orbit(m,H) {
  const q=m.length
  const S=N(q).reverse(), rep=[]
  const last=Array(q), next=Array(q)
  for (const x of S) if (last[x]===undefined) {
    H.forEach((g,j)=>{
      const z=m[g][x]
      eq(last[z],undefined)
      next[z]=rep.length
      last[z]=j
    })
    rep.push(x)
  }
  eq(H.length*rep.length,q)
  return {last,next,rep}
}

function table(m,H) {
  eq(H[0],0)
  eq(new Set(H).size,H.length)
  const h=H.map(a=>H.map(b=>H.indexOf(m[a][b])))
  assert(Math.min(...h.flat())>=0)
  return h
}

function cocycle(h,f,n) {
  const r=N(h.length)
  for (const a of r) for (const b of r) for (const c of r) {
    const e=f(a,b,c)
    assert(e>=0 && e<n)
    if (!a || !b || !c) eq(e,0)
    for (const d of r) {
      const x=f(b,c,d)-f(h[a][b],c,d)+f(a,h[b][c],d)
      assert((x-f(a,b,h[c][d])+e)%n===0)
    }
  }
}

function expand(h,g,v) {
  const n=h.length,r=N(n)
  const a=r.map(i=>r.map(j=>r.map(()=>0)))
  let l=0
  for (const i of r.slice(1)) for (const j of r.slice(1)) {
    for (const k of g) a[i][j][k]=v[l++]
  }
  eq(l,v.length)
  const stack=g.slice(), seen=new Set([0,...g])
  while (stack.length) {
    const c=stack.pop()
    for (const d of g.slice().reverse()) {
      const z=h[c][d]
      if (seen.has(z)) continue
      seen.add(z)
      stack.push(z)
      for (const i of r) for (const j of r) {
        const s=a[j][c][d]+a[i][h[j][c]][d]
        const t=a[i][j][c]-a[h[i][j]][c][d]
        a[i][j][z]=(s+t+n)%n
      }
    }
  }
  eq(seen.size,n)
  const f=(i,j,k)=>a[i][j][k]
  cocycle(h,f,n)
  return f
}

function detector(m,inv,T,l) {
  const {rep,last,next}=T
  const conjugate=(g,x)=>m[m[g][x]][inv[g]]
  return function(path,t,u,f) {
    const n=t.length, mu=u[0]
    const triple=(a,b,c)=>{
      if (!a || !b || !c) return 0
      let y=0
      for (const r of rep) {
        const s=m[r][a]
        if (!last[s]) continue
        const j=m[rep[next[s]]][b]
        if (last[j]) y+=f(last[s],last[j],last[m[rep[next[j]]][c]])
      }
      return y
    }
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


function sylow(m,inv,traces,tag) {
  const [H,g,raw]=JSON.parse(require('node:fs')
    .readFileSync('cocycles'+tag,'utf8'))
  const l=H.length
  eq(l,({2:16,3:9,5:5})[tag.at(-1)])
  const h=table(m,H)
  const phi=raw.map(a=>expand(h,g,a))
  const D=detector(m,inv,orbit(m,H),l)
  return (k,v,y,i)=>{
    if (i<0) {
      eq(y,0)
      return false
    }
    assert(y>0)
    eq(D(...traces(k),v,phi[i]),y)
    return true
  }
}

module.exports={diagram,table,orbit,cocycle,expand,detector,sylow}
