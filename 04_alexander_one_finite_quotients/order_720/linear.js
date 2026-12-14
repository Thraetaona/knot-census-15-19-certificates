'use strict'
const assert=require('node:assert/strict')
const eq=assert.deepStrictEqual
const {mul,plus,neg,inv,det,product,scale,N}
  =require('./facets/project')
const {field,scale:by,add,lcm}=require('./field')
const {mod,transpose}=require('./infinitesimal')

function rank9(A) {
  A=A.map(r=>r.slice())
  let d=0
  for (let j=A[0].length-1;j>=0;j--) {
    const k=A.findIndex((r,i)=>i>=d && r[j])
    if (k<0) continue
    const a=scale(inv(A[k][j]),A[k])
    A[k]=A[d]
    A[d++]=a
    for (let i=d;i<A.length;i++) {
      const b=scale(neg(A[i][j]),a)
      A[i]=A[i].map((x,s)=>plus(x,b[s]))
    }
  }
  return d
}

function residual(g,k,u,coords) {
  const tr=a=>plus(a[0],a[3])
  const a=g.map(x=>scale(inv(tr(x)),x))
  const X=a[0], Y=a[k], D=det(X)
  const val=([x,y,h])=>mul(plus(mod(x,3),mul(mod(y,3),D)),
                            inv(h%3))
  assert(D>=3)
  eq(val([-4,8,1]),neg(mul(D,D)))
  eq(val(u),tr(product(X,Y)))
  const base=[[1,0,0,1],X,Y,product(X,Y)]
  eq(rank9(base),4)
  for (const [i,r] of coords.entries()) {
    eq(det(a[i]),D)
    eq(transpose(base).map(v=>v.map((x,j)=>mul(x,val(r[j])))
      .reduce(plus)),a[i])
  }
  const pair=[...X,...Y]
  const constraints=w=>{
    const x=w.slice(0,4), y=w.slice(4)
    return [tr(x),det(x),tr(y),det(y),tr(product(x,y))]
  }
  const L=N(8).map(i=>{
    const v=pair.slice()
    v[i]=plus(v[i],1)
    const o=constraints(pair)
    return constraints(v).map((x,j)=>plus(x,neg(o[j])))
  })
  eq(rank9(L),5)
}

function project(p,d,u,coords,order) {
  const m=x=>mod(x,p)
  const inverse=x=>N(p).find(a=>m(x*a)===1)
  const val=([x,y,h])=>m((x+d*y)*inverse(m(h)))
  eq(m(d*d+8*d-4),0)
  const z=val(u)
  let Y
  for (let i=p*p-1;i>=0;i--) {
    const a=i%p, c=Math.floor(i/p)
    const b=m(z+d*c-1+a)
    if (m(a*(1-a)-c*b)===d) {
      Y=[a,b,c,m(1-a)]
      break
    }
  }
  const [a,b,c,e]=Y
  const S=[[1,0,0,1],[0,p-d,1,1],Y,
    [m(-d*c),m(-d*e),m(a+c),m(b+e)]]
  const perm=coords.map(r=>{
    const [x,y,h,k]=transpose(S).map(v=>
      m(v.reduce((q,w,i)=>q+w*val(r[i]),0)))
    eq(m(x*k-y*h),d)
    const P=N(p+1).map(i=>{
      const z=i===p?x:x*i+y, l=i===p?h:h*i+k
      return m(l)?m(z*inverse(m(l))):p
    })
    eq(new Set(P).size,p+1)
    return P
  })
  const prod=(x,y)=>y.map(i=>x[i])
  assert(perm.some(y=>String(prod(perm[0],y))!==
                      String(prod(y,perm[0]))))
  const pool=[N(p+1)], seen=new Set(pool.map(String))
  for (const h of pool) for (const x of perm) {
    const y=prod(x,h)
    if (!seen.has(String(y))) {
      pool.push(y)
      seen.add(String(y))
      assert(pool.length<=order)
    }
  }
  eq(pool.length,order)
}

function verify(row,g) {
  const [i,k,y,t,b,f,u,coords]=row
  eq(f,[-4,8,1])
  eq(coords.length,t.length)
  const vals=coords.flat().concat([u])
  for (const v of vals) {
    assert(v.every(Number.isSafeInteger))
    assert(v[2]>0 && [3,5,11].every(p=>v[2]%p))
  }
  residual(g,b,u,coords)
  project(5,1,u,coords,60)
  project(11,4,u,coords,660)

  // D=r-r^2, so r^4-2r^3-7r^2+8r-4=0.
  const ring=field([-4n,8n,-7n,-2n,1n],1n,0n)
  const {real,one,zero,ident,mm,tr,times,dot,stretch}=ring
  const r=[0n,1n,0n,0n], D=[0n,1n,-1n,0n]
  const sub=(v,w)=>add(v,by(w,-1n))
  let H=1n
  for (const v of vals) H=lcm(H,BigInt(v[2]))
  const dec=v=>{
    const [x,y,q]=v.map(BigInt)
    return by(add(real(x),by(D,y)),H/q)
  }
  const I=ident(one,2)
  const X=[[zero,by(D,-1n)],[one,one]]
  const off=add(dec(u),by(sub(r,one),H))
  const Y=[[by(r,H),off],[zero,by(sub(one,r),H)]]
  const S=[stretch(I,H),stretch(X,H),Y,mm(X,Y)]
  const A=coords.map(v=>N(2).map(i=>N(2).map(j=>
    dot(v.map(dec),S.map(m=>m[i][j])))))
  const m=H*H
  eq(A[0],stretch(X,m))
  eq(A[b],stretch(Y,H))
  const adj=([[x,y],[z,h]])=>[[h,by(y,-1n)],[by(z,-1n),x]]
  const E=by(D,m*m)
  let L=I, q=0, expect=one
  const step=v=>{
    const x=A[Math.abs(v)-1]
    L=mm(L,v<0?adj(x):x)
    if (v<0) expect=times(expect,E)
  }
  for (let i=t.length-1;i>=0;i--) {
    const l=A[i], w=A[(i+1)%t.length], s=t[i]
    const h=A[Math.abs(s)-1]
    eq(tr(l),real(m))
    eq(mm(l,adj(l)),ident(E,2))
    eq(mm(h,s<0?w:l),mm(s<0?l:w,h))
    step(s)
    q+=Math.sign(s)
  }
  for (let h=0;h<Math.abs(q);h++) step(-Math.sign(q))
  eq(L,ident(expect,2))
}

module.exports={verify}
