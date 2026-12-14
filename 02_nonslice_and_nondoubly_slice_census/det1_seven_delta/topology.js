'use strict'
const assert = require('node:assert/strict')
const fs = require('node:fs')
const read = name => JSON.parse(fs.readFileSync(name + '.json'))
const range = n => Array.from({length:n}, (_,i)=>i)
const mod = (x,p) => ((x % p) + p) % p
const key = x => x.join(',')
const prime = n => {
  for (let d=2; d*d<=n; d++) if (n%d===0) return false
  return n>1
}
function power(a,b,p) {
  let s=1
  while (b>0) {
    if (b%2) s=s*a%p
    a=a*a%p
    b=Math.floor(b/2)
  }
  return s
}

function arcs(pd) {
  const n=pd.length, l=2*n
  const starts = new Map(pd.map((v,i)=>[v[2],i]))
  assert.equal(starts.size,n)
  function arc(x) {
    while (!starts.has(x)) x=x===1 ? l : x-1
    return starts.get(x)
  }
  return pd.map(([a,b,c,d])=>{
    assert(c===a%l+1 && arc(b)===arc(d))
    assert(b===d%l+1 || d===b%l+1)
    return b===d%l+1 ? [arc(c),arc(d),arc(a)] :
      [arc(a),arc(b),arc(c)]
  })
}

// Normalized linear system on all sheets, including the last arc.
function characters(rel,m,q,order) {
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
  assert.equal(free.length,2)
  const spin=x=>x.map((_,i)=>x[i%m===m-1 ? i+1-m : i+1])
  const lines=[], all=new Set()
  function vec(a,b) {
    const [j,k]=free
    const v=Array(n).fill(0)
    v[j]=a
    v[k]=b
    pivot.forEach((s,u)=>{
      v[s]=mod(-a*R[u][j]-b*R[u][k],q)
    })
    return v
  }
  for (let i=0;i<=q;i++) {
    const x=i===q ? vec(0,1) : vec(1,i)
    const l=new Set()
    for (let a=1;a<q;a++) {
      const s=key(x.map(v=>v*a%q))
      l.add(s)
      all.add(s)
    }
    if (l.has(key(spin(x)))) lines.push(l)
  }
  assert.equal(all.size,q*q-1)
  if (order===q*q) {
    assert.equal(lines.length,2)
    return lines
  }
  assert.equal(order,q**4)
  assert.equal(lines.length,0)
  return [all]
}

function gauss(mat,p) {
  let det=1
  const n=mat.length
  for (let i=0;i<n;i++) {
    let k=i
    while (k<n && mat[k][i]===0) k++
    if (k===n) return 0
    const row=mat[k]
    if (k!==i) {
      mat[k]=mat[i]
      mat[i]=row
      det=-det
    }
    det=det*row[i]%p
    const z=power(row[i],p-2,p)
    for (let j=i+1;j<n;j++) {
      const r=mat[j]
      if (!r[i]) continue
      const a=(p-r[i])*z%p
      for (let h=i+1;h<n;h++)
        if (row[h]) r[h]=(r[h]+a*row[h])%p
    }
  }
  return mod(det,p)
}

function value(poly,x,p) {
  let h=0
  for (let j=poly.length-1;j>=0;j--)
    h=mod(h*x+poly[j],p)
  return h
}

// Independent exact identity test.  Evaluate in prime fields that
// split Phi_q.  The product of primes exceeds the coefficient bound.
function checkFox(rel,record) {
  const {m,p:q,poly,x,shift}=record
  const l=rel.length-1, n=l*m
  assert(poly.length+shift+1<=l)
  const terms=[]
  for (let u=0;u<l;u++) {
    const [i,j,k]=rel[u]
    for (let a=0;a<m;a++) {
      const b=(a+1)%m
      const tmp=[[i*m+a,-1,0,0],[j*m+a,1,0,0],
        [j*m+b,-1,x[i*m+a],+(b===0)],
        [k*m+b,1,x[j*m+a],+(b===0)]]
      terms.push(tmp.filter(v=>v[0]<n))
    }
  }
  const max=Math.max(...poly.flat().map(Math.abs))
  const bound=(4n**BigInt(n))+4n*BigInt(max)
  let crt=1n, p=(2**24)-(2**24)%q+1
  while (crt<=bound) {
    do { p-=q } while (!prime(p))
    assert(p>2**22 && p<2**25)
    crt*=BigInt(p)
    let w=1, base=2
    while (w===1) w=power(base++,(p-1)/q,p)
    assert.equal(power(w,q,p),1)
    let z=1
    for (let u=1;u<q;u++) {
      z=z*w%p
      const f=poly.map(v=>value(v,z,p))
      const zs=range(q).map(i=>power(z,i,p))
      for (let t=0;t<=l;t++) {
        const mat=terms.map(row=>{
          const r=new Float64Array(n)
          for (const [j,s,a,b] of row)
            r[j]=mod(r[j]+s*zs[a]*(b?t:1),p)
          return r
        })
        const a=power(t,shift,p)*value(f,t,p)%p
        assert.equal(gauss(mat,p),a*((t-1)**2)%p)
      }
    }
  }
}

function coverOrder(rel,m) {
  // Integer presentation from all nontrivial sheets.  Eliminate
  // the last sheet by sum=0, and the normalized meridian by zero.
  const n=(rel.length-1)*(m-1), mat=[]
  for (const [i,j,k] of rel.slice(0,-1)) {
    for (let s=0;s<m-1;s++) {
      const r=Array(n).fill(0n)
      function term(a,b,v) {
        if (a===rel.length-1) return
        if (b===m-1) {
          for (let z=0;z<m-1;z++) term(a,z,-v)
        } else r[a*(m-1)+b]+=v
      }
      term(i,s,1n)
      term(j,s,-1n)
      term(j,s+1,1n)
      term(k,s+1,-1n)
      mat.push(r)
    }
  }
  let d=1n
  for (let i=0;i<n;i++) {
    let j=i
    while (j<n && mat[j][i]===0n) j++
    assert(j<n)
    const r=mat[j]
    mat[j]=mat[i]
    mat[i]=r
    for (let h=i+1;h<n;h++) {
      const a=mat[h]
      for (let b=i+1;b<n;b++) {
        const t=a[b]*r[i]-a[i]*r[b]
        assert(t%d===0n)
        a[b]=t/d
      }
    }
    d=r[i]
  }
  return d<0n ? -d : d
}

function norm(f,g) {
  const p=f[0].length+1
  const zero=()=>Array(p).fill(0n)
  const lift=a=>{
    assert(a.length===p-1 && a.every(Number.isSafeInteger))
    return a.map(BigInt).concat([0n])
  }
  function acc(y,u,v,conj=false) {
    for (let i=0;i<p;i++)
      for (let j=0;j<p;j++) {
        const k=(i+(conj?p-j:j))%p
        y[k]+=u[i]*v[j]
      }
    return y
  }
  const F=f.map(lift)
  let Y
  if (g!==null) {
    const G=g.map(lift)
    assert.equal(2*G.length-1,F.length)
    Y=F.map(zero)
    G.forEach((a,i)=>G.forEach((b,j)=>{
      acc(Y[i+G.length-1-j],a,b,true)
    }))
  } else {
    Y=F.slice().reverse().map(a=>[a[0],...a.slice(1).reverse()])
    quartic(f)
  }
  for (const v of [Y[0],Y.at(-1),F[0],F.at(-1)])
    assert(v.some(x=>x!==v[0]))
  F.forEach((v,i)=>{
    const a=acc(zero(),Y[0],v), b=acc(zero(),F[0],Y[i])
    assert(a.every((x,j)=>x-b[j]===a[0]-b[0]))
  })
}

function quartic(f) {
  const p=1303, z=25
  assert(prime(p) && power(z,31,p)===1 && f[0].length===30)
  const c=f.map(r=>value(r,z,p))
  assert.equal(c.length,5)
  assert(c[4]!==0)
  // The quotient is a field iff x^(p^4) = x and the fixed
  // subspace of Frobenius has dimension 1 (squarefree case).
  function prod(a,b) {
    const y=Array(7).fill(0)
    a.forEach((u,i)=>b.forEach((v,j)=>y[i+j]+=u*v))
    for (let k=6;k>=4;k--) {
      const t=mod(y[k],p)*power(c[4],p-2,p)%p
      c.forEach((v,j)=>y[k-4+j]-=v*t)
    }
    return y.slice(0,4).map(x=>mod(x,p))
  }
  const x=[0,1,0,0]
  let a=x
  for (let i=1;i<p;i++) a=prod(a,x)
  const b=prod(a,a)
  const cols=[a,b,prod(a,b)]
  const matrix=cols.map((v,j)=>v.map((t,i)=>mod(t-+(j+1===i),p)))
  assert(range(4).some(k=>gauss(matrix.map(
    row=>row.filter((_,i)=>i!==k)),p)!==0))
  let tmp=x
  for (let i=0;i<4;i++)
    tmp=range(4).map(j=>mod((j?0:tmp[0])+
      cols.reduce((s,v,h)=>s+v[j]*tmp[h+1],0),p))
  assert.deepEqual(tmp,x)
}

function verify() {
  const rec=read('norms'), seven=read('seven')
  let count=0, norms=0, pass=0, total=0
  assert.equal(Object.keys(seven).length,7)
  for (const [k,v] of Object.entries(seven)) {
    const rel=arcs(v.pd)
    assert.equal(coverOrder(rel,2),1n)
    const size=coverOrder(rel,3)
    const tests=size===16n ? [[3,2],[4,5]] :
      [[3,({625:5,169:13,961:31})[String(size)]]]
    for (const [m,q] of tests) {
      assert(prime(q))
      const order=Number(coverOrder(rel,m))
      const groups=characters(rel,m,q,order)
      const ids=new Map()
      const bad=new Set()
      total+=groups.length
      for (const r of rec.filter(r=>r.k===k && r.m===m)) {
        assert.equal(r.p,q)
        assert.equal(r.order,order)
        assert(r.x.every(x=>Number.isInteger(x) && x>=0 && x<q))
        const i=groups.findIndex(g=>g.has(key(r.x)))
        assert(i>=0)
        if (!ids.has(i)) ids.set(i,r.group)
        assert.equal(ids.get(i),r.group)
        const orbit=new Set()
        for (let j=0;j<m;j++)
          for (let a=1;a<q;a++)
            orbit.add(key(r.x.map((_,h)=>a*r.x[
              h-h%m+(h+j)%m]%q)))
        assert.equal(orbit.size,r.count)
        for (const t of orbit) assert(groups[i].delete(t))
        checkFox(rel,r)
        norm(r.poly,r.factor)
        if (!r.factor) bad.add(i)
        else norms+=orbit.size
        count+=orbit.size
      }
      assert(groups.every(g=>g.size===0))
      assert(new Set(ids.values()).size===groups.length)
      assert(bad.size<groups.length)
      pass+=groups.length-bad.size
    }
  }
  assert.deepEqual([rec.length,count,norms,total,pass],
                   [18,152,122,17,16])
  console.log('Verified cover characters',count,'norms',norms,
              'passing groups',pass,'of',total)
}
module.exports=verify
if (require.main===module) verify()
