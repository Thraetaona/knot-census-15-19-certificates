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

function primitive(w,q,p) {
  return w>1 && w<p && power(w,q,p)===1 &&
    (q!==25 || power(w,5,p)!==1)
}

// A(t) = A(h) + (t-h)UV.  Augment by U on the right and -V
// on the bottom.  The bottom-right Schur complement is VA^-1 U.
// This evaluates every t without sharing the reduced Python pencil.
function schur(terms,n,l,z,h,p) {
  const size=n+l
  const a=range(size).map(()=>new Float64Array(size))
  for (let i=0; i<n; i++) {
    const v=terms[i]
    const row=a[i]
    if (v.g>=0) row[n+v.g]=1
    for (const [j,s,k,r] of v.edges) {
      const x=z[k]*s
      row[j]=mod(row[j]+x*(r?h:1),p)
      if (r) a[n+v.g][j]=mod(a[n+v.g][j]-x,p)
    }
  }
  let det=1
  const live=new Int32Array(size)
  for (let j=0; j<n; j++) {
    let k=j
    while (k<n && a[k][j]===0) k++
    assert(k<n)
    const row=a[k]
    if (k!==j) {
      a[k]=a[j]
      a[j]=row
      det=-det
    }
    let used=0
    for (let c=j+1; c<size; c++) {
      if (row[c]) live[used++]=c
    }
    const inv=power(row[j],p-2,p)
    det=det*row[j]%p
    for (let i=j+1; i<size; i++) {
      const r=a[i]
      if (!r[j]) continue
      const u=(p-r[j])*inv%p
      for (let t=0; t<used; t++) {
        const c=live[t]
        r[c]=(r[c]+u*row[c])%p
      }
    }
  }
  return [mod(det,p),a.slice(n).map(v=>v.subarray(n))]
}

function fox(rel,r) {
  const {m,p:q,poly,x,shift}=r
  const l=rel.length-1,n=l*m
  assert(Number.isInteger(shift) && shift>=0)
  assert(shift+poly.length+1<=l)
  const terms=[]
  for (let u=0;u<l;u++) {
    const [i,j,k]=rel[u]
    for (let s=0;s<m;s++) {
      const t=(s+1)%m
      const list=[[i*m+s,-1,0,false],[j*m+s,1,0,false],
        [j*m+t,-1,x[i*m+s],t===0],
        [k*m+t,1,x[j*m+s],t===0]]
      const edges=list.filter(a=>a[0]<n)
      terms.push({edges,g:t===0?u:-1})
    }
  }
  const high=Math.max(...poly.flat().map(Math.abs))
  const bound=4n**BigInt(n)+4n*BigInt(high)
  let crt=1n, p=2**25-(2**25)%q+1
  let evals=0
  while (crt<=bound) {
    do {p-=q} while (!prime(p))
    assert(2**23<p && p<2**25)
    let base=2,w
    do {w=power(base++,(p-1)/q,p)} while (!primitive(w,q,p))
    let u=1
    let success=true
    for (let b=1;b<q;b++) {
      u=u*w%p
      if (q===25 && b%5===0) continue
      const f=poly.map(v=>value(v,u,p))
      if (!f.some(Boolean)) {
        success=false
        break
      }
      let h=2
      while (!value(f,h,p)) h++
      assert(h<=f.length+1)
      const z=new Float64Array(q)
      z[0]=1
      for (let j=1;j<q;j++) z[j]=z[j-1]*u%p
      const [d,M]=schur(terms,n,l,z,h,p)
      for (let t=0;t<=l;t++) {
        const beta=mod(t-h,p)
        const mat=M.map((v,i)=>{
          const row=new Float64Array(l)
          for (let j=0;j<l;j++) {
            row[j]=(beta*v[j]+(i===j?1:0))%p
          }
          return row
        })
        const expected=power(t,shift,p)*value(f,t,p)%p
        assert.equal(d*gauss(mat,p)%p,expected*((t-1)**2)%p)
      }
      evals++
    }
    if (success) crt*=BigInt(p)
  }
  return evals
}

module.exports={fox,arcs,primitive,coverOrder,gauss,mod,range,
                power,prime,value,key,read}
