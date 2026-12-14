// Direct group-word derivatives, with no sheet compression.
'use strict'
const fs=require('node:fs')
const assert=require('node:assert/strict')
const crypto=require('node:crypto')
const eq=assert.strictEqual
const read=f=>fs.readFileSync(f,'utf8')
process.chdir(__dirname)
const raw=read('unknown_census_11383.json')
eq(crypto.createHash('sha256').update(raw).digest('hex'),
  'a4e0686aef3a9025e751910a2d3b90f96e220933804d5470080abdc86650b589')
const alpha='0123456789abcdefghijklmnopqrstuvwxyz'+
            'ABCDEFGHIJKLMNOPQRSTUVWXYZ'
let q=11
const mod=x=>((x%q)+q)%q
const inverse=[]
function field(p) {
  q=p
  for (let i=2;i*i<=q;i++) assert(q%i)
  inverse[1]=1
  for (let i=2;i<q;i++) {
    inverse[i]=q-Math.floor(q/i)*inverse[q%i]%q
    eq(i*inverse[i]%q,1)
  }
}

function readPD(pd) {
  const n=pd.length
  const p=pd.map(s=>Array.from(s,x=>alpha.indexOf(x)))
  const next=x=>x%(2*n)+1
  const first=p[0][0]
  const under=new Map(),src=new Set(),dst=new Set()
  for (let [a,b,c,d] of p) {
    eq(next(a),c)
    const s=next(b)===d ? -1:1
    if (s===1) [b,d]=[d,b]
    eq(next(b),d)
    src.add(a)
    src.add(b)
    dst.add(c)
    dst.add(d)
    under.set(a,[b,s])
  }
  eq(src.size,2*n)
  eq(dst.size,2*n)
  eq(under.size,n)
  const arc=new Map()
  let k=0
  for (let x=first,j=0;j<2*n;j++,x=next(x)) {
    if (under.has(x)) k++
    arc.set(x,k%n)
  }
  const list=[]
  for (const x of arc.keys()) if (under.has(x)) {
    const [b,s]=under.get(x)
    list.push([arc.get(b),s])
  }
  return list
}

function integral(a) {
  const m=a.map(row=>row.map(BigInt))
  let prod=1n
  for (let i=0;i<m.length;i++) {
    for (let j=i+1;j<m.length;j++) while (m[j][i]) {
      const r=m[i][i]/m[j][i]
      const u=m[i].map((v,k)=>v-r*m[j][k])
      m[i]=m[j]
      m[j]=u
      prod=-prod
    }
    prod*=m[i][i]
  }
  return prod
}

function alexander(a) {
  const n=a.length
  let shifts=Array.from({length:n-4},(_,i)=>i)
  let sign
  for (let t=1;t<=n;t++) {
    const m=[]
    for (let j=0;j<n-1;j++) {
      const [h,s]=a[j]
      const x=s>0?j:j+1,y=s>0?j+1:j
      const v=Array(n).fill(0)
      v[x]+=t
      v[y]--
      v[h]+=1-t
      m.push(v.slice(0,-1))
    }
    const d=integral(m)
    if (t===1) sign=d
    eq(sign*sign,1n)
    const f=BigInt(t*t-t+1)**2n
    shifts=shifts.filter(j=>d===sign*f*BigInt(t)**BigInt(j))
  }
  eq(shifts.length,1)
}

function echelon(rows) {
  const r=[]
  for (const row of rows) {
    let v=row.map(mod)
    for (const [j,u] of r) {
      if (v[j]) v=v.map((a,i)=>mod(a-v[j]*u[i]))
    }
    const j=v.findIndex(x=>x)
    if (j<0) continue
    const b=inverse[v[j]]
    v=v.map(x=>x*b%q)
    for (const [,u] of r) {
      const h=u[j]
      for (let i=0;i<u.length;i++) u[i]=mod(u[i]-h*v[i])
    }
    r.push([j,v])
    r.sort((a,b)=>a[0]-b[0])
  }
  return r.map(p=>p[1])
}

function equations(a) {
  const n=a.length,rows=[]
  for (let i=0;i<n;i++) {
    const [h,s]=a[i]
    const j=(i+1)%n
    const x=s>0?i:j,y=s>0?j:i
    const u=Array(2*n).fill(0),v=u.slice()
    // y-h = T(x-h) with T(a,b)=(b,b-a).
    u[2*y]++
    u[2*h]--
    u[2*x+1]--
    u[2*h+1]++
    v[2*y+1]++
    v[2*h+1]--
    v[2*x+1]--
    v[2*x]++
    v[2*h+1]++
    v[2*h]--
    rows.push(u.slice(2),v.slice(2))
  }
  return rows
}

function plane(c,rows) {
  field(11)
  const u=[],v=[]
  for (let i=0;i<c.length;i+=3) {
    const x=c[i],y=c[i+1],z=c[i+2]
    eq(mod(y-x),z)
    u.push(x,y)
    v.push(y,z)
  }
  eq(u[0]+u[1],0)
  const plane=echelon([u.slice(2),v.slice(2)])
  eq(plane.length,2)
  for (const w of plane) for (const a of rows)
    eq(mod(a.reduce((s,t,i)=>s+t*w[i],0)),0)
  return JSON.stringify(plane)
}

function irreducible(f,g) {
  assert([3,5,7].includes(g.length))
  eq(g[0],1)
  assert.deepStrictEqual(g,g.slice().reverse())
  // g(X)=X^k h(X+1/X), where h has degree at most three.
  function h(x) {
    const k=(g.length-1)/2
    let y=g[k],a=2,b=mod(x)
    for (let j=1;j<=k;j++) {
      y=mod(y+g[k+j]*b)
      const t=mod(x*b-a)
      a=b
      b=t
    }
    return y
  }
  if (g.length>3) for (let x=0;x<q;x++) assert(h(x))
  const n=h(2)*h(-2)%q
  for (let x=0;x<q;x++) assert(x*x%q!==n)
  // An irreducible that divides f but not its derivative is simple.
  function rem(a) {
    const u=a.slice()
    while (u.length>=g.length) {
      const t=u.at(-1),j=u.length-g.length
      for (let i=0;i<g.length;i++) u[j+i]=mod(u[j+i]-t*g[i])
      u.pop()
    }
    return u.some(x=>x)
  }
  eq(rem(f),false)
  eq(rem(f.map((x,i)=>mod(x*i)).slice(1)),true)
}

function det(m) {
  let a=1
  for (let i=0;i<m.length;i++) {
    let j=i
    while (j<m.length && !m[j][i]) j++
    if (j===m.length) return 0
    const row=m[j]
    if (j!==i) {
      m[j]=m[i]
      m[i]=row
      a=-a
    }
    a=mod(a*row[i])
    const u=inverse[row[i]]
    for (j=i+1;j<m.length;j++) {
      const v=m[j]
      if (!v[i]) continue
      const t=v[i]*u%q
      for (let k=i+1;k<m.length;k++) {
        if (row[k]) v[k]=(v[k]+(q-t)*row[k])%q
      }
    }
  }
  return a
}

function fox(a,c,w,z) {
  const n=a.length,size=6*(n-1)
  const m=Array.from({length:size},()=>new Int32Array(size))
  const r=[1]
  for (let i=1;i<=11;i++) r.push(r[i-1]*w%q)
  eq(r[11],1)
  let corr=1
  for (let i=0;i<n-1;i++) {
    const [h,s]=a[i]
    const word=[[h,s],[i,1],[h,-s],[i+1,-1]]
    for (let j=0;j<6;j++) {
      const row=m[6*i+j]
      let b=j,v=1
      for (let [k,e] of word) {
        // The prefix acts by a monomial matrix on this row.
        if (e<0) b=(b+5)%6
        const x=c[3*k+b%3]
        let y=r[b<3?x:11-x]
        if (b===5) y=y*z%q
        if (e<0) v=v*inverse[y]%q
        if (k<n-1) row[6*k+b]=mod(row[6*k+b]+e*v)
        if (e>0) {
          v=v*y%q
          b=(b+1)%6
        }
      }
      eq(b,j)
      eq(v,1)
    }
    if (s<0) corr=mod(-z*corr)
  }
  return mod(det(m)*corr)
}

function verify(a,rows) {
  field(11)
  const rel=equations(a)
  const h=2*(a.length-1)-echelon(rel).length
  assert(h===2 || h===4)
  eq(rows.length,(11**h-1)/120)
  const found=new Set()
  for (const [p,w,c,f,g] of rows) {
    eq(c.length,3*a.length)
    eq(f.length,a.length)
    assert(c.every(x=>Number.isInteger(x) && x>=0 && x<11))
    found.add(plane(c,rel))
    assert(p===199 || p===331)
    field(p)
    assert(w>1 && w<q)
    assert(f.concat(g).every(x=>x>=0 && x<q))
    irreducible(f,g)
    let scale
    for (let z=1;z<=a.length;z++) {
      const x=fox(a,c,w,z)
      const y=f.reduceRight((r,v)=>(r*z+v)%q,0)
      if (!scale && y) {
        scale=x*inverse[y]%q
        assert(scale)
      }
      eq(x,y*(scale||1)%q)
    }
    assert(scale)
  }
  eq(found.size,rows.length)
}

const files=read('witnesses.jsonl').trim().split(/\r?\n/)
const tests=new Map(files.map(s=>JSON.parse(s)))
eq(tests.size,12)
let total=0
for (const row of JSON.parse(raw).rows) {
  const k=row[0]
  if (!tests.has(k)) continue
  const a=readPD(row.at(-1))
  alexander(a)
  const records=tests.get(k)
  verify(a,records)
  total+=records.length
  tests.delete(k)
  console.log('PASS Node',k,records.length)
}
eq(tests.size,0)
eq(total,375)
