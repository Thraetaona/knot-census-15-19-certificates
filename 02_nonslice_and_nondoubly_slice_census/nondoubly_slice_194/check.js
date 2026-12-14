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

function alexander(a,h) {
  const n=a.length
  let shifts=Array.from({length:n-2*(h.length-1)},(_,i)=>i)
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
    const horner=(b,v)=>b*BigInt(t)+BigInt(v)
    const f=h.reduce(horner,0n)*h.reduceRight(horner,0n)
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

function equations(a,x,p) {
  field(p)
  const n=a.length,rows=[]
  for (let i=0;i<n;i++) {
    const [h,s]=a[i]
    const j=(i+1)%n
    const u=s>0?i:j,v=s>0?j:i
    const b=Array(n).fill(0)
    b[v]--
    b[u]+=x
    b[h]+=1-x
    rows.push(b.slice(1))
  }
  eq(echelon(rows).length,n-2)
  return rows
}

function validate(c,rows,x,m,p) {
  field(p)
  const k=m/2
  eq(c.length,rows.length*k)
  assert(c.every(a=>Number.isInteger(a) && a>=0 && a<p))
  const v=[]
  for (let j=0;j<c.length;j+=k) {
    let b=c[j]
    v.push(b)
    for (let i=0;i<k;i++) {
      eq(c[j+i],b)
      b=b*x%p
    }
    eq(mod(-b),c[j])
  }
  eq(v.shift(),0)
  assert(v.some(a=>a))
  for (const row of rows)
    eq(mod(row.reduce((s,r,i)=>s+r*v[i],0)),0)
  return v
}

function rem(a,g) {
  const u=a.slice()
  while (u.length>=g.length) {
    const t=u.at(-1),j=u.length-g.length
    for (let i=0;i<g.length;i++) u[j+i]=mod(u[j+i]-t*g[i])
    u.pop()
  }
  return u.some(x=>x)
}

function noLinearOrQuadratic(h) {
  for (let i=0;i<q;i++) {
    if (!rem(h,[i,1])) return false
    if (h.length>=5) for (let j=0;j<q;j++) {
      if (!rem(h,[i,j,1])) return false
    }
  }
  return true
}

function rational(h) {
  assert(h.length<=5 && h.length>1)
  assert(Math.abs(h.reduce((x,y)=>x+y))===1)
  assert(h.some((v,j)=>v!==h.at(-1-j)))
  if (h.length===2) return
  for (const p of [2,3,5,7,11,13,17,19,23,29,31,37,41,43]) {
    field(p)
    if (mod(h.at(-1)) && noLinearOrQuadratic(h)) return
  }
  assert.fail('No modular irreducibility certificate')
}

function irreducible(f,g) {
  assert([3,5,7,9].includes(g.length))
  eq(g[0],1)
  assert.deepStrictEqual(g,g.slice().reverse())
  const k=(g.length-1)/2
  // g(X)=X^k h(X+1/X), h monic of degree k.
  const h=[g[k]]
  const seq=[[2],[0,1]]
  for (let j=1;j<=k;j++) {
    if (j>1) {
      const r=[0,...seq[j-1]]
      seq[j-2].forEach((x,i)=>r[i]=mod(r[i]-x))
      seq.push(r)
    }
    h.push(0)
    seq[j].forEach((x,i)=>h[i]=mod(h[i]+g[k+j]*x))
  }
  eq(h.at(-1),1)
  if (k>=2) assert(noLinearOrQuadratic(h))
  const value=x=>h.reduceRight((s,v)=>mod(s*x+v),0)
  const n=value(2)*value(-2)%q
  for (let x=0;x<q;x++) assert(x*x%q!==n)
  eq(rem(f,g),false)
  eq(rem(f.map((x,i)=>mod(x*i)).slice(1),g),true)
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

function fox(a,c,w,z,p,D) {
  const n=a.length,size=D*(n-1),d=D/2
  const m=Array.from({length:size},()=>new Int32Array(size))
  const r=[1]
  for (let i=1;i<=p;i++) r.push(r[i-1]*w%q)
  eq(r[p],1)
  let corr=1
  for (let i=0;i<n-1;i++) {
    const [h,s]=a[i]
    const word=[[h,s],[i,1],[h,-s],[i+1,-1]]
    for (let j=0;j<D;j++) {
      const row=m[D*i+j]
      let b=j,v=1
      for (let [k,e] of word) {
        // The prefix acts by a monomial matrix on this row.
        if (e<0) b=(b+D-1)%D
        const x=c[d*k+b%d]
        let y=r[b<d?x:p-x]
        if (b===D-1) y=y*z%q
        if (e<0) v=v*inverse[y]%q
        if (k<n-1) row[D*k+b]=mod(row[D*k+b]+e*v)
        if (e>0) {
          v=v*y%q
          b=(b+1)%D
        }
      }
      eq(b,j)
      eq(v,1)
    }
    if (s<0) corr=mod(-z*corr)
  }
  return mod(det(m)*corr)
}

function check(a,c,f,p,D,r,w) {
  field(r)
  eq(f.length,a.length)
  assert(r>a.length && w>1 && w<q)
  assert(f.every(x=>x>=0 && x<q))
  let scale
  for (let z=1;z<=a.length;z++) {
    const x=fox(a,c,w,z,p,D)
    const y=f.reduceRight((b,v)=>(b*z+v)%q,0)
    if (!scale && y) {
      scale=x*inverse[y]%q
      assert(scale)
    }
    eq(x,y*(scale||1)%q)
  }
  assert(scale || !f.some(x=>x))
}

function verify(a,packet) {
  const [h,m,p,x,r,w,c,f,g,other]=packet
  rational(h)
  alexander(a,h)
  eq((r-1)%p,0)
  eq(m%2,0)
  assert(m>2 && x>1 && x<p)
  const rel=equations(a,x,p)
  eq(h.reduceRight((t,v)=>mod(t*x+v),0),0)
  assert(mod(h[0]*h.at(-1)))
  const y=inverse[x]
  const rev=equations(a,y,p)
  validate(c,rel,x,m,p)
  check(a,c,f,p,m,r,w)
  assert(g.every(x=>x>=0 && x<q))
  irreducible(f,g)
  const u=f.slice()
  while (!u[0]) u.shift()
  while (!u.at(-1)) u.pop()
  assert.deepStrictEqual(u,u.slice().reverse())
  const seen=new Set()
  let zeros=0
  for (const [b,l,e] of other) {
    const v=validate(b,rev,y,m,p)
    let t=v.find(x=>x)
    for (let j=0;j<m;j++) {
      assert(!seen.has(t))
      seen.add(t)
      t=t*y%p
    }
    check(a,b,l,p,m,r,w)
    if (e===-1) {
      assert(!l.some(x=>x))
      zeros++
    } else {
      eq(e,0)
      assert(rem(l,g))
    }
  }
  eq(seen.size,p-1)
  return zeros
}

const files=read('witnesses.jsonl').trim().split(/\r?\n/)
const tests=new Map(files.map(s=>JSON.parse(s)))
eq(tests.size,194)
const atlas=new Set(JSON.parse(read('atlas.json')).map(r=>r.name))
let total=0,zeros=0,hubs=0
for (const row of JSON.parse(raw).rows) {
  const k=row[0]
  if (!tests.has(k)) continue
  const a=readPD(row.at(-1))
  const records=tests.get(k)
  zeros+=verify(a,records)
  total+=records.at(-1).length
  if (atlas.has(k)) hubs++
  tests.delete(k)
}
eq(tests.size,0)
eq(total,247)
eq(zeros,4)
eq(hubs,136)
console.log('PASS Node, 194 knots, 247 opposite orbits, 4 zeros')
