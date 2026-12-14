'use strict'
const fs=require('node:fs')
const assert=require('node:assert/strict')
const eq=assert.deepStrictEqual
const read=f=>fs.readFileSync(f,'utf8')
const data=f=>JSON.parse(read(f))
process.chdir(__dirname)
const B='../icosa/eleven/boundary/'
const A=B+'eight/six/seven/affine/base/kit/'
const pd=new Map(data(A+'unknown_census_11383.json').rows
  .map(x=>[x[0],x.at(-1)]))
const N=n=>Array.from({length:n},(_,i)=>i)
const odd=a=>a.reduce((u,x,i)=>
  u^a.slice(0,i).filter(y=>y>x).length%2,0)
function perms(xs) {
  if (!xs.length) return [[]]
  return xs.flatMap(x=>perms(xs.filter(y=>y!==x)).map(y=>[x,...y]))
}

// X+11Y encodes X+wY.  Here w^2+w+1=0 in F121.
const rem=x=>(x%11+11)%11
const val=(x,y=0)=>rem(x)+11*rem(y)
const P=N(121)
const add=P.map(a=>P.map(b=>val(a%11+b%11,
                               (a/11|0)+(b/11|0))))
const mul=P.map(a=>P.map(b=>{
  const x=a%11, y=a/11|0, u=b%11, v=b/11|0
  return val(x*u-y*v,x*v+y*u-y*v)
}))
const W=[1,11,val(-1,-1)]
eq(mul[W[1]][W[1]],W[2])
eq(mul[W[1]][W[2]],1)
const I=[1,0,0,0,1,0,0,0,1]
const scale=(a,c)=>a.map(x=>mul[x][c])
function prod(a,b) {
  return N(9).map(i=>{
    let t=0
    for (let j=0;j<3;j++) {
      const p=mul[a[i-i%3+j]][b[i%3+3*j]]
      t=add[t][p]
    }
    return t
  })
}

const A6=perms(N(6)).filter(g=>!odd(g))
const idx=new Map(A6.map((g,i)=>[String(g),i]))
const base=A6.map(x=>Uint16Array.from(A6,
  y=>idx.get(String(y.map(j=>x[j])))))
const gen=[
  [[1,0,3,2,4,5],[1,0,0,0,10,0,0,0,10]],
  [[0,2,3,1,4,5],[0,0,1,1,0,0,0,1,0]],
  [[1,0,4,3,2,5],scale([10,4,3,4,3,1,3,1,7],6)],
  [[0,1,3,2,5,4],[10,0,0,0,0,val(0,-1),0,val(1,1),0]]
].map(([g,x])=>[idx.get(String(g)),x])

function extension() {
  const seq=[0],model=[I],step=[],offset=[],prev=[]
  for (const a of seq) {
    offset[a]=[]
    for (const [b,x] of gen) {
      const u=prod(model[a],x)
      const j=base[a][b]
      if (!model[j]) {
        model[j]=u
        seq.push(j)
        prev[j]=a
        step[j]=b
      }
      const e=W.findIndex(w=>String(scale(model[j],w))===String(u))
      assert(e>=0)
      offset[a][b]=e
    }
  }
  eq(seq.length,360)
  eq(new Set(model.flatMap(x=>W.map(w=>String(scale(x,w)))))
    .size,1080)
  const f=N(360).map(()=>new Uint8Array(360))
  for (const g of seq) for (const j of seq.slice(1)) {
    const a=prev[j], b=step[j]
    f[g][j]=(f[g][a]+offset[base[g][a]][b]+3-offset[a][b])%3
  }
  for (const g of seq) for (const j of seq) {
    eq(prod(model[g],model[j]),scale(model[base[g][j]],W[f[g][j]]))
  }
  const el=N(1080)
  return el.map(i=>Uint16Array.from(el,j=>{
    const g=i/3|0, h=j/3|0
    return 3*base[g][h]+(i+j+f[g][h])%3
  }))
}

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
function detector() {
  const m=extension()
  const inv=m.map(row=>row.indexOf(0))
  assert(inv.every(x=>x>=0))
  const conjugate=(g,x)=>m[m[g][x]][inv[g]]
  const allowed=N(1080)
  const x=3*idx.get('1,2,0,3,4,5')
  const y=3*idx.get('0,1,2,4,5,3')
  const z=m[conjugate(x,y)][inv[y]]
  assert(z===1||z===2)
  const H=[],V=[]
  for (const a of N(3)) for (const b of N(3)) for (const c of N(3)) {
    const i=m[m[[0,y,inv[y]][b]][[0,x,inv[x]][a]]][[0,z,inv[z]][c]]
    H.push(i)
    V.push([a,b,c])
  }
  const l=H.length
  eq(l,27)
  eq(H[0],0)
  eq(new Set(H).size,l)
  const h=H.map(a=>H.map(b=>H.indexOf(m[a][b])))
  assert(h.flat().every(x=>x>=0))
  for (const [i,[a,b,c]] of V.entries())
    for (const [j,[u,v,w]] of V.entries())
      eq(V[h[i][j]],[(a+u)%3,(b+v)%3,(c+w+a*v)%3])
  function F(i,j,k) {
    const [a,,c]=V[i], [d,e]=V[j], [,v]=V[k]
    return 9*((c*d+a*(d-a)*e)*v+36)%27
  }
  const r=N(l)
  for (const x of r) for (const y of r) for (const z of r) {
    if (!(x*y*z)) eq(F(x,y,z),0)
    for (const w of r) {
      const a=F(y,z,w)-F(h[x][y],z,w)+F(x,h[y][z],w)
      const b=F(x,y,h[z][w])-F(x,y,z)
      assert((a-b)%l===0)
    }
  }
  // Use largest representatives, independent of the generator.
  const T=[], loc=new Map()
  for (const g of allowed.slice().reverse()) {
    if (loc.has(g)) continue
    for (const j of r) {
      const u=m[H[j]][g]
      assert(!loc.has(u))
      loc.set(u,[T.length,j])
    }
    T.push(g)
  }
  eq(loc.size,allowed.length)
  function triple(a,b,c) {
    let x=0
    for (const u of T) {
      const [j,s]=loc.get(m[u][a])
      const [v,t]=loc.get(m[T[j]][b])
      const [,w]=loc.get(m[T[v]][c])
      x+=F(s,t,w)
    }
    return x
  }

  function colors(t,v,twist) {
    // Lift backwards, fixing the representative at meridian zero.
    const w=[3*v[0]+twist], n=t.length
    for (let i=n-1;i>=0;i--) {
      const a=3*v[Math.abs(t[i])-1]
      const g=t[i]>0?inv[a]:a
      const z=conjugate(g,w[(i+1)%n])
      eq(z/3|0,v[i])
      if (i) w[i]=z
      else eq(w[0],z)
    }
    return w
  }
  return function(path,t,v,twist) {
    const n=t.length, u=colors(t,v,twist), mu=u[0]
    eq(v.length,n)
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

const test=detector()
const start=data(B+'start.json')
const values=[]
for (let i=21;i<=28;i++) {
  const [k,name,v]=start[i]
  eq(k,'a6')
  eq(name,'19nh_000122860')
  const [path,t]=diagram(pd.get(name))
  const terms=N(3).map(a=>test(path,t,v,a)/9)
  eq(new Set(terms).size,1)
  values.push(terms[0])
}
eq(values,[2,0,1,0,2,0,1,0])
console.log('PASS Node triple',values.join(' '))

const full=process.argv.includes('--all')
const crypto=require('node:crypto')
const hash=crypto.createHash('sha256')
const known={...data(A+'controls.json'),...data(A+'supp.json')}
let count=0
function control(k,path,t,v) {
  count++
  if (full || count%179===2) eq(test(path,t,v,2),0)
  hash.update('['+JSON.stringify(k)+', ['+v.join(', ')+'], 0]\n')
}
for (const s of read(B+'eight/original.in').trim().split(/\r?\n/)) {
  const [k,size,...u]=s.split(' ')
  const [a,t]=diagram(known[k])
  eq(t,u.map(Number))
  eq(t.length,Number(size))
  control(k,a,t,t.map(()=>1+count%359))
  delete known[k]
}
eq(Object.keys(known).length,0)
eq(count,3049)
const cal=data(B+'calpd.json')
let k,events,t
for (const s of read(B+'eight/six/controls.rep').trim()
     .split(/\r?\n/)) {
  const [h,x,b,...u]=s.split(' ')
  if (h==='K') {
    k=x
    const a=diagram(cal[k])
    events=a[0]
    t=a[1]
    eq(t.length,Number(b))
    delete cal[k]
  }
  if (h!=='R') continue
  const v=u.map(Number),n=t.length
  eq(v.length,n)
  const tag=events.map(([i,j])=>[i,2*n-1-j]).reverse()
  const w=t.map(i=>Math.sign(i)*(Math.abs(i)===1?n+1:Math.abs(i)))
  const l=w.map(i=>-Math.sign(i)*(2*n+2-Math.abs(i))).reverse()
  const colors=v.concat(v.slice(0,1),v.slice(1).reverse())
  control(k,events.concat(tag),w.concat(l),colors)
}
eq(count,45633)
eq(Object.keys(cal).length,0)
const digest=hash.digest('hex')
eq(digest,'39343c90222017065af8a73eeec68cea'+
          '9a2fc416dadc6ea8f18376992767e5cb')
console.log('PASS Node',full?'all':'sampled',count,digest)
