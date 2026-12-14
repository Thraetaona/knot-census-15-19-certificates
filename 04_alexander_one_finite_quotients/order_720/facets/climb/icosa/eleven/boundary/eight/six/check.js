'use strict'
const ok = require('node:assert/strict')
const fs = require('node:fs')
const eq = (a,b)=>ok.deepStrictEqual(a,b)
const lines = f=>fs.readFileSync(f,'utf8').trim().split(/\r?\n/)
const seq = n=>Array.from({length:n},(_,i)=>i)
const all = seq(360)
const next = (x,y)=>y.map(j=>x[j])
const generators = [[1,2,0,3,4,5],[0,2,3,4,5,1]]
const bag = new Map([['012345',seq(6)]])
for (const g of bag.values()) for (const h of generators) {
  const x = next(g,h)
  bag.set(x.join(''),x)
}
eq(bag.size,360)
const G = [...bag.values()].sort()
const idx = new Map(G.map((x,i)=>[x.join(''),i]))
const find = g=>idx.get(g.join(''))
const M = G.map(g=>Uint16Array.from(G,h=>find(next(g,h))))
const inv = M.map(v=>v.indexOf(0))
const C = M.map((r,u)=>r.map(h=>M[h][inv[u]]))
const central = all.map(i=>all.filter(h=>C[h][i]===i))
const first = all.map(i=>Math.min(...C.map(x=>x[i])))

function power(g,n) {
  let r = 0
  while (n-->0) r = M[g][r]
  return r
}

function local(p) {
  const r = find(p===2?[1,2,3,0,5,4]:[1,2,0,3,4,5])
  const s = find(p===2?[0,3,2,1,5,4]:[0,1,2,4,5,3])
  const H = []
  for (let j=0; j<p; j++) {
    for (let i=0; i<(p===2?4:3); i++) {
      const g = M[power(r,i)][power(s,j)]
      H.push({g,i,j})
    }
  }
  eq(new Set(H.map(x=>x.g)).size,H.length)
  const d = H.map(({g,i,j})=>H.map(({g:h,i:u,j:v})=>{
    const z = M[g][h]
    const rep = H.find(x=>x.g===z)
    if (p===2) {
      const n = (i+(j?-u:u)+4*j*v+8)%8
      eq([n%4,j^v],[rep.i,rep.j])
      return n>>2
    }
    eq([(i+u)%3,(j+v)%3],[rep.i,rep.j])
    return (i*v)%3
  }))
  return [H,d]
}

function factor(p) {
  const [H,d] = local(p)
  // Take the largest numbered representative of each right coset.
  const reps = [], info = []
  for (const x of all.slice().reverse()) {
    if (info[x]) continue
    for (let j=0; j<H.length; j++) {
      const v = M[H[j].g][x]
      ok(!info[v])
      info[v] = [reps.length,j]
    }
    reps.push(x)
  }
  eq(reps.length*H.length,360)
  const steps = all.map(g=>reps.map(t=>info[M[t][g]]))
  return steps.map(u=>Uint8Array.from(steps,v=>{
    let tot = 0
    for (const [l,h] of u) tot += d[h][v[l][1]]
    return tot%p
  }))
}

function extension() {
  const u = factor(2), v = factor(3)
  const f = u.map((r,i)=>r.map((x,j)=>(3*x+4*v[i][j])%6))
  for (let i=0; i<360; i++) {
    eq(f[0][i]+f[i][0],0)
    for (let j=0; j<360; j++) {
      const a = f[i][j], b = f[M[i][j]], c = f[j]
      for (let k=0; k<360; k++) {
        const x = a+b[k]-c[k]-f[i][M[j][k]]
        if (x%6!==0) throw Error('2-cocycle')
      }
    }
  }
  return f
}
const F = extension()

function closure(g) {
  const gen = []
  const a = [0]
  const seen = new Uint8Array(360)
  seen[0] = 1
  for (const x of g) {
    if (seen[x]) continue
    gen.push(x)
    for (const y of a) {
      for (const z of gen) {
        const v = M[z][y]
        if (seen[v]) continue
        a.push(v)
        seen[v] = 1
      }
    }
    if (a.length===360) break
  }
  return a.length
}

function check(g,order,lambda,a) {
  eq(g.length,a.length)
  eq(first[g[0]],g[0])
  for (const t of central[g[0]]) {
    for (const h of g) {
      const j = C[t][h]
      if (j===h) continue
      ok(j>h)
      break
    }
  }
  eq(closure(g),order)
  let r = 0
  for (let i=0; i<g.length; i++) {
    const j = g[Math.abs(a[i])-1]
    const u = a[i]>0?j:inv[j]
    const x = a[i]>0?inv[g[0]]:g[0]
    eq(C[u][g[i]],g[(i+1)%g.length])
    r = M[M[u][r]][x]
  }
  eq(r,lambda)
}

function lifted(g,a) {
  // Reverse propagation.  Unknown central phases of over-arcs
  // cancel from each conjugation.
  const n = g.length
  const z = new Int8Array(n)
  for (let i=n-1; i>=0; i--) {
    const j = (i+1)%n, y = g[Math.abs(a[i])-1]
    const u = a[i]>0?y:inv[y]
    const phase = (z[j]+6+F[g[j]][u]-F[u][g[i]])%6
    eq(M[u][g[i]],M[g[j]][u])
    if (!i) eq(phase,0)
    z[i] = phase
  }
  let x = 0, e = 0, w = 0
  for (const h of a) {
    const i = Math.abs(h)-1
    const q = g[i], u = h>0?q:inv[q]
    e += (h>0?z[i]:-z[i]-F[q][u])+F[u][x]
    x = M[u][x]
    w += Math.sign(h)
  }
  const r = g[0]
  const t = w<0?r:inv[r]
  for (let i=0; i<Math.abs(w); i++) {
    e += F[x][t]-(w>0?F[r][t]:0)
    x = M[x][t]
  }
  eq(x,0)
  return (e%6+6)%6
}

function go(tag) {
  const ctrl = tag==='controls'
  const raw = lines(tag+'.rep'), inputs = lines(tag+'.in')
  const data = lines(tag+'.sieve')
  const dual = lines(ctrl?'controls.dual':'deltaB.dual')
  const prime = new Set()
  const survivor = new Map()
  let j=0, total=0, killed=0, central=0, proper=0
  eq(inputs.length,data.length)
  eq(inputs.length,dual.length)
  for (let i=0; i<inputs.length; i++) {
    const [name,n,...row] = inputs[i].split(' ')
    const a = row.map(Number)
    eq(a.length,Number(n))
    const [key,r] = JSON.parse(data[i])
    eq(key,name)
    const ledger = new Map(r.map(t=>[String(t[0]),t]))
    eq(ledger.size,r.length)
    const [head,...rest] = dual[i].split(' | ')
    const pool = new Set(rest)
    eq(head,key+' '+pool.size)
    eq(pool.size,rest.length)
    eq(raw[j++],'K '+name+' '+n)
    while (raw[j].startsWith('R ')) {
      const [ord,lam,...g] = raw[j++].split(' ').slice(1).map(Number)
      ok(pool.delete(g.join(' ')))
      check(g,ord,lam,a)
      if (!ctrl && ord!==360) {
        proper++
        continue
      }
      total++
      const h = String(g)
      const [,pair,tests] = ledger.get(h)
      ok(ledger.delete(h))
      if (ctrl) {
        const b = a.map(x=>Math.abs(x)===1?Math.sign(x)*(+n+1):x)
        const s = b.concat(b.slice().reverse().map(x=>
          -Math.sign(x)*(2*a.length+2-Math.abs(x))))
        const u = g.concat(g[0],g.slice(1).reverse())
        eq(lifted(u,s),0)
        eq(pair,[0,0])
        continue
      }
      if (lam) {
        eq(pair,[lam,null])
        killed++
      } else {
        const e = lifted(g,a)
        eq(pair,[0,e])
        if (e) central++
        else {
          const id = name+' '+h
          if (tests[0][0]==='prime') prime.add(id)
          else survivor.set(id,g)
        }
      }
    }
    eq(pool.size+ledger.size,0)
    const [end,t,_,z] = raw[j++].split(' ')
    eq([end,t,+z],['D',key,rest.length])
  }
  eq(raw.length,j)
  if (ctrl) eq(total,42584)
  else {
    eq([total,proper,killed,central,prime.size,survivor.size],
       [99544,37216,75228,19300,4212,804])
  }
  console.log('PASS Node A6',tag,total,killed,central)
}
go('controls')
go('delta')
require('./norm.js')(G)

function sameKernel(x,y) {
  // A graph of an isomorphism has exactly one entry over each u.
  const val = new Map([[0,0]])
  const image = new Set([0])
  for (const [u,v] of val) {
    for (let j=0; j<x.length; j++) {
      const p=M[x[j]][u], q=M[y[j]][v]
      if (val.has(p)) {
        if (val.get(p)!==q) return false
      } else {
        if (image.has(q)) return false
        val.set(p,q)
        image.add(q)
      }
    }
  }
  eq(val.size,360)
  return true
}
const live = new Map()
for (const line of lines('delta.ten')) {
  const [k,g,rows] = JSON.parse(line)
  if (rows.at(-1)[1][0]==='prime') continue
  if (!live.has(k)) live.set(k,new Set())
  live.get(k).add(String(g))
}
let rejected=0, left=0
for (const line of lines('delta.sieve')) {
  const [k,t] = JSON.parse(line)
  if (!live.has(k)) continue
  const alive = live.get(k)
  for (const h of alive) {
    const x = h.split(',').map(Number)
    const orbit = t.filter(([y])=>sameKernel(x,y))
    eq(orbit.length,4)
    if (orbit.every(([y])=>alive.has(String(y)))) {
      ok(['19nh_000122860','19nh_000040559'].includes(k))
      left++
    } else rejected++
  }
  live.delete(k)
}
eq([rejected,left,live.size],[6,16,0])
console.log('PASS Node automorphism exclusions',rejected,'left',left)
