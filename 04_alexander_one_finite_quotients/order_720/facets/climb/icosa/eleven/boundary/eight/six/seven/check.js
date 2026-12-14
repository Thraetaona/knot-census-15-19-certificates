'use strict'
const fs = require('node:fs')
const assert = require('node:assert/strict')
const lines = f => fs.readFileSync(f, 'utf8').trim().split(/\r?\n/)
const seq = n => Array.from({length:n}, (_, j) => j)
const mod = x => (x % 7 + 7) % 7
const inv = [0, 1, 4, 5, 2, 3, 6]
const I = [1, 0, 0, 1]
const det = ([a,b,c,d]) => mod(a*d-b*c)
const times = ([a,b,c,d],[e,f,g,h]) =>
  [a*e+b*g,a*f+b*h,c*e+d*g,c*f+d*h].map(mod)
const inverse = a => [a[3],-a[1],-a[2],a[0]]
  .map(x=>mod(x*inv[det(a)]))
const canon = a => a.map(x=>mod(x*inv[a.find(Boolean)]))
const gen = [[1,1,0,1],[0,1,1,0],[3,0,0,1]]
const orbit = [I]
const found = new Set([String(I)])
for (const y of orbit) for (const a of gen) {
  const x = canon(times(y, a))
  if (found.has(String(x))) continue
  found.add(String(x))
  orbit.push(x)
}
assert.equal(orbit.length, 336)
const pts = seq(7).map(x=>[x, 1]).concat([[1, 0]])
function act([a,b,c,d]) {
  return pts.map(([x,y]) => {
    const t = mod(c*x+d*y)
    return t ? mod((a*x+b*y)*inv[t]) : 7
  })
}
orbit.sort((a,b)=>String(act(a)).localeCompare(String(act(b))))
const G = orbit.map(act)
const idx = new Map(G.map((x,i)=>[String(x),i]))
const key = new Map(orbit.map((x,i)=>[String(x),i]))
assert.equal(idx.size, 336)
const mul = G.map(x=>G.map(y=>idx.get(String(y.map(j=>x[j])))))
const rev = mul.map(t=>t.indexOf(0))
const conj = mul.map((row,h)=>row.map(j=>mul[j][rev[h]]))
function closure(g) {
  const bag = new Set([0])
  const gens = []
  for (const t of g) {
    if (bag.has(t)) continue
    gens.push(t)
    for (const x of bag) for (const y of gens) bag.add(mul[x][y])
    if (bag.size === 336) break
  }
  return bag.size
}
const compare = (x,y) => {
  for (let i=0;i<x.length;++i) if (x[i]!==y[i]) return x[i]-y[i]
  return 0
}
const central = G.map((_,i)=>seq(336).filter(h=>conj[h][i]===i))
const first = G.map((_,i)=>Math.min(...conj.map(r=>r[i])))
function verify(g, order, lambda, a) {
  assert.equal(g.length, a.length)
  assert.equal(first[g[0]], g[0])
  for (const x of central[g[0]])
    assert(compare(g,g.map(i=>conj[x][i]))<=0)
  assert.equal(closure(g),order)
  const v = [orbit[g[0]]]
  for (let i=g.length-1;i>0;--i) {
    const y = g[Math.abs(a[i])-1]
    const z = orbit[a[i]<0 ? y : rev[y]]
    v[i] = times(times(z,v[(i+1)%g.length]),inverse(z))
    assert.equal(key.get(String(canon(v[i]))),g[i])
  }
  let L = I
  let w = 0
  for (let i=0;i<g.length;++i) {
    const h = v[Math.abs(a[i])-1]
    const z = a[i]>0 ? h : inverse(h)
    const x = v[(i+1)%g.length]
    assert.equal(String(times(z,v[i])),String(times(x,z)))
    L = times(z,L)
    w += Math.sign(a[i])
  }
  const z = w<0 ? v[0] : inverse(v[0])
  for (let j=0;j<Math.abs(w);++j) L = times(L,z)
  assert.equal(key.get(String(canon(L))),lambda)
  assert.equal(det(L),1)
  return lambda ? 'longitude' :
    String(L)===String(I) ? 'lifted' : 'central'
}

for (const tag of ['delta','controls']) {
  const input = lines(tag+'.in'), alt = lines(tag+'.dual')
  const raw = lines(tag+'.rep')
  let j=0, num=0, central=0, peripheral=0
  assert.equal(alt.length,input.length)
  for (let i=0;i<input.length;++i) {
    const [k,n,...z] = input[i].split(' ')
    const a = z.map(Number)
    assert.equal(raw[j++],'K '+k+' '+n)
    const [head,...terms] = alt[i].split(' | ')
    const pool = new Set(terms)
    assert.equal(head,k+' '+pool.size)
    assert.equal(terms.length,pool.size)
    while (raw[j].startsWith('R ')) {
      const row = raw[j++].split(' ').slice(1).map(Number)
      const [ord,lam,...g] = row
      assert(pool.delete(g.join(' ')))
      const t = verify(g,ord,lam,a)
      if (t==='central') central++
      if (t==='longitude') peripheral++
      num++
    }
    assert.equal(pool.size,0)
    assert(raw[j++].startsWith('D '+k+' '))
  }
  assert.equal(j,raw.length)
  if (tag==='delta')
    assert.deepEqual([num,central,peripheral],[32623,3848,24127])
  else assert.equal(num,6815)
  console.log('PASS Node', tag, num, 'orbits')
}
