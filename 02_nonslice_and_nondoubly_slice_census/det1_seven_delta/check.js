'use strict'
const fs=require('node:fs')
const path=require('node:path')
const crypto=require('node:crypto')
const zlib=require('node:zlib')
const assert=require('node:assert/strict')
const verify=require('./lattice.js')
const digest=b=>crypto.createHash('sha256').update(b).digest('hex')
const read=f=>JSON.parse(fs.readFileSync(f))
const args=process.argv.slice(2)
const exe=args[0]==='--exe' ? path.resolve(args[1]) : null
assert(args.length===(exe?2:0))

function manifest() {
  const lines=fs.readFileSync('SHA256SUMS','utf8').trim().split('\n')
  const seen=new Set()
  const buf=Buffer.alloc(65536)
  for (const line of lines) {
    const [h,name]=line.split('  ')
    assert(!seen.has(name) && !path.isAbsolute(name))
    assert(!name.split('/').includes('..'))
    seen.add(name)
    const f=fs.openSync(name,'r')
    const hash=crypto.createHash('sha256')
    let n
    while ((n=fs.readSync(f,buf,0,buf.length,null)))
      hash.update(buf.subarray(0,n))
    fs.closeSync(f)
    assert.equal(hash.digest('hex'),h,name)
  }
  console.log('SHA256',seen.size)
}
function diagram(v,r,s) {
  const n=v.pd.length
  assert.deepEqual(r.order.slice().sort((a,b)=>a-b),
                   v.pd.map((_,i)=>i))
  const a=r.order.flatMap(i=>{
    const row=v.pd[i]
    assert.equal(row.length,4)
    return s ? row.slice(1).concat([row[0]]) : row
  })
  const mate=[], at=new Map()
  a.forEach((x,i)=>{
    assert(Number.isInteger(x) && x>=1 && x<=2*n)
    if (at.has(x)) {
      const j=at.get(x)
      assert(mate[j]===undefined)
      mate[j]=i
      mate[i]=j
    }
    at.set(x,i)
  })
  assert.equal(at.size,2*n)
  let j=0, neg=0
  const incoming=new Set(), colored=new Set()
  for (let k=0;k<2*n;k++) {
    assert(!incoming.has(j) && !incoming.has(j^2))
    incoming.add(j)
    if (k%2) colored.add(a[j])
    j=mate[j^2]
  }
  assert(j===0)
  for (let i=0;i<n;i++)
    neg+=+(incoming.has(4*i)===incoming.has(4*i+1))
  assert.equal(a.slice(-4).find(x=>colored.has(x)),r.base)
  return {neg,input:[n,...a.map(q=>q-1)].join(' ')+'\n'}
}

function chunk(f,n) {
  const b=Buffer.alloc(n)
  let used=0
  while (used<n) {
    const k=fs.readSync(f,b,used,n-used,null)
    assert(k>0)
    used+=k
  }
  return b
}
function processRows(tag,expected) {
  const db=read(tag+'/knots.json')
  if (tag==='seven') assert.deepEqual(db,read('seven.json'))
  const tab=fs.readFileSync(tag+'/atlas.tsv','utf8')
    .trimEnd().split('\n')
  const file=fs.openSync(tag+'/proofs.bin','r')
  const stats={}
  let count=0, bad=0, ribbons=0
  for (const [name,v] of Object.entries(db)) {
    const n=v.pd.length
    const line=[name,n,tag]
    let kill=0
    if (v.band) ribbons++
    for (const s of [0,1]) {
      const head=chunk(file,8)
      const r=JSON.parse(chunk(file,head.readUInt32LE(0)))
      const raw=zlib.gunzipSync(chunk(file,head.readUInt32LE(4)))
      assert.equal(r.tag,name+'_'+s)
      assert.equal(digest(raw),r.sha)
      const {neg,input}=diagram(v,r,s)
      if (exe) {
        const args=['--square']
        if (tag==='ctrl') args.push('--audit')
        const out=child.execFileSync(exe,args,
          {input,maxBuffer:256*1024*1024})
        const t=out.indexOf(10)
        const h=out.subarray(0,t).toString().split(' ')
        h[h.length-1]='0'
        const blob=Buffer.concat([Buffer.from(h.join(' ')),
                                  out.subarray(t)])
        assert.equal(digest(blob),r.sha)
      }
      const q=r.result
      verify(raw,n,neg,q,r.cert)
      if (v.expect && v.expect[s]!==null)
        assert.equal(q.delta,v.expect[s])
      if (q.delta!==1) kill=1
      line.push(q.r,q.gcd_e,q.delta,q.target,q.rank_sq_w)
      const key=[n,q.r,q.delta].join('/')
      stats[key]=(stats[key]||0)+1
    }
    line.push(kill)
    bad+=kill
    assert.equal(tab[++count],line.join('\t'))
    if (count%250===0) console.log('verified',count)
  }
  assert.equal(count,expected)
  assert.equal(count+1,tab.length)
  if (tag==='ctrl') assert(ribbons>=10 && bad===2)
  const extra=Buffer.alloc(1)
  assert.equal(fs.readSync(file,extra,0,1,null),0)
  fs.closeSync(file)
  console.log(tag,count,'knots',2*count,'hands',bad,'blocked',stats)
}
manifest()
const jobs=read('jobs.json')
for (const [tag,n] of Object.entries(jobs)) processRows(tag,n)
if (jobs.seven) require('./topology.js')()
