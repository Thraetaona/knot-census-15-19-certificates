'use strict'
const assert=require('assert/strict')
const fs=require('fs')
const crypto=require('crypto')
const file=name=>fs.readFileSync(name,'utf8')
function table(name,sep) {
  const lines=file(name).trimEnd().split(/\r?\n/)
  const head=lines.shift().split(sep)
  return lines.map(row=>{
    const fields=row.split(sep)
    assert.equal(fields.length,head.length)
    return Object.fromEntries(head.map((k,j)=>[k,fields[j]]))
  })
}
module.exports=function scope() {
  const h=crypto.createHash('sha256')
  h.update(fs.readFileSync('crosswalk.tsv'))
  assert.equal(h.digest('hex'),file('inputs.sha').split(/\r?\n/)[2])
  const rows=table('crosswalk.tsv','\t')
  assert.equal(rows.length,11383)
  const byName=new Map(rows.map(r=>[r.knot,r]))
  assert.equal(byName.size,11383)
  const proxy=rows.filter(r=>r.proxy==='1')
  assert.equal(proxy.length,5590)
  const expected=new Set(proxy.filter(r=>r.alex==='1')
    .map(r=>r.knot))
  const db=JSON.parse(file('all/knots.json'))
  const names=Object.keys(db)
  assert.deepEqual(new Set(names),expected)
  assert.equal(names.length,5184)
  let old=0,prev=''
  const counts=Array(7).fill(0),papers=new Set()
  for (const k of names) {
    const r=byName.get(k)
    assert.equal(db[k].to,r.ribbon_to)
    for (const v of [r.det,r.top_slice,db[k].alex])
      assert.equal(v,'1')
    const n=db[k].pd.length
    assert(n>old || n===old && k>prev)
    counts[n-13]++
    old=n
    prev=k
    if (n<16)
      for (const side of ['K','mirror']) papers.add(k+'/'+side)
  }
  assert.deepEqual(counts,[1,2,8,44,198,924,4007])
  const ledger=new Map(table('all/atlas.tsv','\t')
    .map(r=>[r.name,r]))
  let matches=0
  for (const r of table('grlj.csv',',')) {
    if (!ledger.has(r.knot)) continue
    assert(papers.delete(r.knot+'/'+r.side))
    matches++
    const cols={sano_r:'r',gcd_e:'gcd_e',delta:'delta',
      rank_Sq2_V:'rank_sq_w'}
    for (const [k,c] of Object.entries(cols))
      assert.equal(r[k],ledger.get(r.knot)[c+'_'+r.side])
  }
  assert.equal(papers.size,0)
  assert.equal(matches,22)
  console.log('Matched 5184 names and 22 overlapping hands')
}
