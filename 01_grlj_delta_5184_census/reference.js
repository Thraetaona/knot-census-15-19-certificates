'use strict'
const fs=require('node:fs')
const assert=require('node:assert/strict')
module.exports=()=>{
  function read(path,sep) {
    const a=fs.readFileSync(path,'ascii').trim().split(/\r?\n/)
    const cols=a.shift().split(sep)
    return a.map(r=>{
      const x=r.split(sep)
      assert.equal(x.length,cols.length)
      return Object.fromEntries(cols.map((key,i)=>[key,x[i]]))
    })
  }
  const entries=read('reference/atlas.tsv','\t')
  const tab=new Map(entries.map(r=>[r.name,r]))
  assert.equal(tab.size,139)
  const ref=read('grlj.csv',',')
  const hist=[0,0,0], seen=new Set()
  for (const r of ref) {
    const key=r.knot+'_'+r.side
    assert(!seen.has(key))
    seen.add(key)
    const a=tab.get(r.knot)
    assert.equal(a.crossings,r.crossings)
    const cols={rank_sq_w:'rank_Sq2_V',r:'sano_r',delta:'delta',
                gcd_e:'gcd_e'}
    for (const [k,f] of Object.entries(cols))
      assert.equal(a[k+'_'+r.side],r[f])
    hist[Number(r.delta)]++
  }
  assert.equal(seen.size,276)
  assert.deepEqual(hist,[2,228,46])
  console.log('Matched 276 reference hands',hist)
}
