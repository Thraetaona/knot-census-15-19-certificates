'use strict'
process.chdir(__dirname)
process.env.UV_THREADPOOL_SIZE='1'
const fs=require('node:fs')
const {createHash}=require('node:crypto')
const assert=require('node:assert/strict')
const {arcs,fox,read}=require('./fox.js')
const groups=require('./groups.js')
const norm=require('./norm.js')

function hashes() {
  const files=new Set()
  const text=fs.readFileSync('SHA256SUMS','ascii')
  for (const line of text.trim().split(/\r?\n/)) {
    const [h,k]=line.split('  ')
    assert(!files.has(k) && !k.includes('..') && !k.includes('/'))
    files.add(k)
    const dig=createHash('sha256').update(fs.readFileSync(k))
    assert.equal(h,dig.digest('hex'))
  }
}

function main() {
  hashes()
  const db=read('seven')
  const rows=read('certs')
  for (const k of Object.values(db)) {
    require('./ordinary.js')(arcs(k.pd))
  }
  const stats=groups(db,rows)
  console.log('inventory',stats)
  let tests=0
  for (const [i,r] of rows.entries()) {
    norm(r)
    const count=fox(arcs(db[r.k].pd),r)
    tests+=count
    console.log(i,r.k,r.m,r.p,count)
  }
  console.log('PASS',rows.length,'orbits and',tests,'root tests')
}

main()
