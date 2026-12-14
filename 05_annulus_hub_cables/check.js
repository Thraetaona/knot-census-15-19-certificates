'use strict'
process.env.UV_THREADPOOL_SIZE = '1'
const fs = require('node:fs')
const { createHash } = require('node:crypto')
const ok = require('node:assert/strict')
const { replay } = require('./diagram.js')
const verify = require('./verify.js')
process.chdir(__dirname)

async function main() {
  const quick = process.argv.includes('--quick')
  const lines = fs.readFileSync('SHA256SUMS', 'ascii').trim()
  const keys = new Set()
  for (const row of lines.split(/\r?\n/)) {
    const [hash, file] = row.split('  ')
    ok(!keys.has(file) && !file.includes('..'))
    const h = createHash('sha256')
    for await (const part of fs.createReadStream(file)) {
      h.update(part)
    }
    ok.equal(h.digest('hex'), hash)
    keys.add(file)
  }
  const {base, jobs} = JSON.parse(fs.readFileSync('cases.json'))
  let checks = 0
  for (const [key, job] of Object.entries(jobs)) {
    if (quick && job.extra !== 120 && key !== '16n144314_1_12_0') continue
    const path = 'input/'+key+'.in'
    ok(keys.has(path))
    const ref = replay(base[job.base], job)
    ok.equal(ref, fs.readFileSync(path, 'ascii'))
    const results = []
    for (const p of [2, 3]) {
      const prefix = 'data/'+key+'.'+p
      ok(keys.has(prefix+'.cert') && keys.has(prefix+'.out.gz'))
      results.push(await verify(prefix, p))
      ++checks
    }
    if (job.extra === 120) {
      const s = (job.base === 'trefoil' ? 2 : 0) - (+!!job.anchor)
      ok.deepEqual(results, [s, s])
    } else {
      ok.deepEqual(results, [-1,-1])
    }
    console.log(key, ...results)
  }
  ok.equal(checks, quick ? 20 : 26)
  console.log('PASS', checks, 'field certificates')
}
main().catch(error => {
  console.error(error)
  process.exitCode = 1
})
