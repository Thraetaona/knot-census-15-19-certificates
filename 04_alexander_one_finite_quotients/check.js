'use strict'
const fs = require('node:fs')
const path = require('node:path')
const crypto = require('node:crypto')
const assert = require('node:assert/strict')
const child = require('node:child_process')

const ROOT = __dirname
const quick = process.argv.includes('--quick')

function verifyManifest() {
  const lines = fs.readFileSync(path.join(ROOT, 'SHA256SUMS'), 'utf8').trim().split(/\r?\n/)
  const seen = new Set()
  for (const line of lines) {
    const h = line.slice(0, 64)
    const rel = line.slice(66)
    assert(!seen.has(rel) && !rel.includes('..') && !path.isAbsolute(rel))
    seen.add(rel)
    const digest = crypto.createHash('sha256').update(fs.readFileSync(path.join(ROOT, rel))).digest('hex')
    assert.equal(digest, h, rel)
  }
  return seen.size
}

const nFiles = verifyManifest()
const B = 'order_720/facets/climb/icosa/eleven/boundary'
const full720 = [
  `${B}/eight/six/seven/affine/base`,
  `${B}/eight/six/seven/affine`,
  `${B}/eight/six/seven`,
  `${B}/eight/six`,
  `${B}/eight`,
  `${B}`,
  'order_720/facets/climb/icosa/eleven',
  'order_720/facets/climb/icosa',
  'order_720/facets/climb/tri',
  'order_720/facets/climb',
  'order_720/facets',
  'order_720',
]
const suites = (quick ? ['order_720'] : full720).concat(['mathieu_m11'])

for (const folder of suites) {
  console.log(`[Node 04] Running ${folder}/check.js ...`)
  child.execFileSync(process.execPath, ['--single-threaded', '--max-old-space-size=512', 'check.js'], {
    cwd: path.join(ROOT, folder),
    stdio: 'inherit',
  })
}
console.log(`PASS Node 04_alexander_one_finite_quotients (${nFiles} SHA-256 files verified).`)
