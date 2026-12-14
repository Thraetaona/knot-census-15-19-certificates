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
const suites = [
  ['nonslice_twelve', ['check.js']],
  ['concordance_cables_twelve/thick/rankfive', ['fast.js']],
  ['concordance_cables_twelve/thick', ['check.js']],
  ['concordance_cables_twelve', ['check.js']],
  ['nondoubly_slice_194', ['check.js']],
  ['det1_seven_delta', ['check.js']],
]
if (!quick) {
  suites.push(['det1_seven_covers28', ['check.js']])
}

for (const [folder, args] of suites) {
  console.log(`[Node 02] Running ${folder}/${args[0]} ...`)
  child.execFileSync(process.execPath, ['--single-threaded', ...args], {
    cwd: path.join(ROOT, folder),
    stdio: 'inherit',
  })
}
console.log(`PASS Node 02_nonslice_and_nondoubly_slice_census (${nFiles} SHA-256 files verified).`)
