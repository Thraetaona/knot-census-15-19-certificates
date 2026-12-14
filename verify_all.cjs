'use strict'
const fs = require('node:fs')
const path = require('node:path')
const crypto = require('node:crypto')
const assert = require('node:assert/strict')
const child = require('node:child_process')

const ROOT = __dirname
const quick = process.argv.includes('--quick')

const SUITES = [
  ['01_grlj_delta_5184_census', true],
  ['02_nonslice_and_nondoubly_slice_census', false],
  ['03_new_ribbon_census_certificates', false],
  ['04_alexander_one_finite_quotients', true],
  ['05_annulus_hub_cables', true],
]

function verifyTopManifest() {
  const manifestPath = path.join(ROOT, 'SHA256SUMS.txt')
  assert(fs.existsSync(manifestPath), 'Missing top-level SHA256SUMS.txt')
  const lines = fs.readFileSync(manifestPath, 'utf8').trim().split(/\r?\n/)
  const seen = new Set()
  const buf = Buffer.alloc(65536)
  for (const line of lines) {
    if (!line.trim()) continue
    const digest = line.slice(0, 64)
    const rel = line.slice(66)
    assert(rel !== 'SHA256SUMS.txt' && !seen.has(rel), `Duplicate or self entry: ${rel}`)
    assert(!path.isAbsolute(rel) && !rel.split('/').includes('..'), `Invalid path: ${rel}`)
    seen.add(rel)
    const fd = fs.openSync(path.join(ROOT, rel), 'r')
    const hash = crypto.createHash('sha256')
    let n
    while ((n = fs.readSync(fd, buf, 0, buf.length, null)) > 0) {
      hash.update(buf.subarray(0, n))
    }
    fs.closeSync(fd)
    assert.equal(hash.digest('hex'), digest, `SHA-256 mismatch on ${rel}`)
  }
  console.log(`[Top-Level SHA-256] Verified ${seen.size} repository files against SHA256SUMS.txt.`)
  return seen.size
}

const t0 = Date.now()
const nFiles = verifyTopManifest()

for (const [folder, supportsQuick] of SUITES) {
  const args = ['--single-threaded', 'check.js']
  if (quick && supportsQuick) args.push('--quick')
  console.log(`\n=== [Node.js] Verifying ${folder} (${args.slice(1).join(' ')}) ===`)
  const ts = Date.now()
  child.execFileSync(process.execPath, args, {
    cwd: path.join(ROOT, folder),
    stdio: 'inherit',
  })
  console.log(`=== [Node.js] ${folder} PASSED (${((Date.now() - ts) / 1000).toFixed(2)}s) ===`)
}

const mode = quick ? 'QUICK' : 'FULL'
console.log(
  `\nALL 5 TIER-1 CENSUS SUITES PASSED NODE.JS VERIFICATION [${mode}] ` +
  `(${nFiles} files hashed, ${((Date.now() - t0) / 1000).toFixed(2)}s).`
)
