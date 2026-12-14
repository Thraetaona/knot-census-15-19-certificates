'use strict'
const fs = require('node:fs')
const path = require('node:path')
const crypto = require('node:crypto')
const assert = require('node:assert/strict')
const verifier = require('./independent.js')

const ROOT = __dirname

function verifyManifest() {
  const lines = fs.readFileSync(path.join(ROOT, 'SHA256SUMS'), 'utf8').trim().split(/\r?\n/)
  const seen = new Set()
  for (const line of lines) {
    const idx = line.indexOf('  ')
    assert(idx === 64)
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
const pds = JSON.parse(fs.readFileSync(path.join(ROOT, 'census_12_pds.json'), 'utf8'))
const summary = JSON.parse(fs.readFileSync(path.join(ROOT, 'summary.json'), 'utf8'))
assert.equal(Object.keys(pds).length, 12)
assert.equal(summary.certified_knots, 12)

let primaryChecked = 0
for (const row of summary.rows) {
  const k = row.knot
  const pd = pds[k]
  assert.equal(pd.length, row.crossings)
  const cert = JSON.parse(fs.readFileSync(path.join(ROOT, 'certificates', `${k}.certificate.json`), 'utf8'))
  const res = verifier.verify(cert, name => (name === k ? pd : null), false)
  assert(res.ok && res.bound === 'dataset' && res.claim === 'ribbon', JSON.stringify([k, res]))
  assert.equal(res.bands, row.bands)
  assert.equal(res.steps, row.steps)
  primaryChecked++
}

let altChecked = 0
const altDir = path.join(ROOT, 'alternate_presentations')
for (const fn of fs.readdirSync(altDir).filter(x => x.endsWith('.certificate.json')).sort()) {
  const cert = JSON.parse(fs.readFileSync(path.join(altDir, fn), 'utf8'))
  const k = cert.knot.name
  const pd = pds[k]
  const res = verifier.verify(cert, name => (name === k ? pd : null), false)
  assert(res.ok && res.bound === 'dataset' && res.claim === 'ribbon', JSON.stringify([fn, res]))
  altChecked++
}

assert.equal(primaryChecked, 12)
assert.equal(altChecked, 5)
console.log(`PASS Node 03_new_ribbon_census_certificates: ${nFiles} SHA-256 files, ${primaryChecked} primary + ${altChecked} alternate ribbon certificates verified.`)
