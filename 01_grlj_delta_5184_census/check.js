'use strict'
const fs = require('node:fs')
const path = require('node:path')
const crypto = require('node:crypto')
const zlib = require('node:zlib')
const assert = require('node:assert/strict')

process.chdir(__dirname)
const verify = require('./lattice.js')
const scope = require('./scope.js')
const checkReference = require('./reference.js')

const quick = process.argv.includes('--quick')
const digest = b => crypto.createHash('sha256').update(b).digest('hex')
const readJSON = f => JSON.parse(fs.readFileSync(f, 'utf8'))

function verifyManifest() {
  const lines = fs.readFileSync('SHA256SUMS', 'utf8').trim().split(/\r?\n/)
  const seen = new Set()
  const buf = Buffer.alloc(65536)
  for (const line of lines) {
    const [h, name] = line.split('  ')
    assert(!seen.has(name) && !path.isAbsolute(name))
    assert(!name.split('/').includes('..'))
    seen.add(name)
    const f = fs.openSync(name, 'r')
    const hash = crypto.createHash('sha256')
    let n
    while ((n = fs.readSync(f, buf, 0, buf.length, null)))
      hash.update(buf.subarray(0, n))
    fs.closeSync(f)
    assert.equal(hash.digest('hex'), h, name)
  }
  console.log('SHA256', seen.size)
}

function diagram(v, r, s) {
  const n = v.pd.length
  assert.deepEqual(r.order.slice().sort((a, b) => a - b), v.pd.map((_, i) => i))
  const a = r.order.flatMap(i => {
    const row = v.pd[i]
    assert.equal(row.length, 4)
    return s ? row.slice(1).concat([row[0]]) : row
  })
  const mate = [], at = new Map()
  a.forEach((x, i) => {
    assert(Number.isInteger(x) && x >= 1 && x <= 2 * n)
    if (at.has(x)) {
      const j = at.get(x)
      assert(mate[j] === undefined)
      mate[j] = i
      mate[i] = j
    }
    at.set(x, i)
  })
  assert.equal(at.size, 2 * n)
  let j = 0, neg = 0
  const incoming = new Set(), colored = new Set()
  for (let k = 0; k < 2 * n; k++) {
    assert(!incoming.has(j) && !incoming.has(j ^ 2))
    incoming.add(j)
    if (k % 2) colored.add(a[j])
    j = mate[j ^ 2]
  }
  assert(j === 0)
  for (let i = 0; i < n; i++)
    neg += +(incoming.has(4 * i) === incoming.has(4 * i + 1))
  assert.equal(a.slice(-4).find(x => colored.has(x)), r.base)
  return { neg }
}

function scanOrder(blob) {
  const lines = blob.toString('ascii').split('\n')
  const [, , , , n, m] = lines[0].split(' ').map(Number)
  let prev = -1n, sorted = 1
  const height = new Int8Array(n).fill(-1)
  for (let i = 0; i < n; i++) {
    const [, h, q, , s] = lines[i + 1].split(' ')
    const z = BigInt(s)
    if (z < prev) sorted = 0
    prev = z
    if (+q === 1 && +h >= 0 && +h <= 3) height[i] = +h
  }
  const odd = [0, 0, 0]
  const active = new Set(), any = new Set(), edges = []
  for (let j = n + 1; j <= n + m; j++) {
    const s = lines[j]
    if (s[0] !== 'd') continue
    const [, a, b, v] = s.split(' ')
    const h = height[a]
    if (h < 0 || h >= 3 || height[b] !== h + 1) continue
    if (h === 1) any.add(a)
    if (!(BigInt(v) & 1n)) continue
    odd[h]++
    if (!h) active.add(b)
    if (h === 1) edges.push([a, b])
  }
  const together = new Set(), hit = new Map()
  for (const [a, b] of edges) if (active.has(a)) {
    together.add(a)
    hit.set(b, (hit.get(b) || 0) + 1)
  }
  return [
    sorted, ...odd, together.size,
    [...hit.values()].filter(x => x > 1).length,
    [...active].filter(i => any.has(i)).length,
  ]
}

function loadOrderTable() {
  const table = new Map()
  for (const s of fs.readFileSync('order_audit/order.tsv', 'ascii').trim().split(/\r?\n/)) {
    const [k, ...numbers] = s.split('\t')
    const v = numbers.map(Number)
    assert(!table.has(k) && !v[0] && !v[3])
    table.set(k, v)
  }
  assert.equal(table.size, 10368)
  return table
}

function verifyOrderSensitive(orderTable) {
  const pd = readJSON('order_audit/pd.json')
  const buf = fs.readFileSync('order_audit/sensitive.bin')
  let off = 0, count = 0
  const seen = new Set()
  while (off < buf.length) {
    const jlen = buf.readUInt32LE(off)
    const glen = buf.readUInt32LE(off + 4)
    off += 8
    const r = JSON.parse(buf.subarray(off, off + jlen).toString('utf8'))
    off += jlen
    const raw = zlib.gunzipSync(buf.subarray(off, off + glen))
    off += glen
    assert.equal(digest(raw), r.sha)
    assert(orderTable.has(r.tag) && !seen.has(r.tag))
    seen.add(r.tag)
    const v = scanOrder(raw)
    assert.deepEqual(v, orderTable.get(r.tag))
    assert(v[4] > 0)
    const root = pd[r.tag.slice(0, -2)]
    const hand = +r.tag.slice(-1)
    const dia = r.order.map(i => root[i]).map(p => hand ? [...p.slice(1), p[0]] : p)
    const neg = +raw.toString('ascii', 0, 80).split(' ')[2]
    assert.equal(r.result.delta, 1)
    verify(raw, dia.length, neg, r.result, r.cert, dia, true)
    count++
  }
  assert.equal(count, 11)
  console.log('PASS order_audit: 11 sensitive closures verified in canonical cube order (0 changed)')
}

function* iterPlainRecords(binPath) {
  const fd = fs.openSync(binPath, 'r')
  const head = Buffer.alloc(8)
  try {
    while (true) {
      let used = 0
      while (used < 8) {
        const k = fs.readSync(fd, head, used, 8 - used, null)
        if (k === 0 && used === 0) return
        assert(k > 0)
        used += k
      }
      const jlen = head.readUInt32LE(0)
      const glen = head.readUInt32LE(4)
      const jbuf = Buffer.alloc(jlen)
      const gbuf = Buffer.alloc(glen)
      let uj = 0, ug = 0
      while (uj < jlen) { const k = fs.readSync(fd, jbuf, uj, jlen - uj, null); assert(k > 0); uj += k }
      while (ug < glen) { const k = fs.readSync(fd, gbuf, ug, glen - ug, null); assert(k > 0); ug += k }
      const r = JSON.parse(jbuf.toString('utf8'))
      const raw = zlib.gunzipSync(gbuf)
      assert.equal(digest(raw), r.sha)
      yield { r, raw }
    }
  } finally {
    fs.closeSync(fd)
  }
}

function* iterShardedRecords(tagDir) {
  const meta = readJSON(path.join(tagDir, 'shards.json'))
  const rawHasher = crypto.createHash('sha256')
  let totalBytes = 0
  for (const partName of meta.parts) {
    const partBuf = zlib.gunzipSync(fs.readFileSync(path.join(tagDir, partName)))
    rawHasher.update(partBuf)
    totalBytes += partBuf.length
    let off = 0
    while (off < partBuf.length) {
      const jlen = partBuf.readUInt32LE(off)
      const glen = partBuf.readUInt32LE(off + 4)
      off += 8
      const r = JSON.parse(partBuf.subarray(off, off + jlen).toString('utf8'))
      off += jlen
      const raw = zlib.gunzipSync(partBuf.subarray(off, off + glen))
      off += glen
      assert.equal(digest(raw), r.sha)
      yield { r, raw }
    }
  }
  assert.equal(totalBytes, meta.uncompressed_bytes)
  const hex = rawHasher.digest('hex')
  assert.equal(hex, meta.uncompressed_sha256)
  assert.equal(hex, fs.readFileSync('order_audit/atlas.sha', 'ascii').trim())
}

function processDataset(tag, expected, orderTable = null, maxKnots = null) {
  const db = readJSON(tag + '/knots.json')
  const tab = fs.readFileSync(tag + '/atlas.tsv', 'utf8').trimEnd().split(/\r?\n/)
  const hasShards = fs.existsSync(tag + '/shards.json')
  const recIter = hasShards ? iterShardedRecords(tag) : iterPlainRecords(tag + '/proofs.bin')
  const stats = {}
  let count = 0, bad = 0, ribbons = 0
  for (const [name, v] of Object.entries(db)) {
    if (maxKnots !== null && count >= maxKnots) break
    const n = v.pd.length
    const line = [name, n, tag]
    let kill = 0
    if (v.band) ribbons++
    for (const s of [0, 1]) {
      const step = recIter.next()
      assert(!step.done)
      const { r, raw } = step.value
      assert.equal(r.tag, name + '_' + s)
      if (orderTable) assert.deepEqual(scanOrder(raw), orderTable.get(r.tag))
      const { neg } = diagram(v, r, s)
      const q = r.result
      verify(raw, n, neg, q, r.cert)
      if (v.expect && v.expect[s] !== null) assert.equal(q.delta, v.expect[s])
      if (q.delta !== 1) kill = 1
      line.push(q.r, q.gcd_e, q.delta, q.target, q.rank_sq_w)
      const key = [n, q.r, q.delta].join('/')
      stats[key] = (stats[key] || 0) + 1
    }
    line.push(kill)
    bad += kill
    assert.equal(tab[++count], line.join('\t'))
    if (count % 500 === 0) console.log(`verified ${tag}: ${count}/${expected}`)
  }
  if (maxKnots === null) {
    assert.equal(count, expected)
    assert.equal(count + 1, tab.length)
    assert(recIter.next().done)
  }
  if (tag === 'ctrl') assert(ribbons >= 10 && bad === 2)
  if (tag === 'all' && maxKnots === null) assert.equal(bad, 0)
  console.log(tag, count, 'knots', 2 * count, 'hands', bad, 'blocked', stats)
}

verifyManifest()
scope()
const orderTable = loadOrderTable()
processDataset('ctrl', 16)
processDataset('reference', 139)
checkReference()
verifyOrderSensitive(orderTable)
processDataset('all', 5184, orderTable, quick ? 50 : null)
console.log(`PASS Node 01_grlj_delta_5184_census [${quick ? 'QUICK' : 'FULL'}].`)
