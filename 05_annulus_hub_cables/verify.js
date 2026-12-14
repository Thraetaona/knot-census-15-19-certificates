'use strict'
const ok = require('node:assert/strict')
const fs = require('node:fs')
const z = require('node:zlib')
const eq = ok.deepEqual

// Check certificates without elimination or a dense matrix.
async function verify(prefix, p) {
  const rec = JSON.parse(fs.readFileSync(prefix+'.cert'))
  const {dims, entries, s} = rec
  eq(p, rec.p)
  ok([2, 3].includes(p) && Number.isInteger(s))
  const t = s-1
  const n = dims[0]+dims[1]
  const q = new Int32Array(n)
  const h = new Int8Array(n)
  const x = new Uint8Array(n)
  const w = new Uint8Array(n)
  const g = new Uint8Array(n)
  const ann = new Uint8Array(n)
  const count = [0, 0]
  let phase = -1, a = -1, b = -1, line = 0

  function fill(vec, pairs, level) {
    let last = -1
    for (const [i, value] of pairs) {
      ok(Number.isInteger(i) && last < i && i < n)
      eq(h[i], level)
      ok(Number.isInteger(value) && 0 < value && value < p)
      vec[i] = value
      last = i
    }
  }
  function accept(i, j, v) {
    if (line === 0) {
      eq([i, j, v], [n, entries, undefined])
    } else if (line <= n) {
      const k = line-1
      ok(i === 0 || i === -1)
      ok(j >= -2000 && j <= 2000)
      h[k] = i
      q[k] = j
      ++count[i+1]
      if (v) {
        eq(i, 0)
        ok(p === 2 ? v === 9 : [1, 2, 3, 6].includes(v))
        const f = +(p === 3 && v > 2)
        if (phase < 0) phase = f
        eq(phase, f)
        x[k] = p === 2 ? 1 : f ? v/3 : v
      } else eq(v, 0)
      if (line === n) {
        eq(count, dims)
        ok(phase >= 0)
        fill(w, rec.w, -1)
        fill(g, rec.g, 0)
        let ip = 0
        for (let l = 0; l < n; ++l) {
          if (g[l]) ok(q[l] <= t)
          ip = (ip+g[l]*x[l]) % p
        }
        eq(ip, 1)
      }
    } else {
      ok(a < i || (a === i && b < j))
      a = i
      b = j
      eq(h[i], -1)
      eq(h[j], 0)
      ok(q[i] <= q[j] && (q[j]-q[i]) % 2 === 0)
      ok(p === 2 ? v === 9 : v === 1 || v === 2)
      ann[i] = (ann[i]+v*g[j]) % p
      x[j] = (x[j]+v*w[i]) % p
    }
    ++line
  }
  let num = 0, sign = 1, col = 0, digits = 0
  const row = []
  const input = fs.createReadStream(prefix+'.out.gz')
  const src = input.pipe(z.createGunzip({chunkSize: 1 << 17}))
  for await (const bytes of src) {
    for (const ch of bytes) {
      if (ch >= 48 && ch <= 57) {
        num = 10*num+ch-48
        ++digits
      } else if (ch === 45 && !digits && sign > 0) {
        sign = -1
      } else {
        ok((ch === 32 || ch === 10) && digits && digits <= 12)
        row[col++] = sign*num
        num = digits = 0
        sign = 1
        if (ch === 10) {
          eq(col, line ? 3 : 2)
          accept(row[0], row[1], row[2])
          col = 0
        }
      }
    }
  }
  eq([line, col, digits, sign], [1+n+entries, 0, 0, 1])
  let best = Infinity
  for (let i = 0; i < n; ++i) {
    eq(ann[i], 0)
    if (x[i]) best = Math.min(best, q[i])
  }
  eq(best, t)
  return s
}

module.exports = verify
