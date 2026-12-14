'use strict'
const ok = require('node:assert/strict')
const eq = ok.deepEqual

function generator(pd, anchor) {
  const n = pd.length
  const next = x => x % (2*n)+1
  const signs = pd.map(([a, b, c, d]) => {
    eq(next(a), c)
    ok(next(b) === d || next(d) === b)
    return next(b) === d ? -1 : 1
  })
  const w = signs.reduce((x, y) => x+y)
  if (!anchor) {
    return pd.map((row, i) => {
      const neg = +(signs[i] < 0)
      return [row.map(v => v-1), [1, neg, 0, 1-neg]]
    })
  }
  ok(anchor > 0 && anchor <= 2*n)
  const result = []
  const twists = 2*Math.abs(w)
  let id = 4*n
  const legs = (edge, end) => {
    let u = (edge-1)*2
    if (edge === anchor && end && twists) u = 4*n+2*twists-2
    return [u, u+1]
  }
  let [x, y] = legs(anchor, false)
  for (let i = 0; i < twists; ++i) {
    const t = i % 2
    const r = id++, s = id++
    if (w > 0) result.push([[y, x, r, s], [t, 1-t, 1-t, t]])
    else result.push([[x, r, s, y], [1-t, 1-t, t, t]])
    x = r
    y = s
  }
  for (const [j, [a, b, c, d]] of pd.entries()) {
    const up = signs[j] < 0
    const left = legs(a, true)
    const right = legs(c, false)
    const low = legs(b, up)
    const high = legs(d, !up)
    if (up) {
      low.reverse()
      high.reverse()
    }
    const h = id++, k = id++, u = id++, v = id++
    result.push([[left[0], low[0], h, u], [1, 0, 0, 1]])
    result.push([[h, low[1], right[0], v], [1, 1, 0, 0]])
    result.push([[left[1], u, k, high[0]], [0, 0, 1, 1]])
    result.push([[k, v, right[1], high[1]], [0, 1, 1, 0]])
  }
  eq(result.length, 4*n+twists)
  eq(id, 2*result.length)
  return result
}

function graph(rows, ncomp) {
  const n = rows.length
  const ed = rows.flatMap(([x]) => x)
  const enter = rows.flatMap(([, t]) => t)
  const tail = Array(2*n).fill(-1)
  const head = tail.slice()
  const mates = Array(4*n).fill(-1)
  for (const [i, e] of ed.entries()) {
    const dest = enter[i] ? head : tail
    eq(dest[e], -1)
    eq(enter[i ^ 2]+enter[i], 1)
    dest[e] = i
  }
  for (let j = 0; j < 2*n; ++j) {
    const a = head[j], b = tail[j]
    ok(a >= 0 && b >= 0)
    mates[a] = b
    mates[b] = a
  }
  const seen = new Set()
  let faces = 0
  for (let i = 0; i < 4*n; ++i) {
    if (seen.has(i)) continue
    let j = i
    do {
      ok(!seen.has(j))
      seen.add(j)
      const k = mates[j]
      j = (k & ~3) | ((k+1) & 3)
    } while (j !== i)
    ++faces
  }
  eq(faces, n+2)
  const colors = Array(2*n).fill(-1)
  const labels = colors.slice()
  const sizes = []
  for (let j = 0; j < 2*n; ++j) {
    if (labels[j] >= 0) continue
    let i = j, k = 0
    do {
      eq(labels[i], -1)
      labels[i] = sizes.length
      i = ed[head[i] ^ 2]
      ++k
    } while (i !== j)
    sizes.push(k)
  }
  eq(sizes.length, ncomp)
  let lk = 0
  const neg = []
  const edges = colors.map(() => [])
  for (const [r, t] of rows) {
    const b = +(t[0] === t[1])
    neg.push(b)
    if (labels[r[0]] !== labels[r[1]]) lk += 1-2*b
    for (let i = 0; i < 4; ++i) {
      edges[r[i]].push([r[i ^ 2], 1], [r[i ^ (1+2*b)], 0])
    }
  }
  eq(lk, 0)
  const todo = [[0, 0]]
  while (todo.length) {
    const [i, c] = todo.pop()
    if (colors[i] !== -1) eq(colors[i], c)
    else {
      colors[i] = c
      for (const [x, a] of edges[i]) todo.push([x, a ^ c])
    }
  }
  ok(!colors.includes(-1))
  return {colors, neg, sizes}
}

function replay(pd, job) {
  const {order, anchor, crossings, width} = job
  const rows = generator(pd, anchor)
  const {colors, neg, sizes} = graph(rows, anchor ? 2 : 1)
  eq(sizes.sort((a, b) => a-b), job.sizes.slice().sort((a,b)=>a-b))
  eq(rows.length, crossings)
  eq(order.length, crossings)
  eq(new Set(order).size, crossings)
  let peak = 0
  const opened = new Set()
  const out = [crossings]
  for (const i of order) {
    for (const x of rows[i][0]) {
      if (!opened.delete(x)) opened.add(x)
      out.push(x)
    }
    peak = Math.max(peak, opened.size)
  }
  eq(opened.size, 0)
  eq(peak, width)
  return [...out, ...order.map(i => neg[i]), ...colors].join(' ')+'\n'
}

module.exports = {generator, graph, replay}
