"use strict";
// Independent permutation and spin-lift control of the orbit tables.
const fs = require("node:fs");
const assert = require("node:assert/strict");
const P = 241;
const mod = a => ((a%P)+P)%P;
const seq = n => Array.from({length:n}, (_, i) => i);
const perms = (a) => a.length ?
  a.flatMap(k => perms(a.filter(x => k !== x)).map(t => [k,...t]))
  : [[]];
const G = perms(seq(5));
const rank = new Map(G.map((g,i) => [String(g),i]));
const mul = G.map(a => G.map(b => rank.get(String(b.map(x=>a[x])))));
const d = seq(4);
const mat = f => d.flatMap(i => d.map(j => mod(f(i,j))));
const dot = (x,y) => mat((i,j) =>
  d.reduce((s,k) => s+x[4*i+k]*y[4*k+j],0));
const scale = (a,n) => a.map(x=>mod(x*n));
const plus = (a,b) => a.map((x,i)=>mod(x+b[i]));
const I = mat((i,j) => Number(i===j));
const root = a => seq(P).find(x => mod(x*x-a)===0);
const inv = a => seq(P).find(x => mod(x*a)===1);
const i = root(-1);
const X = [0,1,1,0], Y = [0,i,-i,0], Z = [1,0,0,-1];
const tensor = (a,b) => mat((r,c) =>
  a[(r>>1)*2+(c>>1)]*b[(r&1)*2+(c&1)]);
const E = [tensor(X,[1,0,0,1]),tensor(Y,[1,0,0,1]),
           tensor(Z,X), tensor(Z,Y)];
const V = [];
let t = 0;
for (const j of d) {
  const w = root(1-t*t);
  const a = plus(scale(E[j],w),scale(E[(j+3)%4],t));
  assert.deepEqual(dot(a,a),I);
  t = -inv(2*w);
  V.push(a);
}
const lift = [I], todo = [0];
while (todo.length) {
  const k = todo.shift();
  for (const j of d) {
    const v = G[k].slice();
    [v[j],v[j+1]] = [v[j+1],v[j]];
    const u = rank.get(String(v));
    if (lift[u]) continue;
    lift[u] = dot(lift[k],V[j]);
    todo.push(u);
  }
}
assert.equal(lift.filter(Boolean).length,120);
const all = lift.concat(lift.map(a=>scale(a,-1)));
const ids = new Map(all.map((a,i)=>[String(a),i]));
assert.equal(ids.size,240);
const mult = all.map((a,i) => all.map((b,j) => {
  const k = ids.get(String(dot(a,b)));
  assert.equal(k%120,mul[i%120][j%120]);
  return k;
}));
const inverse = mult.map(r=>r.indexOf(0));
assert.ok(!inverse.includes(-1));
const conj = (a,b) => mult[mult[a][b]][inverse[a]];
const conjugations = G.map((a,i) =>
  G.map((b,j)=>conj(i,j)%120));
const compare = (a,b) => {
  for (let j=0;j<a.length;j++) if (a[j]!==b[j]) return a[j]-b[j];
  return 0;
};

function order(w) {
  const steps = [...new Set(w)];
  const seen = new Set([0]);
  for (const i of seen) {
    for (const k of steps) seen.add(mul[i][k]);
  }
  return seen.size;
}

function check(a,w,ans) {
  assert.equal(a.length,w.length);
  const z = [w[0]];
  for (const v of a) {
    const x = w[Math.abs(v)-1];
    const h = v>0 ? x:inverse[x];
    z.push(conj(h,z[z.length-1]));
  }
  assert.equal(z.pop(),w[0]);
  assert.deepEqual(z.map(x=>x%120),w);
  let h = 0;
  let framing = 0;
  for (let j=0;j<a.length;j++) {
    const v = a[j];
    const x = z[Math.abs(v)-1];
    const b = v>0 ? x:inverse[x];
    assert.equal(conj(b,z[j]),z[(j+1)%z.length]);
    h = mult[b][h];
    framing += Math.sign(v);
  }
  for (let j=0;j<Math.abs(framing);j++) {
    h = mult[h][framing<0 ? z[0]:inverse[z[0]]];
  }
  assert.equal(mult[h][z[0]],mult[z[0]][h]);
  assert.equal(order(w),ans[1]);
  for (const p of conjugations) {
    assert.ok(p[w[0]]>=w[0]);
    if (p[w[0]]===w[0])
      assert.ok(compare(w,w.map(x=>p[x]))<=0);
  }
  if (h%120) {
    assert.equal(ans[0],"longitude");
    assert.equal(ans[2],h%120);
  } else if (h) {
    assert.equal(ans[0],"central");
  } else {
    assert.ok(["prime","live","zero"].includes(ans[0]));
  }
}

const read = f => fs.readFileSync("out/"+f,"utf8").trim()
  .split(/\r?\n/);
const input = read("delta.in");
const rows = read("delta.s5.jsonl");
assert.equal(rows.length,5184);
assert.equal(input.length,5184);
let total = 0;
for (let j=0;j<input.length;j++) {
  const [k,n,...v] = input[j].split(" ");
  const [name,rowsHere] = JSON.parse(rows[j]);
  assert.equal(k,name);
  assert.equal(v.length,+n);
  const a = v.map(Number);
  for (const [w,r] of rowsHere) {
    check(a,w,r);
    total++;
  }
}
assert.equal(total,17907);
console.log("PASS independent spin and permutation products",total);
