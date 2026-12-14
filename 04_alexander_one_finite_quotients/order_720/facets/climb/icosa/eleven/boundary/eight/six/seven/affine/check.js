'use strict';
const fs = require('node:fs');
const ok = require('node:assert/strict');
const eq = (a,b) => ok.deepStrictEqual(a,b);
const range = n => Array.from({length:n},(_,j)=>j);
const total = a => a.reduce((x,y)=>x+y,0);
const mod = (a,p) => (a%p+p)%p;
const permutations = a => a.length ?
  a.flatMap(i=>permutations(a.filter(j=>j!==i))
    .map(t=>[i,...t])) : [[]];
const S = permutations(range(5));
const inverse = a => a.map((_,i)=>a.indexOf(i));
const mul = (a,b) => b.map(i=>a[i]);
const rank = new Map(S.map((g,i)=>[String(g),i]));
const id = range(5);
const five = new Set();
for (const a of S) {
  let cur = id;
  const group = [];
  do {
    group.push(rank.get(String(cur)));
    cur=mul(cur,a);
  } while (String(cur)!==String(id));
  if (group.length===5)
    five.add(group.sort((a,b)=>a-b).join(','));
}
const pad = a=>a.map(t=>String(t).padStart(3,'0')).join('');
const groups=[...five].map(s=>s.split(',').map(Number));
groups.sort((x,y)=>pad(x)<pad(y) ? -1 : 1);
eq(groups.length,6);
function six(a) {
  const ia=inverse(a);
  return groups.map(s=>{
    const h=rank.get(String(mul(mul(a,S[s[1]]),ia)));
    const k=groups.findIndex(z=>z.includes(h));
    ok(k>=0);
    return k;
  });
}

const [name,seq,g,proofs]=JSON.parse(fs.readFileSync('roots.json'));
eq(name,'19nh_058143533');
const n=seq.length;
eq(n,19);
const rel=seq.map((t,i)=>{
  const j=(i+1)%n;
  return t>0?[i,t-1,j]:[j,-t-1,i];
});

function dimension(rows,p) {
  const work=rows.map(v=>v.map(x=>mod(x,p)));
  let h=0;
  for (let j=0;j<work[0].length;j++) {
    const i=work.findIndex((r,k)=>k>=h && r[j]);
    if (i<0) continue;
    [work[h],work[i]]=[work[i],work[h]];
    const x=work[h];
    for (let k=h+1;k<work.length;k++) {
      const z=work[k], c=z[j];
      if (!c) continue;
      for (let u=j;u<z.length;u++)
        z[u]=mod(x[j]*z[u]-c*x[u],p);
    }
    h++;
  }
  return h;
}

function subgroup(P,p,s,values) {
  const d=P[0].length;
  // Eliminate coordinate zero of each sum-zero vector.
  const z=d-1;
  const rows=[];
  function put(a,i,k,v) {
    if (k) a[i*z+k-1]+=v;
    else for (let h=0;h<z;h++) a[i*z+h]-=v;
  }
  for (const [x,b,y] of rel) {
    eq(mul(P[b],P[x]),mul(P[y],P[b]));
    for (let i=1;i<d;i++) {
      const r=Array(n*z).fill(0);
      put(r,y,i,1);
      put(r,x,P[b].indexOf(i),-s);
      put(r,b,i,-1);
      put(r,b,P[y].indexOf(i),s);
      rows.push(r);
    }
  }
  const check=v=>{
    const f=v.flatMap(a=>{
      eq(a.length,d);
      eq(mod(total(a),p),0);
      return a.slice(1);
    });
    eq(f.length,n*z);
    for (const r of rows)
      eq(mod(total(r.map((t,i)=>t*f[i])),p),0);
    return f;
  };
  const base=range(z).map(j=>{
    const b=range(d).map(i=>Number(i===j+1)-Number(!i));
    return check(P.map(a=>inverse(a).map((k,i)=>b[i]-s*b[k])));
  });
  const B=dimension(base,p);
  const h=n*z-dimension(rows,p)-B;
  eq(h,p===2?2:1);
  eq(values.length,(p**h-1)/(p-1));
  const pre=[];
  for (const v of values) {
    const u=check(v);
    eq(dimension([...base,u],p),B+1);
    for (const w of pre) eq(dimension([...base,u,w],p),B+2);
    pre.push(u);
    let t=range(d).fill(0), f=range(d), sign=1;
    function letter(h) {
      const k=Math.abs(h)-1;
      let a=P[k], y=v[k];
      if (h<0) {
        y=a.map(i=>-s*y[i]);
        a=inverse(a);
      }
      const ia=inverse(a);
      t=t.map((_,i)=>mod(y[i]+s*t[ia[i]],p));
      f=mul(a,f);
      sign*=s;
    }
    const w=total(seq.map(Math.sign));
    for (let i=0;i<Math.abs(w);i++) letter(-Math.sign(w));
    for (const k of seq) letter(k);
    eq(t,Array(d).fill(0));
    eq(f,range(d));
    eq(sign,1);
  }
}

function root(P,v,c,p,q,proof) {
  const [shift,x,b]=proof;
  const r=q.length-1;
  const reduce=a=>a.map(t=>mod(t,p));
  const one=Array(r).fill(0);
  one[0]=1;
  const zero=Array(r).fill(0);
  const add=(a,b)=>reduce(a.map((t,i)=>t+b[i]));
  const scale=(a,k)=>reduce(a.map(t=>t*k));
  function step(a) {
    return reduce(a.map((_,j)=>(j?a[j-1]:0)-q[j]*a[r-1]));
  }
  function product(a,b) {
    let h=zero;
    for (let i=r-1;i>=0;i--) h=add(step(h),scale(a,b[i]));
    return h;
  }
  function power(a,k) {
    let f=one;
    while (k>0) {
      if (k%2) f=product(f,a);
      a=product(a,a);
      k=Math.floor(k/2);
    }
    return f;
  }
  eq(q,q.slice().reverse());
  eq(q[r],1);
  ok(p===257||p===31||p===7);
  ok(r===4||r===8);
  const X=step(one);
  eq(power(X,p**(r/2)+1),one);
  let a=X;
  for (let j=0;j<r/2;j++) a=power(a,p);
  // Every root satisfying a^(p^(r/2)+1)=1 that has degree
  // dividing r/2 is +/-1.  Exclude both by direct evaluation.
  eq(product(a,X),one);
  for (const e of [1,-1])
    ok(mod(q.reduceRight((s,k)=>s*e+k,0),p)!==0);

  const ord=k=>{
    let i=1,u=k;
    while (u!==1) {u=u*k%p; i++; ok(i<p);}
    return i;
  };
  const z=range(p).find(k=>k>1 && ord(k)===c);
  const d=P[0].length;
  const D=c===2?d:2*d;
  const w=P.map((a,i)=>range(D).map(h=>{
    const dest=a[h%d];
    const block=c===2?0:1-Math.floor(h/d);
    const exponent=mod(v[i][dest]*(block?-1:1),c);
    let val=1;
    for (let j=0;j<exponent;j++) val=val*z%p;
    return [dest+block*d,val];
  }));
  function compose(u,v) {
    return v.map(([i,k])=>[u[i][0],k*u[i][1]%p]);
  }
  const identity=range(D).map(i=>[i,1]);
  let cur=identity, period=0;
  do {
    cur=compose(w[n-1],cur);
    period++;
    ok(period<=120);
  } while (String(cur)!==String(identity));
  ok(dimension(range(r).map(i=>add(power(X,period+i),
    scale(power(X,i),-1))),p)===r);

  function apply(v,deriv) {
    const ret=[];
    for (const [j,[l,k,m]] of rel.entries()) {
      eq(compose(w[k],w[l]),compose(w[m],w[k]));
      if (!j) continue;
      const u=range(D).map(()=>zero);
      const at=(i,h)=>i===n-1?zero:v[i*D+h];
      for (let h=0;h<D;h++) {
        const [a,f]=w[k][h], [b,g]=w[m][h];
        u[a]=add(u[a],scale(at(l,h),-f));
        u[b]=add(u[b],scale(at(k,h),g));
      }
      for (let h=0;h<D;h++) {
        const b=add(at(m,h),scale(at(k,h),-1));
        ret.push(deriv?u[h]:add(b,step(u[h])));
      }
    }
    return ret;
  }
  const size=D*(n-1);
  eq(x.length,size);
  eq(b.length,size);
  ok(x[shift].some(t=>t!==0));
  eq(apply(x,false),range(size).map(()=>zero));
  const deriv=apply(x,true);
  for (let j=0;j<size;j++) {
    const v=b.map(row=>row[j]);
    const c=v[shift];
    v[shift]=zero;
    const ans=apply(v,false);
    for (let i=0;i<size;i++)
      eq(add(ans[i],product(deriv[i],c)),i===j?one:zero);
  }
  console.log('PASS Node root',p,q.join(','));
}
for (const tag of [0,2]) {
  const P=g.map(i=>tag?six(S[i]):S[i]);
  const c=tag?5:2,s=tag?-1:1;
  const rows=proofs.filter(t=>t[0]===tag);
  subgroup(P,c,s,rows.map(t=>t[2]));
  for (const [_,u,v,p,q,pack] of rows) root(P,v,c,p,q,pack);
}
