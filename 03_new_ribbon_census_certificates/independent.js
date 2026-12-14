/* Ribbon Surgeon - independent certificate checker (browser).
 *
 * This file is a port of python/verify_certificate.py.  It uses
 * NO code of the game engine: it has its own PD parser, its own
 * planarity test, its own canonical form and its own surgery
 * routine (ports held in maps, as in the Python file, not in the
 * engine's Builder).  The button "Verify Certificate
 * Independently" runs this checker on the exported JSON text.
 *
 * A PASS means: starting from the PD code in the certificate,
 * every step is a pass move (an isotopy), a fission band or a
 * connected sum with a listed summand, every written diagram is
 * the true result of its step, and the last diagram is an unlink
 * with (number of bands + 1) components and no crossings.
 */
(function (g) {
  'use strict';
  var RS = g.RibbonSurgeon = g.RibbonSurgeon || {};
  var FORMAT = 'ribbon-surgeon-certificate';
  var VERSION = 1;

  function Reject(msg) { this.message = msg; }

  function need(cond, msg) {
    if (!cond) { throw new Reject(msg); }
  }

  function isInt(x) {
    return typeof x === 'number' && isFinite(x) &&
      Math.floor(x) === x;
  }

  function isList(x, len) {
    return Array.isArray(x) && (len === undefined ||
      x.length === len);
  }

  /* ---------------- diagrams ---------------- */

  function parsePD(pd) {
    need(isList(pd), 'PD code must be a list');
    var adj = [];
    var first = new Map();
    var c;
    for (c = 0; c < 4 * pd.length; c++) { adj.push(-1); }
    for (c = 0; c < pd.length; c++) {
      need(isList(pd[c], 4),
        'PD crossing ' + c + ' must have 4 labels');
      for (var s = 0; s < 4; s++) {
        var lab = pd[c][s];
        need(isInt(lab), 'PD labels must be integers');
        var h = 4 * c + s;
        if (!first.has(lab)) {
          first.set(lab, h);
        } else {
          var o = first.get(lab);
          need(o !== null, 'PD label ' + lab +
            ' occurs three times');
          adj[h] = o;
          adj[o] = h;
          first.set(lab, null);
        }
      }
    }
    first.forEach(function (o, lab) {
      need(o === null, 'PD label ' + lab + ' occurs only once');
    });
    return adj;
  }

  function pieces(adj) {
    var n = adj.length / 4;
    var seen = [];
    var out = [];
    var c;
    for (c = 0; c < n; c++) { seen.push(false); }
    for (c = 0; c < n; c++) {
      if (seen[c]) { continue; }
      seen[c] = true;
      var mem = [c];
      for (var i = 0; i < mem.length; i++) {
        for (var s = 0; s < 4; s++) {
          var d = Math.floor(adj[4 * mem[i] + s] / 4);
          if (!seen[d]) {
            seen[d] = true;
            mem.push(d);
          }
        }
      }
      out.push(mem);
    }
    return out;
  }

  /* Involution without fixed points, every piece planar. */
  function checkDiagram(adj) {
    var m = adj.length;
    var h;
    for (h = 0; h < m; h++) {
      var a = adj[h];
      need(isInt(a) && a >= 0 && a < m && a !== h &&
        adj[a] === h, 'diagram is not 4-valent at dart ' + h);
    }
    var face = [];
    var nfaces = 0;
    for (h = 0; h < m; h++) { face.push(-1); }
    for (h = 0; h < m; h++) {
      if (face[h] >= 0) { continue; }
      var q = h;
      while (face[q] < 0) {
        face[q] = nfaces;
        var b = adj[q];
        q = (b - b % 4) + (b + 3) % 4;
      }
      nfaces++;
    }
    var ps = pieces(adj);
    for (var i = 0; i < ps.length; i++) {
      var fs = new Set();
      for (var j = 0; j < ps[i].length; j++) {
        for (var s = 0; s < 4; s++) {
          fs.add(face[4 * ps[i][j] + s]);
        }
      }
      /* Euler: V - E + F = 2 with E = 2 V */
      need(fs.size === ps[i].length + 2,
        'diagram is not planar');
    }
  }

  function countComponents(adj) {
    var m = adj.length;
    var seen = [];
    var count = 0;
    var h;
    for (h = 0; h < m; h++) { seen.push(false); }
    for (h = 0; h < m; h++) {
      if (seen[h]) { continue; }
      count++;
      var q = h;
      while (!seen[q]) {
        seen[q] = true;
        var a = adj[q];
        seen[a] = true;
        q = a ^ 2;
      }
    }
    return count;
  }

  function lexLess(x, y) {
    for (var i = 0; i < x.length; i++) {
      if (x[i] !== y[i]) { return x[i] < y[i]; }
    }
    return false;
  }

  /* Canonical string of the unoriented diagram on the oriented
   * sphere: smallest breadth-first code over all roots and both
   * half turns of the root.  Mirror images differ. */
  function canonical(adj, loops) {
    var n = adj.length / 4;
    var out = [];
    var ps = pieces(adj);
    for (var p = 0; p < ps.length; p++) {
      var mem = ps[p];
      var best = null;
      for (var r = 0; r < mem.length; r++) {
        for (var r0 = 0; r0 < 4; r0 += 2) {
          var idx = new Map();
          var rot = new Map();
          var order = [mem[r]];
          var code = [];
          idx.set(mem[r], 0);
          rot.set(mem[r], r0);
          for (var i = 0; i < order.length; i++) {
            var c = order[i];
            for (var t = 0; t < 4; t++) {
              var a = adj[4 * c + (t + rot.get(c)) % 4];
              var c2 = Math.floor(a / 4);
              var s2 = a % 4;
              if (!idx.has(c2)) {
                idx.set(c2, order.length);
                rot.set(c2, s2 & 2);
                order.push(c2);
              }
              code.push(4 * idx.get(c2) +
                (s2 - rot.get(c2) + 4) % 4);
            }
          }
          if (best === null || lexLess(code, best)) {
            best = code;
          }
        }
      }
      out.push(best.join(','));
    }
    out.sort();
    return out.join(';') + '|L' + loops;
  }

  /* ---------------- surgery ---------------- */

  function Surgery(adj) {
    this.old = adj;
    this.n0 = adj.length / 4;
    this.partner = new Map();
    for (var h = 0; h < adj.length; h++) {
      this.partner.set(h, adj[h]);
    }
    this.inside = new Map();
    this.removed = new Set();
    this.added = 0;
    this.anchors = 0;
    this.points = new Map();
  }

  Surgery.prototype.newCrossing = function () {
    var base = 4 * (this.n0 + this.added);
    this.added++;
    return base;
  };

  /* An anchor has four ports, written as negative numbers; ports
   * 0-1 and 2-3 are joined inside it. */
  Surgery.prototype.anchor = function () {
    var k = this.anchors++;
    var p = [];
    for (var i = 0; i < 4; i++) { p.push(-(4 * k + i) - 2); }
    this.inside.set(p[0], p[1]);
    this.inside.set(p[1], p[0]);
    this.inside.set(p[2], p[3]);
    this.inside.set(p[3], p[2]);
    return p;
  };

  Surgery.prototype.remove = function (c, keep) {
    this.removed.add(c);
    this.inside.set(4 * c + keep, 4 * c + keep + 2);
    this.inside.set(4 * c + keep + 2, 4 * c + keep);
  };

  Surgery.prototype.glue = function (p, q) {
    this.partner.set(p, q);
    this.partner.set(q, p);
  };

  Surgery.prototype.point = function (d, rank, portD, portA) {
    need(isInt(rank), 'rank must be an integer');
    var a = this.old[d];
    var e = Math.min(d, a);
    if (!this.points.has(e)) { this.points.set(e, []); }
    this.points.get(e).push(d === e ? [rank, portD, portA]
      : [rank, portA, portD]);
  };

  Surgery.prototype.isLive = function (p) {
    return p !== undefined && p >= 0 &&
      !this.removed.has(Math.floor(p / 4));
  };

  Surgery.prototype.finish = function (loops) {
    var self = this;
    this.points.forEach(function (items, e) {
      items.sort(function (x, y) { return x[0] - y[0]; });
      var prev = e;
      for (var i = 0; i < items.length; i++) {
        need(i === 0 || items[i][0] !== items[i - 1][0],
          'two points share a rank on one edge');
        self.glue(prev, items[i][1]);
        prev = items[i][2];
      }
      self.glue(prev, self.old[e]);
    });
    var total = this.n0 + this.added;
    var newIndex = new Map();
    var c;
    for (c = 0; c < total; c++) {
      if (!this.removed.has(c)) { newIndex.set(c, newIndex.size); }
    }
    var adj = [];
    for (c = 0; c < 4 * newIndex.size; c++) { adj.push(-1); }
    var used = new Set();
    var limit = 8 * total + 8;
    newIndex.forEach(function (ni, cc) {
      for (var s = 0; s < 4; s++) {
        var q = self.partner.get(4 * cc + s);
        var steps = 0;
        while (!self.isLive(q)) {
          need(q !== undefined && self.inside.has(q),
            'a strand end is left open');
          used.add(q);
          q = self.inside.get(q);
          used.add(q);
          q = self.partner.get(q);
          need(++steps <= limit, 'gluing loops');
        }
        adj[4 * ni + s] = 4 * newIndex.get(Math.floor(q / 4)) +
          q % 4;
      }
    });
    this.inside.forEach(function (unused, p) {
      if (used.has(p) || !self.partner.has(p)) { return; }
      var q = p;
      var steps = 0;
      while (!used.has(q)) {
        need(q !== undefined && self.inside.has(q),
          'a closed strand is broken');
        used.add(q);
        q = self.inside.get(q);
        used.add(q);
        q = self.partner.get(q);
        need(++steps <= limit, 'gluing loops');
      }
      loops++;
    });
    return { adj: adj, loops: loops };
  };

  function checkDart(adj, h, what) {
    need(isInt(h) && h >= 0 && h < adj.length,
      what + ' is not a dart of the diagram');
  }

  function facesOf(adj) {
    var fof = new Int32Array(adj.length).fill(-1);
    var nf = 0;
    for (var h = 0; h < adj.length; h++) {
      if (fof[h] >= 0) { continue; }
      var g = h;
      while (fof[g] < 0) {
        fof[g] = nf;
        var j = adj[g];
        g = (j & ~3) + ((j + 3) & 3);
      }
      nf++;
    }
    return { faceOf: fof, count: nf };
  }

  function piecesOf(adj) {
    var n = adj.length >> 2;
    var pof = new Int32Array(n).fill(-1);
    var np = 0;
    var q = [];
    for (var c = 0; c < n; c++) {
      if (pof[c] >= 0) { continue; }
      pof[c] = np;
      q.push(c);
      while (q.length) {
        var u = q.pop();
        for (var s = 0; s < 4; s++) {
          var v = adj[4 * u + s] >> 2;
          if (pof[v] < 0) {
            pof[v] = np;
            q.push(v);
          }
        }
      }
      np++;
    }
    return { pieceOf: pof, count: np };
  }

  function checkBandCenterline(adj, st) {
    var n = adj.length >> 2;
    var items = [st.start].concat(st.cross, [st.end]);
    var rot = [];
    var i;
    for (i = 0; i < n; i++) {
      rot.push([4 * i, 4 * i + 1, 4 * i + 2, 4 * i + 3]);
    }
    var total = adj.length + 4 * items.length;
    var mate = new Int32Array(total).fill(-1);
    function glue(x, y) {
      mate[x] = y;
      mate[y] = x;
    }
    var used = new Map();
    var prev = -1;
    for (i = 0; i < items.length; i++) {
      var it = items[i];
      need(isList(it) && it.length >= 2, 'bad band route entry');
      var h = it[0];
      var rk = it[1];
      checkDart(adj, h, 'band route');
      need(isInt(rk), 'band rank must be an integer');
      var k = rot.length;
      var qb = 4 * k;
      var seq;
      if (i === 0) {
        seq = [qb, qb + 2, qb + 3];
        prev = qb + 3;
      } else if (i === items.length - 1) {
        seq = [qb, qb + 1, qb + 2];
        glue(prev, qb + 1);
      } else {
        seq = [qb, qb + 1, qb + 2, qb + 3];
        glue(prev, qb + 3);
        prev = qb + 1;
      }
      rot.push(seq);
      var ah = adj[h];
      var e = h < ah ? h : ah;
      if (!used.has(e)) { used.set(e, []); }
      used.get(e).push({
        rank: rk,
        tail: h === e ? qb : qb + 2,
        head: h === e ? qb + 2 : qb
      });
    }
    for (var d0 = 0; d0 < adj.length; d0++) {
      var y = adj[d0];
      if (y < d0) { continue; }
      var evs = used.get(d0);
      if (!evs) {
        glue(d0, y);
        continue;
      }
      evs.sort(function (a, b) { return a.rank - b.rank; });
      var p = d0;
      for (i = 0; i < evs.length; i++) {
        need(i === 0 || evs[i].rank !== evs[i - 1].rank,
          'two points share a rank on one edge');
        glue(p, evs[i].tail);
        p = evs[i].head;
      }
      glue(p, y);
    }
    var turn = new Int32Array(total).fill(-1);
    var active = 0;
    for (i = 0; i < rot.length; i++) {
      var s = rot[i];
      active += s.length;
      for (var j = 0; j < s.length; j++) {
        turn[s[j]] = s[(j + s.length - 1) % s.length];
      }
    }
    var seen = new Uint8Array(total);
    var f = 0;
    for (i = 0; i < total; i++) {
      if (turn[i] < 0 || seen[i]) { continue; }
      f++;
      var cur = i;
      while (!seen[cur]) {
        seen[cur] = 1;
        cur = turn[mate[cur]];
      }
    }
    var seenV = new Uint8Array(rot.length);
    var pcs = 0;
    var qv = [];
    for (i = 0; i < rot.length; i++) {
      if (seenV[i]) { continue; }
      pcs++;
      seenV[i] = 1;
      qv.push(i);
      while (qv.length) {
        var u = rot[qv.pop()];
        for (j = 0; j < u.length; j++) {
          var v2 = mate[u[j]] >> 2;
          if (!seenV[v2]) {
            seenV[v2] = 1;
            qv.push(v2);
          }
        }
      }
    }
    need(rot.length - (active >> 1) + f === 2 * pcs,
      'band centerline is not planar in the projection');
  }

  function checkRerouteRegions(adj, h0, k, cross, far) {
    var fc = facesOf(adj);
    var pc = piecesOf(adj);
    var par = new Int32Array(fc.count);
    var ppar = new Int32Array(pc.count);
    var i;
    for (i = 0; i < fc.count; i++) { par[i] = i; }
    for (i = 0; i < pc.count; i++) { ppar[i] = i; }
    function find(x) {
      while (par[x] !== x) {
        par[x] = par[par[x]];
        x = par[x];
      }
      return x;
    }
    function union(a, b) {
      a = find(a);
      b = find(b);
      if (a !== b) { par[a] = b; }
    }
    function pfind(x) {
      while (ppar[x] !== x) {
        ppar[x] = ppar[ppar[x]];
        x = ppar[x];
      }
      return x;
    }
    union(fc.faceOf[h0], fc.faceOf[adj[h0]]);
    var t = adj[h0];
    for (i = 0; i < k; i++) {
      var o = t ^ 2;
      union(fc.faceOf[o], fc.faceOf[adj[o]]);
      t = adj[o];
    }
    var cur = find(fc.faceOf[h0]);
    var curP = pfind(pc.pieceOf[h0 >> 2]);
    for (i = 0; i < cross.length; i++) {
      var it = cross[i];
      need(isList(it, 2), 'bad reroute crossing entry');
      var d = it[0];
      checkDart(adj, d, 'reroute crossing');
      need(isInt(it[1]), 'reroute rank must be an integer');
      var dp = pfind(pc.pieceOf[d >> 2]);
      if (dp === curP) {
        need(find(fc.faceOf[d]) === cur,
          'reroute does not follow faces of the projection');
      } else {
        union(cur, fc.faceOf[d]);
        ppar[dp] = curP;
      }
      cur = find(fc.faceOf[adj[d]]);
    }
    if (pfind(pc.pieceOf[far >> 2]) === curP) {
      need(find(fc.faceOf[far]) === cur,
        'reroute end does not reach the target face');
    }
  }

  /* Template of spherogram's add_one_band (Dunfield-Gong). */
  function applyBand(adj, loops, st) {
    var start = st.start;
    var end = st.end;
    need(isList(start, 2) && isList(end, 2),
      'band needs start and end');
    var twist = st.twist;
    need(isInt(twist), 'band twist must be an integer');
    need(isList(st.cross), 'band needs a cross list');
    checkDart(adj, start[0], 'band start');
    checkDart(adj, end[0], 'band end');
    for (var ci = 0; ci < st.cross.length; ci++) {
      var cit = st.cross[ci];
      need(isList(cit, 3) && typeof cit[2] === 'boolean',
        'bad band crossing entry');
      checkDart(adj, cit[0], 'band crossing');
    }
    checkBandCenterline(adj, st);
    var sg = new Surgery(adj);
    var a = sg.anchor();
    sg.point(start[0], start[1], a[0], a[2]);
    var up = a[1];
    var lo = a[3];
    var i;
    var e;
    for (i = 0; i < Math.abs(twist); i++) {
      e = sg.newCrossing();
      if (twist > 0) {
        sg.glue(up, e + 3);
        sg.glue(lo, e);
        up = e + 2;
        lo = e + 1;
      } else {
        sg.glue(up, e + 2);
        sg.glue(lo, e + 3);
        up = e + 1;
        lo = e;
      }
    }
    for (i = 0; i < st.cross.length; i++) {
      var it = st.cross[i];
      need(isList(it, 3) && typeof it[2] === 'boolean',
        'bad band crossing entry');
      checkDart(adj, it[0], 'band crossing');
      var b = sg.newCrossing();
      var c = sg.newCrossing();
      if (it[2]) {
        sg.glue(c + 2, b);
        sg.point(it[0], it[1], c, b + 2);
        sg.glue(up, b + 3);
        sg.glue(lo, c + 3);
        up = b + 1;
        lo = c + 1;
      } else {
        sg.glue(c + 3, b + 1);
        sg.point(it[0], it[1], c + 1, b + 3);
        sg.glue(up, b);
        sg.glue(lo, c);
        up = b + 2;
        lo = c + 2;
      }
    }
    var w = sg.anchor();
    sg.point(end[0], end[1], w[0], w[2]);
    sg.glue(up, w[1]);
    sg.glue(lo, w[3]);
    return sg.finish(loops);
  }

  function applyReroute(adj, loops, st) {
    var h0 = st.h0;
    var k = st.k;
    var over = st.over;
    var cross = st.cross;
    checkDart(adj, h0, 'reroute start');
    need(isInt(k) && k >= 0 && k <= adj.length / 4,
      'bad run length');
    need(typeof over === 'boolean',
      'reroute needs over true/false');
    need(isList(cross), 'reroute needs a cross list');
    var kind = over ? 1 : 0;
    var run = new Set();
    var sg = new Surgery(adj);
    var t = adj[h0];
    var lastOut = -1;
    var i;
    for (i = 0; i < k; i++) {
      need(t % 2 === kind, 'run is not all over or all under');
      need(!run.has(t), 'run passes a crossing twice');
      run.add(t);
      lastOut = t ^ 2;
      run.add(lastOut);
      sg.remove(Math.floor(t / 4), over ? 0 : 1);
      t = adj[lastOut];
    }
    var far = t;
    if (k > 0 && lastOut === h0) {
      /* a whole component above (below) everything else */
      need(cross.length === 0, 'a free circle needs no route');
      return sg.finish(loops + 1);
    }
    checkRerouteRegions(adj, h0, k, cross, far);
    var prev = h0;
    for (i = 0; i < cross.length; i++) {
      var it = cross[i];
      need(isList(it, 2), 'bad reroute crossing entry');
      var d = it[0];
      checkDart(adj, d, 'reroute crossing');
      var o = adj[d];
      need(!(run.has(d) || run.has(o) || d === h0 || o === h0 ||
        d === far || o === far),
        'route may not cross the moving strand');
      var c = sg.newCrossing();
      if (over) {
        sg.point(d, it[1], c, c + 2);
        sg.glue(prev, c + 3);
        prev = c + 1;
      } else {
        sg.point(d, it[1], c + 1, c + 3);
        sg.glue(prev, c);
        prev = c + 2;
      }
    }
    sg.glue(prev, far);
    return sg.finish(loops);
  }

  function applyConnectSum(adj, sadj, x, y) {
    checkDart(adj, x, 'connect_sum position');
    checkDart(sadj, y, 'connect_sum summand position');
    var off = adj.length;
    var out = adj.slice();
    for (var i = 0; i < sadj.length; i++) {
      out.push(sadj[i] + off);
    }
    var x2 = adj[x];
    var y2 = sadj[y];
    out[x] = y + off;
    out[y + off] = x;
    out[x2] = y2 + off;
    out[y2 + off] = x2;
    return out;
  }

  /* ---------------- certificates ---------------- */

  function isObj(x) {
    return x !== null && typeof x === 'object' &&
      !Array.isArray(x);
  }

  function knotDiagram(pd, what) {
    var adj = parsePD(pd);
    need(adj.length > 0, what + ' has no crossings');
    checkDiagram(adj);
    need(countComponents(adj) === 1, what + ' is not a knot');
    return adj;
  }

  function runChain(cert, sadjs) {
    need(isObj(cert.knot), 'certificate has no knot');
    var adj = knotDiagram(cert.knot.pd, 'the knot diagram');
    var loops = 0;
    var steps = cert.steps;
    need(isList(steps), 'certificate has no steps');
    var bands = 0;
    var isotopies = 0;
    var used = [];
    var firstSum = null;
    for (var i = 0; i < steps.length; i++) {
      var st = steps[i];
      need(isObj(st), 'step ' + i + ' is malformed');
      var op = st.op;
      var comps = countComponents(adj) + loops;
      var claimed;
      var cl;
      try {
        var res;
        var gain = 0;
        if (op === 'band') {
          res = applyBand(adj, loops, st);
          gain = 1;
          bands++;
        } else if (op === 'reroute') {
          res = applyReroute(adj, loops, st);
          isotopies++;
        } else if (op === 'connect_sum') {
          need(bands === 0 && comps === 1 && loops === 0,
            'connect_sum is only allowed on a knot');
          var j = st.summand;
          need(isInt(j) && j >= 0 && j < sadjs.length,
            'unknown summand');
          need(used.indexOf(j) < 0, 'summand used twice');
          used.push(j);
          res = { adj: applyConnectSum(adj, sadjs[j], st.at,
            st.summand_at), loops: 0 };
          if (firstSum === null) {
            firstSum = [i, st.at, st.summand_at];
          }
        } else {
          throw new Reject('unknown step type ' + op);
        }
        checkDiagram(res.adj);
        need(countComponents(res.adj) + res.loops ===
          comps + gain,
          'wrong number of components after the move');
        claimed = parsePD(st.pd);
        checkDiagram(claimed);
        cl = st.loops;
        need(isInt(cl) && cl === res.loops,
          'wrong number of free loops written down');
        need(canonical(res.adj, res.loops) ===
          canonical(claimed, cl),
          'the diagram written down is not the result');
      } catch (e) {
        if (e instanceof Reject) {
          throw new Reject('step ' + (i + 1) + ' (' + op + '): ' +
            e.message);
        }
        throw e;
      }
      adj = claimed;
      loops = cl;
    }
    need(used.length === sadjs.length,
      'not every summand was attached');
    need(adj.length === 0,
      'the last diagram still has crossings');
    need(loops === bands + 1, 'the last diagram is not a ' +
      (bands + 1) + '-component unlink');
    var fin = cert.final;
    if (fin !== undefined && fin !== null) {
      need(typeof fin === 'object' && fin.crossings === 0 &&
        fin.bands === bands && fin.components === bands + 1 &&
        fin.solved === true,
        'the summary block does not match the steps');
    }
    return { bands: bands, isotopies: isotopies,
      firstSum: firstSum, steps: steps.length };
  }

  function checkHeader(cert) {
    need(isObj(cert), 'certificate must be an object');
    need(cert.format === FORMAT, 'unknown format');
    need(cert.version === VERSION, 'unknown version');
  }

  function summandList(cert) {
    var sm = cert.summands === undefined ? [] : cert.summands;
    need(isList(sm), 'summands must be a list');
    var out = [];
    for (var i = 0; i < sm.length; i++) {
      need(isObj(sm[i]), 'malformed summand');
      out.push(knotDiagram(sm[i].pd, 'a summand'));
    }
    return { list: sm, adjs: out };
  }

  function samePD(a, b) {
    return JSON.stringify(a) === JSON.stringify(b);
  }

  /* The connected sum of the summands must be ribbon for every
   * way of orienting them. */
  function checkSummandProofs(sm, proofs) {
    var p;
    if (sm.length === 1) {
      need(proofs.length === 1, 'need one summand proof');
      p = proofs[0];
      checkHeader(p);
      need(p.claim === 'ribbon', 'summand proof claim');
      need(isObj(p.knot) && samePD(p.knot.pd, sm[0].pd),
        'summand proof is about another diagram');
      runChain(p, []);
      return;
    }
    need(proofs.length === 2, 'need two summand proofs');
    var firsts = [];
    for (var i = 0; i < 2; i++) {
      p = proofs[i];
      checkHeader(p);
      need(p.claim === 'sum_is_ribbon', 'summand proof claim');
      need(isObj(p.knot) && samePD(p.knot.pd, sm[0].pd),
        'summand proof is about another diagram');
      var ps = summandList(p);
      need(ps.list.length === 1 &&
        samePD(ps.list[0].pd, sm[1].pd),
        'summand proof uses another summand');
      var st = runChain(p, ps.adjs);
      need(st.firstSum !== null && st.firstSum[0] === 0,
        'summand proof must start with the connected sum');
      firsts.push(st.firstSum);
    }
    var s2 = parsePD(sm[1].pd);
    need(firsts[0][1] === firsts[1][1] &&
      s2[firsts[0][2]] === firsts[1][2],
      'the two summand proofs must glue the summand in the ' +
      'two opposite ways');
  }

  /* lookup(name) returns the dataset PD code of a knot, or null.
   * Returns { ok: true, claim, name, bands, isotopies, steps,
   * bound } or { ok: false, reason }. */
  function verify(cert, lookup, allowUnlisted) {
    try {
      checkHeader(cert);
      var claim = cert.claim;
      need(claim === 'ribbon' || claim === 'smoothly_slice' ||
        claim === 'sum_is_ribbon', 'unknown claim');
      need(isObj(cert.knot), 'certificate has no knot');
      var name = cert.knot.name;
      var sm = summandList(cert);
      if (claim === 'ribbon') {
        need(sm.list.length === 0,
          'a ribbon certificate has no summands');
      } else {
        need(sm.list.length === 1 || sm.list.length === 2,
          'one or two summands are supported');
      }
      var stats = runChain(cert, sm.adjs);
      var bound = null;
      if (claim !== 'sum_is_ribbon') {
        var ref = lookup ? lookup(name) : null;
        if (ref) {
          need(canonical(parsePD(cert.knot.pd), 0) ===
            canonical(parsePD(ref), 0),
            'the diagram is not the dataset diagram of ' + name);
          bound = 'dataset';
        } else {
          need(allowUnlisted, 'knot name ' + name +
            ' is not in the dataset');
          bound = 'unlisted';
        }
      }
      if (claim === 'smoothly_slice') {
        need(isList(cert.summand_proofs),
          'summand proofs missing');
        checkSummandProofs(sm.list, cert.summand_proofs);
      }
      return { ok: true, claim: claim, name: name,
        bands: stats.bands, isotopies: stats.isotopies,
        steps: stats.steps, bound: bound };
    } catch (e) {
      if (e instanceof Reject) {
        return { ok: false, reason: e.message };
      }
      return { ok: false, reason: 'malformed certificate (' +
        String(e && e.message ? e.message : e) + ')' };
    }
  }

  RS.independent = {
    verify: verify,
    canonical: canonical,
    parsePD: parsePD
  };
  if (typeof module !== 'undefined' && module.exports) {
    module.exports = RS.independent;
  }
})(typeof globalThis !== 'undefined' ? globalThis
  : (typeof self !== 'undefined' ? self : this));
