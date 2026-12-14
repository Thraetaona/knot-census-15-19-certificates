#!/usr/bin/env python3
"""Independent verifier for Ribbon Surgeon proof certificates.

Standard library only.  This file shares no code with the game
engine (which is JavaScript); it re-derives every step from the
certificate text.

Usage::

    python verify_certificate.py CERT.json [--data DIR]
                                 [--allow-unlisted] [--quiet]

Exit status 0 means PASS, 1 means FAIL.

What a PASS proves
------------------
A certificate names a knot K, gives a planar diagram (PD code) of
it, and lists steps.  Every step is one of

* ``reroute``  an isotopy (pass move): a piece of one strand that
  passes over (or under) at all of its crossings is laid down
  again along another route, again over (or under) everything.
* ``band``     a fission band move: both ends of the band lie on
  one component, and the move splits it in two.
* ``connect_sum``  (smooth-slice certificates only) a connected
  sum with a listed summand knot.

The verifier rebuilds the diagram after each step by itself,
checks that it is a planar 4-valent diagram with the right number
of components, and checks that it equals the diagram written in
the certificate.  If the last diagram has no crossings and b + 1
components after b bands, then K is the result of fusing a trivial
link of b + 1 components along b bands, that is, K is a ribbon
knot.  For a ``smoothly_slice`` certificate the steps show that
K # R is ribbon, and separate sub-certificates show that R is
ribbon; then K is smoothly slice (but not shown to be ribbon).

Conventions
-----------
A PD code is a list of 4-tuples [a, b, c, d]: the four arcs at a
crossing in counterclockwise order, a and c on the under strand,
b and d on the over strand.  Crossing i is the i-th tuple (from
0) and slot s is position s in it.  A *dart* is the integer
4 * i + s.  Step parameters always refer to darts of the diagram
that the previous step wrote down.
"""

import argparse
import json
import os
import sys

FORMAT = 'ribbon-surgeon-certificate'
VERSION = 1


class Reject(Exception):
    """Raised when a certificate does not check out."""


def need(cond, msg):
    if not cond:
        raise Reject(msg)


def is_int(x):
    return isinstance(x, int) and not isinstance(x, bool)


# -----------------------------------------------------------------
# Diagrams
# -----------------------------------------------------------------

def parse_pd(pd):
    """Adjacency list of a PD code: adj[dart] = dart glued to it."""
    need(isinstance(pd, list), 'PD code must be a list')
    adj = [-1] * (4 * len(pd))
    first = {}
    for c, tup in enumerate(pd):
        need(isinstance(tup, list) and len(tup) == 4,
             'PD crossing %d must have 4 labels' % c)
        for s, lab in enumerate(tup):
            need(is_int(lab), 'PD labels must be integers')
            h = 4 * c + s
            if lab not in first:
                first[lab] = h
            else:
                g = first[lab]
                need(g is not None,
                     'PD label %d occurs three times' % lab)
                adj[h] = g
                adj[g] = h
                first[lab] = None
    for lab, g in first.items():
        need(g is None, 'PD label %d occurs only once' % lab)
    return adj


def pieces(adj):
    """Connected pieces as lists of crossing indices."""
    n = len(adj) // 4
    seen = [False] * n
    out = []
    for c in range(n):
        if seen[c]:
            continue
        seen[c] = True
        mem = [c]
        i = 0
        while i < len(mem):
            for s in range(4):
                d = adj[4 * mem[i] + s] // 4
                if not seen[d]:
                    seen[d] = True
                    mem.append(d)
            i += 1
        out.append(mem)
    return out


def check_diagram(adj):
    """Involution without fixed points, and every piece planar."""
    m = len(adj)
    for h in range(m):
        a = adj[h]
        need(is_int(a) and 0 <= a < m and a != h and adj[a] == h,
             'diagram is not 4-valent at dart %d' % h)
    # faces: the orbit of h -> turn(adj[h]) where turn steps one
    # slot clockwise; each orbit is one face of the planar map
    face = [-1] * m
    nfaces = 0
    for h in range(m):
        if face[h] >= 0:
            continue
        g = h
        while face[g] < 0:
            face[g] = nfaces
            a = adj[g]
            g = (a - a % 4) + (a + 3) % 4
        nfaces += 1
    per_piece = {}
    which = {}
    for i, mem in enumerate(pieces(adj)):
        per_piece[i] = [len(mem), set()]
        for c in mem:
            which[c] = i
    for h in range(m):
        per_piece[which[h // 4]][1].add(face[h])
    for i, (v, fs) in per_piece.items():
        # Euler: V - E + F = 2 with E = 2 V
        need(len(fs) == v + 2, 'diagram is not planar')


def count_components(adj):
    """Number of link components that have crossings."""
    m = len(adj)
    seen = [False] * m
    count = 0
    for h in range(m):
        if seen[h]:
            continue
        count += 1
        g = h
        while not seen[g]:
            seen[g] = True
            a = adj[g]
            seen[a] = True
            g = a ^ 2
    return count


def canonical(adj, loops):
    """Canonical string of the unoriented diagram on the oriented
    sphere.  Equal strings mean: same diagram up to renumbering
    the crossings and turning crossings by half turns.  Mirror
    images and crossing changes give different strings."""
    out = []
    n = len(adj) // 4
    idx = [-1] * n
    rot = [0] * n
    for mem in pieces(adj):
        best = None
        for root in mem:
            for r0 in (0, 2):
                for c in mem:
                    idx[c] = -1
                idx[root] = 0
                rot[root] = r0
                order = [root]
                code = []
                state = -1 if best is None else 0
                i = 0
                while i < len(order) and state <= 0:
                    c = order[i]
                    for t in range(4):
                        a = adj[4 * c + (t + rot[c]) % 4]
                        c2, s2 = a // 4, a % 4
                        if idx[c2] < 0:
                            idx[c2] = len(order)
                            rot[c2] = s2 & 2
                            order.append(c2)
                        v = 4 * idx[c2] + (s2 - rot[c2]) % 4
                        code.append(v)
                        if state == 0:
                            k = len(code) - 1
                            if v < best[k]:
                                state = -1
                            elif v > best[k]:
                                state = 1
                                break
                    i += 1
                if state < 0:
                    best = code
        out.append(','.join(str(v) for v in best))
    out.sort()
    return ';'.join(out) + '|L' + str(loops)


# -----------------------------------------------------------------
# Surgery: cut edges, add crossings, remove crossings, re-glue
# -----------------------------------------------------------------

class Surgery:
    """Ports are darts (integers) of old and new crossings, or
    tuples naming the ports of anchors.  ``inside`` joins two
    ports of a removed crossing or of an anchor, so that a strand
    runs straight through."""

    def __init__(self, adj):
        self.old = adj
        self.n0 = len(adj) // 4
        self.partner = dict(enumerate(adj))
        self.inside = {}
        self.removed = set()
        self.added = 0
        self.anchors = 0
        self.points = {}

    def new_crossing(self):
        base = 4 * (self.n0 + self.added)
        self.added += 1
        return base

    def anchor(self):
        k = self.anchors
        self.anchors += 1
        p = [('anchor', k, i) for i in range(4)]
        self.inside[p[0]] = p[1]
        self.inside[p[1]] = p[0]
        self.inside[p[2]] = p[3]
        self.inside[p[3]] = p[2]
        return p

    def remove(self, c, keep):
        """Remove old crossing c; the strand on slots keep and
        keep + 2 runs through (keep is 0 or 1)."""
        self.removed.add(c)
        self.inside[4 * c + keep] = 4 * c + keep + 2
        self.inside[4 * c + keep + 2] = 4 * c + keep

    def glue(self, p, q):
        self.partner[p] = q
        self.partner[q] = p

    def point(self, d, rank, port_d, port_a):
        """Put a point on the old edge of dart d.  port_d faces
        the crossing of d.  rank orders the points of one edge,
        counted from the end with the smaller dart number."""
        need(is_int(rank), 'rank must be an integer')
        a = self.old[d]
        e = min(d, a)
        if d == e:
            item = (rank, port_d, port_a)
        else:
            item = (rank, port_a, port_d)
        self.points.setdefault(e, []).append(item)

    def is_live(self, p):
        return (is_int(p) and p >= 0 and
                (p // 4) not in self.removed)

    def finish(self, loops):
        for e, items in self.points.items():
            ranks = [it[0] for it in items]
            need(len(set(ranks)) == len(ranks),
                 'two points share a rank on one edge')
            items.sort(key=lambda it: it[0])
            f = self.old[e]
            prev = e
            for _, tail, head in items:
                self.glue(prev, tail)
                prev = head
            self.glue(prev, f)
        total = self.n0 + self.added
        new_index = {}
        for c in range(total):
            if c not in self.removed:
                new_index[c] = len(new_index)
        adj = [-1] * (4 * len(new_index))
        used = set()
        for c in new_index:
            for s in range(4):
                q = self.partner.get(4 * c + s, -1)
                steps = 0
                while not self.is_live(q):
                    need(q in self.inside,
                         'a strand end is left open')
                    used.add(q)
                    q = self.inside[q]
                    used.add(q)
                    q = self.partner.get(q, -1)
                    steps += 1
                    need(steps <= 8 * total + 8, 'gluing loops')
                adj[4 * new_index[c] + s] = (
                    4 * new_index[q // 4] + q % 4)
        for p in list(self.inside):
            if p in used or p not in self.partner:
                continue
            q = p
            steps = 0
            while q not in used:
                need(q in self.inside, 'a closed strand is broken')
                used.add(q)
                q = self.inside[q]
                used.add(q)
                q = self.partner.get(q, None)
                steps += 1
                need(steps <= 8 * total + 8, 'gluing loops')
            loops += 1
        return adj, loops


def check_dart(adj, h, what):
    need(is_int(h) and 0 <= h < len(adj),
         '%s is not a dart of the diagram' % what)


def faces_of(adj):
    fof = [-1] * len(adj)
    nf = 0
    for h in range(len(adj)):
        if fof[h] >= 0:
            continue
        g = h
        while fof[g] < 0:
            fof[g] = nf
            j = adj[g]
            g = (j & ~3) + ((j - 1) & 3)
        nf += 1
    return fof, nf


def pieces_of(adj):
    n = len(adj) // 4
    pof = [-1] * n
    np = 0
    for c in range(n):
        if pof[c] >= 0:
            continue
        pof[c] = np
        q = [c]
        while q:
            u = q.pop()
            for s in range(4):
                v = adj[4 * u + s] // 4
                if pof[v] < 0:
                    pof[v] = np
                    q.append(v)
        np += 1
    return pof, np


def check_band_centerline(adj, step):
    n = len(adj) // 4
    rot = [[(i, j) for j in range(4)] for i in range(n)]
    used = {}
    mate = {}
    prev = None

    def glue(x, y):
        mate[x] = y
        mate[y] = x

    items = [step['start']] + list(step['cross']) + [step['end']]
    for i, it in enumerate(items):
        need(isinstance(it, list) and len(it) >= 2,
             'bad band route entry')
        h, rank = it[0], it[1]
        check_dart(adj, h, 'band route')
        need(is_int(rank), 'band rank must be an integer')
        k = len(rot)
        q = [(k, j) for j in range(4)]
        if i == 0:
            seq = [q[0], q[2], q[3]]
            prev = q[3]
        elif i == len(items) - 1:
            seq = [q[0], q[1], q[2]]
            glue(prev, q[1])
        else:
            seq = q
            glue(prev, q[3])
            prev = q[1]
        rot.append(seq)
        e = min(h, adj[h])
        used.setdefault(e, []).append((
            rank,
            q[0] if h == e else q[2],
            q[2] if h == e else q[0],
        ))
    for h, y in enumerate(adj):
        if y < h:
            continue
        p = divmod(h, 4)
        evs = sorted(used.get(h, ()), key=lambda z: z[0])
        for idx in range(1, len(evs)):
            need(evs[idx][0] != evs[idx - 1][0],
                 'two points share a rank on one edge')
        for _, tail, head in evs:
            glue(p, tail)
            p = head
        glue(p, divmod(y, 4))
    turn = {h: lst[i - 1] for lst in rot for i, h in enumerate(lst)}
    unseen = set(mate)
    f = 0
    while unseen:
        h = next(iter(unseen))
        f += 1
        while h in unseen:
            unseen.remove(h)
            h = turn[mate[h]]
    vs = set(range(len(rot)))
    pcs = 0
    while vs:
        queue = [vs.pop()]
        pcs += 1
        while queue:
            for h in rot[queue.pop()]:
                j = mate[h][0]
                if j in vs:
                    vs.remove(j)
                    queue.append(j)
    need(len(rot) - len(mate) // 2 + f == 2 * pcs,
         'band centerline is not planar in the projection')


def check_reroute_regions(adj, h0, k, cross, far):
    fof, nf = faces_of(adj)
    pof, np = pieces_of(adj)
    par = list(range(nf))
    ppar = list(range(np))

    def find(x):
        while par[x] != x:
            par[x] = par[par[x]]
            x = par[x]
        return x

    def union(a, b):
        a, b = find(a), find(b)
        if a != b:
            par[a] = b

    def pfind(x):
        while ppar[x] != x:
            ppar[x] = ppar[ppar[x]]
            x = ppar[x]
        return x

    union(fof[h0], fof[adj[h0]])
    t = adj[h0]
    for _ in range(k):
        o = t ^ 2
        union(fof[o], fof[adj[o]])
        t = adj[o]
    cur = find(fof[h0])
    cur_p = pfind(pof[h0 // 4])
    for item in cross:
        need(isinstance(item, list) and len(item) == 2,
             'bad reroute crossing entry')
        d, rank = item
        check_dart(adj, d, 'reroute crossing')
        need(is_int(rank), 'reroute rank must be an integer')
        dp = pfind(pof[d // 4])
        if dp == cur_p:
            need(find(fof[d]) == cur,
                 'reroute does not follow faces of the projection')
        else:
            union(cur, fof[d])
            ppar[dp] = cur_p
        cur = find(fof[adj[d]])
    if pfind(pof[far // 4]) == cur_p:
        need(find(fof[far]) == cur,
             'reroute end does not reach the target face')


def apply_band(adj, loops, step):
    """Template of spherogram's add_one_band (Dunfield-Gong)."""
    start, end = step.get('start'), step.get('end')
    need(isinstance(start, list) and len(start) == 2 and
         isinstance(end, list) and len(end) == 2,
         'band needs start and end')
    twist = step.get('twist')
    need(is_int(twist), 'band twist must be an integer')
    cross = step.get('cross')
    need(isinstance(cross, list), 'band needs a cross list')
    check_dart(adj, start[0], 'band start')
    check_dart(adj, end[0], 'band end')
    for item in cross:
        need(isinstance(item, list) and len(item) == 3 and
             isinstance(item[2], bool), 'bad band crossing entry')
        check_dart(adj, item[0], 'band crossing')
    check_band_centerline(adj, step)
    sg = Surgery(adj)
    a = sg.anchor()
    sg.point(start[0], start[1], a[0], a[2])
    up, lo = a[1], a[3]
    for _ in range(abs(twist)):
        e = sg.new_crossing()
        if twist > 0:
            sg.glue(up, e + 3)
            sg.glue(lo, e)
            up, lo = e + 2, e + 1
        else:
            sg.glue(up, e + 2)
            sg.glue(lo, e + 3)
            up, lo = e + 1, e
    for item in cross:
        need(isinstance(item, list) and len(item) == 3 and
             isinstance(item[2], bool), 'bad band crossing entry')
        d, rank, over = item
        check_dart(adj, d, 'band crossing')
        b = sg.new_crossing()
        c = sg.new_crossing()
        if over:
            sg.glue(c + 2, b)
            sg.point(d, rank, c, b + 2)
            sg.glue(up, b + 3)
            sg.glue(lo, c + 3)
            up, lo = b + 1, c + 1
        else:
            sg.glue(c + 3, b + 1)
            sg.point(d, rank, c + 1, b + 3)
            sg.glue(up, b)
            sg.glue(lo, c)
            up, lo = b + 2, c + 2
    w = sg.anchor()
    sg.point(end[0], end[1], w[0], w[2])
    sg.glue(up, w[1])
    sg.glue(lo, w[3])
    return sg.finish(loops)


def apply_reroute(adj, loops, step):
    h0, k, over = step.get('h0'), step.get('k'), step.get('over')
    cross = step.get('cross')
    check_dart(adj, h0, 'reroute start')
    need(is_int(k) and 0 <= k <= len(adj) // 4, 'bad run length')
    need(isinstance(over, bool), 'reroute needs over true/false')
    need(isinstance(cross, list), 'reroute needs a cross list')
    kind = 1 if over else 0
    run = set()
    sg = Surgery(adj)
    t = adj[h0]
    last_out = None
    for _ in range(k):
        need(t % 2 == kind, 'run is not all over or all under')
        need(t not in run, 'run passes a crossing twice')
        run.add(t)
        last_out = t ^ 2
        run.add(last_out)
        sg.remove(t // 4, 0 if over else 1)
        t = adj[last_out]
    far = t
    if k > 0 and last_out == h0:
        # the run is a whole component lying above (below) all
        # others: a split unknotted circle
        need(len(cross) == 0, 'a free circle needs no route')
        return sg.finish(loops + 1)
    check_reroute_regions(adj, h0, k, cross, far)
    prev = h0
    for item in cross:
        need(isinstance(item, list) and len(item) == 2,
             'bad reroute crossing entry')
        d, rank = item
        check_dart(adj, d, 'reroute crossing')
        ends = (d, adj[d])
        need(not (ends[0] in run or ends[1] in run or
                  h0 in ends or far in ends),
             'route may not cross the moving strand')
        c = sg.new_crossing()
        if over:
            sg.point(d, rank, c, c + 2)
            sg.glue(prev, c + 3)
            prev = c + 1
        else:
            sg.point(d, rank, c + 1, c + 3)
            sg.glue(prev, c)
            prev = c + 2
    sg.glue(prev, far)
    return sg.finish(loops)


def apply_connect_sum(adj, sadj, x, y):
    check_dart(adj, x, 'connect_sum position')
    check_dart(sadj, y, 'connect_sum summand position')
    off = len(adj)
    out = list(adj) + [a + off for a in sadj]
    x2 = adj[x]
    y2 = sadj[y]
    out[x] = y + off
    out[y + off] = x
    out[x2] = y2 + off
    out[y2 + off] = x2
    return out


# -----------------------------------------------------------------
# Certificates
# -----------------------------------------------------------------

def knot_diagram(pd, what):
    adj = parse_pd(pd)
    need(len(adj) > 0, what + ' has no crossings')
    check_diagram(adj)
    need(count_components(adj) == 1, what + ' is not a knot')
    return adj


def run_chain(cert, summand_adjs):
    """Check all steps.  Returns statistics."""
    knot = cert.get('knot')
    need(isinstance(knot, dict), 'certificate has no knot')
    adj = knot_diagram(knot.get('pd'), 'the knot diagram')
    loops = 0
    steps = cert.get('steps')
    need(isinstance(steps, list), 'certificate has no steps')
    bands = 0
    isotopies = 0
    used = []
    first_sum = None
    for i, st in enumerate(steps):
        need(isinstance(st, dict), 'step %d is malformed' % i)
        op = st.get('op')
        comps = count_components(adj) + loops
        try:
            if op == 'band':
                new, nloops = apply_band(adj, loops, st)
                gain = 1
                bands += 1
            elif op == 'reroute':
                new, nloops = apply_reroute(adj, loops, st)
                gain = 0
                isotopies += 1
            elif op == 'connect_sum':
                need(bands == 0 and comps == 1 and loops == 0,
                     'connect_sum is only allowed on a knot')
                j = st.get('summand')
                need(is_int(j) and 0 <= j < len(summand_adjs),
                     'unknown summand')
                need(j not in used, 'summand used twice')
                used.append(j)
                new = apply_connect_sum(
                    adj, summand_adjs[j], st.get('at'),
                    st.get('summand_at'))
                nloops = 0
                gain = 0
                if first_sum is None:
                    first_sum = (i, st.get('at'),
                                 st.get('summand_at'))
            else:
                raise Reject('unknown step type %r' % (op,))
            check_diagram(new)
            need(count_components(new) + nloops == comps + gain,
                 'wrong number of components after the move')
            claimed = parse_pd(st.get('pd'))
            check_diagram(claimed)
            cl = st.get('loops')
            need(is_int(cl) and cl == nloops,
                 'wrong number of free loops written down')
            need(canonical(new, nloops) == canonical(claimed, cl),
                 'the diagram written down is not the result')
        except Reject as exc:
            raise Reject('step %d (%s): %s' % (i + 1, op, exc))
        adj, loops = claimed, cl
    need(len(used) == len(summand_adjs),
         'not every summand was attached')
    need(len(adj) == 0, 'the last diagram still has crossings')
    need(loops == bands + 1,
         'the last diagram is not a %d-component unlink'
         % (bands + 1))
    fin = cert.get('final')
    if fin is not None:
        need(isinstance(fin, dict) and
             fin.get('crossings') == 0 and
             fin.get('bands') == bands and
             fin.get('components') == bands + 1 and
             fin.get('solved') is True,
             'the summary block does not match the steps')
    return {'bands': bands, 'isotopies': isotopies,
            'first_sum': first_sum, 'steps': len(steps)}


def check_header(cert):
    need(isinstance(cert, dict), 'certificate must be an object')
    need(cert.get('format') == FORMAT, 'unknown format')
    need(cert.get('version') == VERSION, 'unknown version')


def summand_list(cert):
    sm = cert.get('summands', [])
    need(isinstance(sm, list), 'summands must be a list')
    out = []
    for s in sm:
        need(isinstance(s, dict), 'malformed summand')
        out.append(knot_diagram(s.get('pd'), 'a summand'))
    return sm, out


def verify(cert, catalog=None, allow_unlisted=False):
    """Returns a result dict; raises Reject on failure."""
    check_header(cert)
    claim = cert.get('claim')
    need(claim in ('ribbon', 'smoothly_slice', 'sum_is_ribbon'),
         'unknown claim')
    knot = cert.get('knot')
    need(isinstance(knot, dict), 'certificate has no knot')
    name = knot.get('name')
    sm, sadjs = summand_list(cert)
    if claim == 'ribbon':
        need(not sm, 'a ribbon certificate has no summands')
    else:
        need(len(sm) in (1, 2), 'one or two summands are supported')
    stats = run_chain(cert, sadjs)
    bound = None
    if claim != 'sum_is_ribbon':
        bound = bind_name(name, knot.get('pd'), catalog,
                          allow_unlisted)
    if claim == 'smoothly_slice':
        proofs = cert.get('summand_proofs')
        need(isinstance(proofs, list), 'summand proofs missing')
        check_summand_proofs(sm, proofs)
    result = dict(stats)
    result.update({'ok': True, 'claim': claim, 'name': name,
                   'bound': bound})
    return result


def check_summand_proofs(sm, proofs):
    """The connected sum R of the summands must be ribbon for
    every way of orienting the summands."""
    if len(sm) == 1:
        need(len(proofs) == 1, 'need one summand proof')
        p = proofs[0]
        check_header(p)
        need(p.get('claim') == 'ribbon', 'summand proof claim')
        need(p['knot'].get('pd') == sm[0]['pd'],
             'summand proof is about another diagram')
        run_chain(p, [])
        return
    need(len(proofs) == 2, 'need two summand proofs')
    firsts = []
    for p in proofs:
        check_header(p)
        need(p.get('claim') == 'sum_is_ribbon',
             'summand proof claim')
        need(isinstance(p.get('knot'), dict) and
             p['knot'].get('pd') == sm[0]['pd'],
             'summand proof is about another diagram')
        psm, padjs = summand_list(p)
        need(len(psm) == 1 and psm[0].get('pd') == sm[1]['pd'],
             'summand proof uses another summand')
        st = run_chain(p, padjs)
        need(st['first_sum'] is not None and
             st['first_sum'][0] == 0,
             'summand proof must start with the connected sum')
        firsts.append(st['first_sum'])
    s2 = parse_pd(sm[1]['pd'])
    need(firsts[0][1] == firsts[1][1] and
         s2[firsts[0][2]] == firsts[1][2],
         'the two summand proofs must glue the summand in the '
         'two opposite ways')


# -----------------------------------------------------------------
# Binding the name to the dataset
# -----------------------------------------------------------------

ALPHABET = ('0123456789abcdefghijklmnopqrstuvwxyz'
            'ABCDEFGHIJKLMNOPQRSTUVWXYZ')


def decode_pd(packed):
    """Census PD codes are stored as one 4-letter word per
    crossing; a letter is the arc label in base 62."""
    return [[ALPHABET.index(ch) for ch in word] for word in packed]


def load_catalog(data_dir):
    """name -> PD code, from the game's data files."""
    cat = {}
    path = os.path.join(data_dir, 'knots_catalog.json')
    if os.path.exists(path):
        with open(path, encoding='ascii') as f:
            data = json.load(f)
        for name, ent in data.get('knots', {}).items():
            cat[name] = ent['pd']
    path = os.path.join(data_dir, 'unknown_census_11383.json')
    if os.path.exists(path):
        with open(path, encoding='ascii') as f:
            data = json.load(f)
        cols = data['cols']
        ni, pi = cols.index('name'), cols.index('pd')
        for row in data['rows']:
            cat.setdefault(row[ni], decode_pd(row[pi]))
    return cat


def bind_name(name, pd, catalog, allow_unlisted):
    if catalog is not None and name in catalog:
        ref = parse_pd(catalog[name])
        need(canonical(parse_pd(pd), 0) == canonical(ref, 0),
             'the diagram is not the dataset diagram of %s' % name)
        return 'dataset'
    need(allow_unlisted,
         'knot name %r is not in the dataset (use '
         '--allow-unlisted to check the diagram alone)' % (name,))
    return 'unlisted'


def main(argv=None):
    ap = argparse.ArgumentParser(
        description='Verify a Ribbon Surgeon certificate.')
    ap.add_argument('certificate')
    here = os.path.dirname(os.path.abspath(__file__))
    ap.add_argument('--data',
                    default=os.path.join(here, '..', 'data'))
    ap.add_argument('--allow-unlisted', action='store_true')
    ap.add_argument('--quiet', action='store_true')
    args = ap.parse_args(argv)
    try:
        with open(args.certificate, encoding='utf-8') as f:
            cert = json.load(f)
        res = verify(cert, load_catalog(args.data),
                     args.allow_unlisted)
    except (Reject, ValueError, KeyError, TypeError,
            OSError) as exc:
        if not args.quiet:
            print('FAIL: %s' % (exc,))
        return 1
    if not args.quiet:
        what = {'ribbon': 'is RIBBON',
                'smoothly_slice': 'is SMOOTHLY SLICE',
                'sum_is_ribbon': 'plus summands is RIBBON'}
        print('PASS: %s %s' % (res['name'], what[res['claim']]))
        print('  %d fission band(s), %d isotopy step(s), ends in '
              'the %d-component unlink'
              % (res['bands'], res['isotopies'], res['bands'] + 1))
        if res['bound'] == 'dataset':
            print('  diagram matches the dataset entry for %s'
                  % res['name'])
        elif res['bound'] == 'unlisted':
            print('  NOTE: name not in the dataset; only the '
                  'diagram in the certificate was checked')
    return 0


if __name__ == '__main__':
    sys.exit(main())
