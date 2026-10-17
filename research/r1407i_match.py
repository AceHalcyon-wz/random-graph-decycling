# -*- coding: utf-8 -*-
"""
R1407i -- matching negative cells to positive cells via a proof-usable
operation set (g-path transfer 4 variants + single-edge moves).

Per support E':
  demand  = negative cells (T = -1)
  supply  = positive cells, capacity T (T=2 -> two units)
  edges   = A -> A' if some operation maps A to A' with T(A') >= 1:
            op1-4: move the g->a or g->b path (f side, incl. ghost; G side)
            op5  : single H/star edge moved between copies
Kuhn max matching.  Unmatched demand must be 0 for full closure.

Usage: python research/r1407i_match.py [maxH] [n]
"""
import sys
import itertools
from collections import Counter

sys.path.insert(0, ".")
sys.path.insert(0, "..")
from r1341b_level3_lowerbound import forests
from r1375_splitpos import TAB

GHOST = -1


def Tval(ft, gt):
    if ft == "ux":
        return 0
    return TAB[(ft, gt)]


def comps_of(edges, mask, n):
    par = list(range(n))

    def find(x):
        while par[x] != x:
            par[x] = par[par[x]]
            x = par[x]
        return x
    for i, (uu, vv) in enumerate(edges):
        if mask >> i & 1:
            r1, r2 = find(uu), find(vv)
            if r1 != r2:
                par[r1] = r2
    return find


def ftype(edges, mask, n, u, v, g, a, b):
    find = comps_of(edges, mask, n)
    cu, cv = find(u), find(v)
    if cu == cv:
        return "ux"
    cg, ca, cb = find(g), find(a), find(b)

    def rep(c):
        return 'M' if c in (cu, cv) else c
    gab = rep(cg) == rep(ca)
    gbb = rep(cg) == rep(cb)
    abb = rep(ca) == rep(cb)
    if gab and gbb:
        return "gab"
    if gab:
        return "ga"
    if gbb:
        return "gb"
    if abb:
        return "ab"
    return "sep"


def gtype(edges, mask, n, g, a, b):
    find = comps_of(edges, mask, n)
    fg, fa, fb = find(g), find(a), find(b)
    if fg == fa and fg == fb:
        return "gab"
    if fg == fa:
        return "ga"
    if fg == fb:
        return "gb"
    if fa == fb:
        return "ab"
    return "sep"


def find_path(edges, mask, ext_edge, x, y):
    from collections import deque
    adj = {}
    for i, (uu, vv) in enumerate(edges):
        if mask >> i & 1:
            adj.setdefault(uu, []).append((vv, i))
            adj.setdefault(vv, []).append((uu, i))
    if ext_edge is not None:
        uu, vv = ext_edge
        adj.setdefault(uu, []).append((vv, GHOST))
        adj.setdefault(vv, []).append((uu, GHOST))
    if x == y:
        return []
    prev = {x: None}
    dq = deque([x])
    while dq:
        c = dq.popleft()
        for (w, i) in adj.get(c, []):
            if w not in prev:
                prev[w] = (c, i)
                dq.append(w)
    if y not in prev:
        return None
    path = []
    c = y
    while prev[c] is not None:
        p, i = prev[c]
        path.append(i)
        c = p
    return path[::-1]


def kuhn(adj, nL):
    matchR = {}

    def try_(u, seen):
        for v in adj[u]:
            if v in seen:
                continue
            seen.add(v)
            if v not in matchR or try_(matchR[v], seen):
                matchR[v] = u
                return True
        return False
    cnt = 0
    unm = []
    for u in range(nL):
        if try_(u, set()):
            cnt += 1
        else:
            unm.append(u)
    return cnt, unm


def main(maxH=3, n=6):
    g, a, b, y1, y2, x = 5, 0, 1, 2, 3, 4
    npairs = list(itertools.combinations(range(5), 2))
    star = [(g, y1), (g, y2)]
    conf_tot = 0
    sup_tot = 0
    neg_tot = 0
    unmatched_tot = 0
    bad = []
    for maskH in range(1 << len(npairs)):
        if bin(maskH).count("1") > maxH:
            continue
        H = [npairs[i] for i in range(len(npairs)) if maskH >> i & 1]
        Nedges = set(H) | set(star)
        e_s = [p for p in itertools.combinations(range(n), 2)
               if p not in Nedges]
        for e in e_s:
            u, vv = e
            allE = list(H) + list(star)
            m = len(allE)
            star_mask = 3 << (m - 2)
            for em in range(1 << m):
                if (em & star_mask) != star_mask:
                    continue
                E = [allE[i] for i in range(m) if em >> i & 1]
                k = len(E)
                fs = set(forests(n, E))
                full = (1 << k) - 1
                cells = {}
                for am in range(1 << k):
                    if am not in fs:
                        continue
                    bm = full ^ am
                    if bm not in fs:
                        continue
                    ft = ftype(E, am, n, u, vv, g, a, b)
                    gt = gtype(E, bm, n, g, a, b)
                    cells[am] = (ft, gt, Tval(ft, gt))
                demand = [am for am, (ft, gt, T) in cells.items() if T == -1]
                if not demand:
                    continue
                sup_nodes = []
                sup_id = {}
                for am, (ft, gt, T) in cells.items():
                    if T >= 1:
                        sup_id[am] = []
                        for _ in range(T):
                            sup_id[am].append(len(sup_nodes))
                            sup_nodes.append(am)
                adj = []
                for am in demand:
                    ft, gt, T = cells[am]
                    bm = full ^ am
                    lands = set()
                    # --- op1-4: g-path transfers (+ union / symmetric diff)
                    if ft == "gab":
                        P1 = find_path(E, am, e, g, a)
                        P2 = find_path(E, am, e, g, b)
                        cand_sets = []
                        if P1 is not None:
                            s1 = set(i for i in P1 if i >= 0)
                            if s1:
                                cand_sets.append(s1)
                        if P2 is not None:
                            s2 = set(i for i in P2 if i >= 0)
                            if s2:
                                cand_sets.append(s2)
                        if P1 is not None and P2 is not None:
                            s1 = set(i for i in P1 if i >= 0)
                            s2 = set(i for i in P2 if i >= 0)
                            if s1 | s2:
                                cand_sets.append(s1 | s2)
                            if s1 ^ s2:
                                cand_sets.append(s1 ^ s2)
                        for S in cand_sets:
                            mm = 0
                            for i in S:
                                mm |= (1 << i)
                            if mm & ~am:
                                continue
                            am2, bm2 = am ^ mm, bm | mm
                            if am2 not in fs or bm2 not in fs:
                                continue
                            ft2 = ftype(E, am2, n, u, vv, g, a, b)
                            gt2 = gtype(E, bm2, n, g, a, b)
                            if Tval(ft2, gt2) >= 1:
                                lands.add(am2)
                    else:  # gt == gab
                        P1 = find_path(E, bm, None, g, a)
                        P2 = find_path(E, bm, None, g, b)
                        cand_sets = []
                        if P1 is not None:
                            s1 = set(P1)
                            if s1:
                                cand_sets.append(s1)
                        if P2 is not None:
                            s2 = set(P2)
                            if s2:
                                cand_sets.append(s2)
                        if P1 is not None and P2 is not None:
                            s1 = set(P1)
                            s2 = set(P2)
                            if s1 | s2:
                                cand_sets.append(s1 | s2)
                            if s1 ^ s2:
                                cand_sets.append(s1 ^ s2)
                        for S in cand_sets:
                            mm = 0
                            for i in S:
                                mm |= (1 << i)
                            if mm & ~bm:
                                continue
                            am2, bm2 = am | mm, bm ^ mm
                            if am2 not in fs or bm2 not in fs:
                                continue
                            ft2 = ftype(E, am2, n, u, vv, g, a, b)
                            gt2 = gtype(E, bm2, n, g, a, b)
                            if Tval(ft2, gt2) >= 1:
                                lands.add(am2)
                    # --- op5: single-edge moves
                    for j in range(k):
                        am2 = am ^ (1 << j)
                        if am2 in fs and (full ^ am2) in fs:
                            ft2 = ftype(E, am2, n, u, vv, g, a, b)
                            gt2 = gtype(E, full ^ am2, n, g, a, b)
                            if Tval(ft2, gt2) >= 1:
                                lands.add(am2)
                    vs = []
                    for am2 in lands:
                        if am2 in sup_id:
                            vs.extend(sup_id[am2])
                    adj.append(vs)
                cnt, unm = kuhn(adj, len(demand))
                conf_tot += 1
                sup_tot += len(sup_nodes)
                neg_tot += len(demand)
                unmatched_tot += len(unm)
                if unm:
                    bad.append((maskH, tuple(e), em, len(demand),
                                len(sup_nodes), len(unm),
                                tuple(cells[demand[d]] for d in unm[:2])))
    print("== matching via g-path + single-edge operations ==")
    print("  supports with demand =", conf_tot)
    print("  demand =", neg_tot, " supply units =", sup_tot)
    print("  UNMATCHED =", unmatched_tot)
    print("  bad supports =", len(bad))
    for row in bad[:20]:
        print("   bad:", row)


if __name__ == "__main__":
    mh = int(sys.argv[1]) if len(sys.argv) > 1 else 3
    nn = int(sys.argv[2]) if len(sys.argv) > 2 else 6
    main(mh, nn)
