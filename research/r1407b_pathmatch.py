# -*- coding: utf-8 -*-
"""
R1407b -- per-config bipartite matching: negative cells -> positive cells.

For every config (H, e) [full-split family only]:
  * cell dict: mf (forest) -> mg = complement split (H-bits flipped, star bits
    flipped); legal iff both forests.  Value T(phi,gamma) via r1375 TAB.
  * demand: cells with T = -1     (i.e. (gab,sep)/(sep,gab))
  * supply: cells with T >= 1, capacity = T (so T=2 counts twice)
  * edges: subset transfers -- move any subset s of H-edges between copies
    (both directions).  Target must be a legal cell with T >= 1.
Kuhn max matching; report unmatched demand (must be 0 for the injection
programme per config).

Usage: python research/r1407b_pathmatch.py [maxH] [n]
"""
import sys
import itertools
from collections import Counter

sys.path.insert(0, ".")
sys.path.insert(0, "..")
from r1371_case1_kernel import build_case1, ftype_of, gtype_of
from r1341b_level3_lowerbound import forests
from r1375_splitpos import TAB


def Tval(ft, gt):
    if ft == "ux":
        return 0
    return TAB[(ft, gt)]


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
    unmatched = []
    for u in range(nL):
        if try_(u, set()):
            cnt += 1
        else:
            unmatched.append(u)
    return cnt, unmatched


def main(maxH=4, n=6):
    g, a, b, y1, y2, x = 5, 0, 1, 2, 3, 4
    npairs = list(itertools.combinations(range(5), 2))
    star = [(g, y1), (g, y2)]
    conf_tot = 0
    neg_tot = 0
    sup_tot = 0
    unmatched_tot = 0
    bad_conf = []
    for maskH in range(1 << len(npairs)):
        if bin(maskH).count("1") > maxH:
            continue
        H = [npairs[i] for i in range(len(npairs)) if maskH >> i & 1]
        Nedges = set(H) | set(star)
        cands = [p for p in itertools.combinations(range(n), 2)
                 if p not in Nedges]
        for e in cands:
            u, vv = e
            entries, edges, m = build_case1(n, H, g, a, b, y1, y2, e)
            fs = set(forests(n, edges))
            Hbits = (1 << (m - 2)) - 1
            starall = 3 << (m - 2)
            # ---- cell dictionary -------------------------------------------
            cells = {}
            for mf in fs:
                mg = (Hbits ^ (mf & Hbits)) | (starall ^ (mf & starall))
                if mg in fs:
                    ft = ftype_of(n, edges, mf, u, vv, g, a, b)
                    gt = gtype_of(n, edges, mg, g, a, b)
                    cells[(mf, mg)] = Tval(ft, gt)
            demand = [k for k, v in cells.items() if v == -1]
            supply_cells = [k for k, v in cells.items() if v >= 1]
            # ---- edges: subset transfers ------------------------------------
            def landings(key):
                mf, mg = key
                out = set()
                sub = mf & Hbits
                s = sub
                while True:
                    nf, ng = mf ^ s, mg | s
                    if (nf, ng) in cells and cells[(nf, ng)] >= 1:
                        out.add((nf, ng))
                    if s == 0:
                        break
                    s = (s - 1) & sub
                sub = mg & Hbits
                s = sub
                while True:
                    nf, ng = mf | s, mg ^ s
                    if (nf, ng) in cells and cells[(nf, ng)] >= 1:
                        out.add((nf, ng))
                    if s == 0:
                        break
                    s = (s - 1) & sub
                return out
            # supply nodes: expand by capacity
            sup_nodes = []
            for k in supply_cells:
                for _ in range(cells[k]):
                    sup_nodes.append(k)
            sup_id = {k: [] for k in supply_cells}
            for i, k in enumerate(sup_nodes):
                sup_id[k].append(i)
            adj = []
            for d in demand:
                ls = landings(d)
                vs = []
                for t in ls:
                    vs.extend(sup_id[t])
                adj.append(vs)
            if demand:
                cnt, unm = kuhn(adj, len(demand))
                un = len(unm)
            else:
                un = 0
            conf_tot += 1
            neg_tot += len(demand)
            sup_tot += len(sup_nodes)
            unmatched_tot += un
            if un > 0:
                bad_conf.append((maskH, tuple(e), len(demand), len(sup_nodes), un))
    print("== per-config subset-transfer matching ==")
    print("  configs =", conf_tot)
    print("  demand (neg cells) =", neg_tot)
    print("  supply units (T1 + 2*T2) =", sup_tot)
    print("  UNMATCHED demand total =", unmatched_tot)
    print("  configs with unmatched =", len(bad_conf))
    for row in bad_conf[:15]:
        print("   bad:", row)


if __name__ == "__main__":
    mh = int(sys.argv[1]) if len(sys.argv) > 1 else 4
    nn = int(sys.argv[2]) if len(sys.argv) > 2 else 6
    main(mh, nn)
