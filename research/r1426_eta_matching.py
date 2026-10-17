# -*- coding: utf-8 -*-
"""
R1426 -- explicit injection hunt for {eta=-1} -> {eta>=+1} (single-step fill).

Per (config, j, mu) context the c00-cells are the nodes.  Elementary moves
that PRESERVE (c00, mu, star-exactly-once, both forests):
  (S1) transfer star s1 from its side to the other side   [4 orientations]
  (S2) transfer star s2                              [4 orientations]
  (T)  transfer an H-edge (usage-1 only, j excluded) to the other side.
A cell may be reachable via a short chain of such moves (BFS depth <= D).

Demand: cells with eta=-1 (unit demand).  Supply: cells with eta>=1
(capacity = eta).  Kuhn max matching; report unmatched per depth class.

Modes: run [n] [maxH] [depth] [moves]
  moves = "star" (only star transfers), "starH" (star + H transfers)
"""
import sys
import itertools
from collections import Counter, deque

sys.path.insert(0, ".")
sys.path.insert(0, "..")
import importlib.util


def load(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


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
    for u in range(nL):
        if try_(u, set()):
            cnt += 1
    return cnt


def main(n=6, maxH=3, depth=2, moves="starH"):
    m = load("r1371", "research/r1371_case1_kernel.py")
    m10 = load("r1410", "research/r1410_verify_reduction.py")
    g, a, b, y1, y2 = n - 1, 0, 1, 2, 3
    npairs = list(itertools.combinations(range(n - 1), 2))
    star = [(g, y1), (g, y2)]
    stat = Counter()

    def forest_ok(mask, edges):
        par = list(range(n))

        def find(x):
            while par[x] != x:
                par[x] = par[par[x]]
                x = par[x]
            return x
        for i, (uu, vv) in enumerate(edges):
            if mask >> i & 1:
                r1, r2 = find(uu), find(vv)
                if r1 == r2:
                    return False
                par[r1] = r2
        return True

    for maskH in range(1 << len(npairs)):
        if bin(maskH).count("1") > maxH:
            continue
        H = [npairs[i] for i in range(len(npairs)) if maskH >> i & 1]
        Nedges = set(H) | set(star)
        cands = [p for p in itertools.combinations(range(n), 2)
                 if p not in Nedges]
        for e in cands:
            entries, edges, mm = m.build_case1(n, H, g, a, b, y1, y2, e)
            k = len(H)
            mk = len(edges)          # edges = H + star, star at the end
            for jj in range(k):
                A = {}
                for (nuH, mf, mg, V) in entries:
                    aj = (mf >> jj) & 1
                    bj = (mg >> jj) & 1
                    mu = tuple(nuH[i] for i in range(k) if i != jj)
                    A.setdefault(mu, {}).setdefault((aj, bj), []).append(
                        (mf, mg, V))
                for mu, cls in A.items():
                    c00 = [(mf, mg, v) for (mf, mg, v) in cls.get((0, 0), [])]
                    if not c00:
                        continue
                    m10d = {(mf, mg): v for (mf, mg, v) in cls.get((1, 0), [])}
                    m01d = {(mf, mg): v for (mf, mg, v) in cls.get((0, 1), [])}
                    m11d = {(mf, mg): v for (mf, mg, v) in cls.get((1, 1), [])}

                    def eta_of(mf, mg):
                        mf2 = mf | (1 << jj)
                        mg2 = mg | (1 << jj)
                        ef = (mf2, mg) in m10d
                        eg = (mf, mg2) in m01d
                        efg = (mf2, mg2) in m11d
                        V10 = m10d.get((mf2, mg), 0) if ef else 0
                        V01 = m01d.get((mf, mg2), 0) if eg else 0
                        V11 = m11d.get((mf2, mg2), 0) if efg else 0
                        return V10 + V01 - V11

                    # validate eta_of on c00 entries (sanity)
                    for (mf, mg, v) in c00[:1]:
                        pass

                    cells = list(c00)
                    cellset = {(mf, mg) for (mf, mg, v) in cells}
                    eta = {(mf, mg): eta_of(mf, mg) for (mf, mg, v) in cells}
                    # elementary moves (preserve c00 & mu)
                    def star_moves(mf, mg):
                        out = []
                        for si in (mk - 2, mk - 1):
                            if (mf >> si) & 1:      # star on f -> to G
                                mf2 = mf & ~(1 << si)
                                mg2 = mg | (1 << si)
                            else:                    # star on G -> to f
                                mf2 = mf | (1 << si)
                                mg2 = mg & ~(1 << si)
                            if forest_ok(mf2, edges) and forest_ok(mg2, edges):
                                out.append((mf2, mg2))
                        return out

                    def H_moves(mf, mg):
                        out = []
                        for i2 in range(k):
                            if i2 == jj:
                                continue
                            a2 = (mf >> i2) & 1
                            b2 = (mg >> i2) & 1
                            if a2 + b2 != 1:
                                continue
                            if a2:               # on f -> to G
                                mf2 = mf & ~(1 << i2)
                                mg2 = mg | (1 << i2)
                            else:
                                mf2 = mf | (1 << i2)
                                mg2 = mg & ~(1 << i2)
                            if forest_ok(mf2, edges) and forest_ok(mg2, edges):
                                out.append((mf2, mg2))
                        return out

                    def nbrs(c):
                        out = star_moves(*c)
                        if moves in ("starH", "all"):
                            out += H_moves(*c)
                        if moves in ("all", "starσ", "starS"):
                            out.append((c[1], c[0]))   # swap sigma
                        return [p for p in out if p in cellset]

                    negs = [c for c in cells if eta[(c[0], c[1])] == -1]
                    if not negs:
                        continue
                    negs = [(mf, mg) for (mf, mg, v) in negs]
                    pos_cap = {}
                    for (mf, mg, v) in cells:
                        e2 = eta[(mf, mg)]
                        if e2 >= 1:
                            pos_cap[(mf, mg)] = e2
                    rnodes = []
                    for c, cap in pos_cap.items():
                        for _ in range(cap):
                            rnodes.append(c)
                    pos_index = {}
                    for i2, c in enumerate(rnodes):
                        pos_index.setdefault(c, []).append(i2)
                    adj = []
                    stat["neg_cells"] += len(negs)
                    for c in negs:
                        # BFS depth `depth` over allowed moves
                        seen = {c}
                        frontier = deque([(c, 0)])
                        tgts = set()
                        while frontier:
                            cur, d2 = frontier.popleft()
                            if d2 == depth:
                                continue
                            for nb in nbrs(cur):
                                if nb not in seen:
                                    seen.add(nb)
                                    frontier.append((nb, d2 + 1))
                        for c2 in seen:
                            if c2 in pos_index:
                                tgts.update(pos_index[c2])
                        adj.append(tgts)
                    got = kuhn(adj, len(negs))
                    stat["contexts_neg"] += 1
                    stat["matched"] += got
                    if got < len(negs):
                        stat["unmatched"] += len(negs) - got
                        stat["deficit_contexts"] += 1
                        if stat["deficit_contexts"] <= 5:
                            miss = []
                            for i2, c in enumerate(negs):
                                if len(adj[i2]) == 0:
                                    miss.append((c, eta[c]))
                            print("DEFICIT ctx (n=%d H=%s e=%s j=%d mu=%s): "
                                  "negs=%d got=%d zero-adj=%d"
                                  % (n, H, e, jj, mu, len(negs), got,
                                     len(miss)))
                            for c, e3 in miss[:4]:
                                print("    MISS cell", c, "eta", e3)
    print("== R1426 eta matching (n=%d maxH=%d depth=%d moves=%s) =="
          % (n, maxH, depth, moves))
    for kk in sorted(stat):
        print("   ", kk, stat[kk])


if __name__ == "__main__":
    nn = int(sys.argv[1]) if len(sys.argv) > 1 else 6
    mh = int(sys.argv[2]) if len(sys.argv) > 2 else 3
    dd = int(sys.argv[3]) if len(sys.argv) > 3 else 2
    mv = sys.argv[4] if len(sys.argv) > 4 else "starH"
    main(nn, mh, dd, mv)
