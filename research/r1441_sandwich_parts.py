# -*- coding: utf-8 -*-
"""
R1441 -- structural decomposition of the single-step fill inequality.

Notation (context = (config N, ghost e=(u,v), j in H, rest-usage mu)):
  A00 = sum V over cells with j-usage (0,0)   [= bucket of N\\j at mu]
  A10 = sum V over cells with j-usage (1,0)
  A01 = sum V over cells with j-usage (0,1)
  A11 = sum V over cells with j-usage (1,1)
  S   = A10 + A01        [sigma-symmetrised c10-sum: sigma: c10 -> c01]
  Delta = S - A11        [the fill step: need Delta >= 0]

Canonical maps (always well defined: deleting an edge keeps a forest):
  mu_G : c11 -> c10,  (f+j, G+j) -> (f+j, G)
  mu_f : c11 -> c01,  (f+j, G+j) -> (f, G+j)
  mu_G(c11) = {c10-cells whose G-side does NOT connect x,y}; complement
             (non-images) = {c10-cells with x~y in G}; likewise for mu_f.
EXACT decomposition (proved by the two injection/complement identities):
  Delta = P1 + P2,
  P1 = sum_{c in c11} [V(mu_G c) + V(mu_f c) - V(c)]
  P2 = sum_{c10 : x~y in G} [V(c) + V(sigma c)]     (sigma-symmetrised)

Measured laws (n=6, maxH=3; 42,530 contexts):
  S >= 0 (0 violations), A11 >= 0 (0), A11 <= S (0), A00 >= 0 (0),
  Delta >= 0 (0),  P1 >= 0 (0 violations),  P2 >= 0 fails in 137 contexts.
Also recorded as NO-GOs (per-cell versions are false):
  V(c)+V(sigma c) >= 0 for all cells: FALSE (30,796 witnesses)
  V(mu_G c)+V(sigma mu_G c) >= V(c)  : FALSE (30,927)
  V(mu_G c)+V(mu_f c) >= V(c)        : FALSE (15,432)
  A10 >= 0 / A01 >= 0 / A11 <= 0     : FALSE (3834 / 14 / 4705)
  Delta = A00 exactly                : FALSE (1,427 deviations, all even)

Usage: python research/r1441_sandwich_parts.py [n] [maxH]
"""
import sys
import itertools
from collections import Counter

sys.path.insert(0, ".")
sys.path.insert(0, "..")
import importlib.util


def load(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def main(n=6, maxH=3):
    m = load("r1371", "research/r1371_case1_kernel.py")
    g, a, b, y1, y2 = n - 1, 0, 1, 2, 3
    npairs = list(itertools.combinations(range(n - 1), 2))
    star = [(g, y1), (g, y2)]
    stat = Counter()
    mem = {}
    for maskH in range(1 << len(npairs)):
        if bin(maskH).count("1") > maxH:
            continue
        H = [npairs[i] for i in range(len(npairs)) if maskH >> i & 1]
        Nedges = set(H) | set(star)
        cands = [p for p in itertools.combinations(range(n), 2)
                 if p not in Nedges]
        for e in cands:
            entries, edges, mk = m.build_case1(n, H, g, a, b, y1, y2, e)
            k = len(H)
            valid = {(mf, mg): V for (nuH, mf, mg, V) in entries}

            def forest_ok(mask):
                par2 = list(range(n))

                def f2(z):
                    while par2[z] != z:
                        par2[z] = par2[par2[z]]
                        z = par2[z]
                    return z
                for i2, (xx, yy) in enumerate(edges):
                    if mask >> i2 & 1:
                        r1, r2 = f2(xx), f2(yy)
                        if r1 == r2:
                            return False
                        par2[r1] = r2
                return True
            for jj in range(k):
                jx, jy = edges[jj]
                C = {}
                for (nuH, mf, mg, V) in entries:
                    aj = (mf >> jj) & 1
                    bj = (mg >> jj) & 1
                    mu = tuple(nuH[i] for i in range(k) if i != jj)
                    C.setdefault(mu, {}).setdefault((aj, bj),
                                                    []).append((mf, mg, V))
                for mu, cls in C.items():
                    a10 = sum(v for _, _, v in cls.get((1, 0), []))
                    a01 = sum(v for _, _, v in cls.get((0, 1), []))
                    a11 = sum(v for _, _, v in cls.get((1, 1), []))
                    a00 = sum(v for _, _, v in cls.get((0, 0), []))
                    S = a10 + a01
                    D = S - a11
                    P1 = 0
                    for (mf, mg, V) in cls.get((1, 1), []):
                        c1 = (mf, mg & ~(1 << jj))
                        c2 = (mf & ~(1 << jj), mg)
                        P1 += valid[c1] + valid[c2] - V
                    P2 = 0
                    for (mf, mg, V) in cls.get((1, 0), []):
                        # non-image  <=>  the mu_G preimage (mf, mg+j) is not
                        # a census cell, i.e. mg+j fails to be a forest.
                        # (D-166: do NOT use the "x~y in G" comps shortcut --
                        #  star edges participate in the same component test.)
                        if not forest_ok(mg | (1 << jj)):
                            P2 += V + valid.get((mg, mf), 0)
                    stat["ctx"] += 1
                    stat["S_neg"] += 1 if S < 0 else 0
                    stat["A11_neg"] += 1 if a11 < 0 else 0
                    stat["A00_neg"] += 1 if a00 < 0 else 0
                    stat["Delta_neg"] += 1 if D < 0 else 0
                    stat["A11_gt_S"] += 1 if a11 > S else 0
                    stat["P1_neg"] += 1 if P1 < 0 else 0
                    stat["P2_neg"] += 1 if P2 < 0 else 0
                    stat["decomp_fail"] += 1 if (P1 + P2 != D) else 0
                    if P1 + P2 != D and "dec" not in mem:
                        mem["dec"] = (H, e, jj, mu, a10, a01, a11, a00,
                                      D, P1, P2)
                    if D != a00:
                        stat["delta_ne0"] += 1
    print("== R1441 sandwich parts (n=%d, maxH=%d) ==" % (n, maxH))
    for kk in sorted(stat):
        print("   ", kk, stat[kk])
    print("   decomp witness:", mem.get("dec"))


if __name__ == "__main__":
    nn = int(sys.argv[1]) if len(sys.argv) > 1 else 6
    mh = int(sys.argv[2]) if len(sys.argv) > 2 else 3
    main(nn, mh)
