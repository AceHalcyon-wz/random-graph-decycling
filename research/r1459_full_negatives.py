# -*- coding: utf-8 -*-
"""
R1459 -- negative-cell move profile, FULL ledger (all eta=-1 cells,
including ef&~eg (L2) and ~ef&eg (L3) negative cells).

Same move family as R1455 (S1, S2, sigma, T+/T-).  For every c00-cell with
eta == -1 (any ef/eg status), test:
  depth-1 moves: does any legal image have eta >= +1?
  depth-2 (via one intermediate legal cell): if depth-1 fails.
Record per (class, type) the coverage and canonical move.

class: "both" (ef&eg), "L2" (ef&~eg), "L3" (~ef&eg).

Usage: python research/r1459_full_negatives.py [n] [maxH]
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
    m10 = load("r1410", "research/r1410_verify_reduction.py")
    g, a, b, y1, y2 = n - 1, 0, 1, 2, 3
    npairs = list(itertools.combinations(range(n - 1), 2))
    star = [(g, y1), (g, y2)]
    stat = Counter()
    percls = {}
    for maskH in range(1 << len(npairs)):
        if bin(maskH).count("1") > maxH:
            continue
        H = [npairs[i] for i in range(len(npairs)) if maskH >> i & 1]
        Nedges = set(H) | set(star)
        cands = [p for p in itertools.combinations(range(n), 2)
                 if p not in Nedges]
        for e in cands:
            entries, edges, mk = m.build_case1(n, H, g, a, b, y1, y2, e)
            mlen = len(edges)
            k = len(H)
            for jj in range(k):
                A = {}
                for (nuH, mf, mg, V) in entries:
                    aj = (mf >> jj) & 1
                    bj = (mg >> jj) & 1
                    mu = tuple(nuH[i] for i in range(k) if i != jj)
                    A.setdefault(mu, {}).setdefault((aj, bj), []).append(
                        (mf, mg, V))
                for mu, cls in A.items():
                    m10d = {(p, q): v for (p, q, v) in cls.get((1, 0), [])}
                    m01d = {(p, q): v for (p, q, v) in cls.get((0, 1), [])}
                    m11d = {(p, q): v for (p, q, v) in cls.get((1, 1), [])}
                    c00 = [(p, q) for (p, q, v) in cls.get((0, 0), [])]
                    if not c00:
                        continue
                    cellset = set(c00)

                    def forest_ok(mask):
                        par = list(range(n))

                        def find(z):
                            while par[z] != z:
                                par[z] = par[par[z]]
                                z = par[z]
                            return z
                        for i2, (xx, yy) in enumerate(edges):
                            if mask >> i2 & 1:
                                r1, r2 = find(xx), find(yy)
                                if r1 == r2:
                                    return False
                                par[r1] = r2
                        return True

                    def eta_of(c):
                        mf, mg = c
                        mf2, mg2 = mf | (1 << jj), mg | (1 << jj)
                        v10 = m10d.get((mf2, mg), 0)
                        v01 = m01d.get((mf, mg2), 0)
                        v11 = m11d.get((mf2, mg2), 0)
                        return v10 + v01 - v11

                    def nbrs(c):
                        mf, mg = c
                        out = []
                        for si in (mlen - 2, mlen - 1):
                            if (mf >> si) & 1:
                                nf, ng = mf & ~(1 << si), mg | (1 << si)
                            else:
                                nf, ng = mf | (1 << si), mg & ~(1 << si)
                            if forest_ok(nf) and forest_ok(ng):
                                out.append(((nf, ng), "S%d" % (si - mlen + 3)))
                        out.append(((mg, mf), "SG"))
                        for i2 in range(k):
                            if i2 == jj:
                                continue
                            inf, ing = (mf >> i2) & 1, (mg >> i2) & 1
                            if inf and not ing:
                                nf, ng = mf & ~(1 << i2), mg | (1 << i2)
                                if forest_ok(nf) and forest_ok(ng):
                                    out.append(((nf, ng), "Tp"))
                            elif ing and not inf:
                                nf, ng = mf | (1 << i2), mg & ~(1 << i2)
                                if forest_ok(nf) and forest_ok(ng):
                                    out.append(((nf, ng), "Tm"))
                        return [(t, mv) for t, mv in out if t in cellset]

                    for c in c00:
                        if eta_of(c) != -1:
                            continue
                        mf, mg = c
                        mf2, mg2 = mf | (1 << jj), mg | (1 << jj)
                        ef = (mf2, mg) in m10d
                        eg = (mf, mg2) in m01d
                        efgl = (mf2, mg2) in m11d
                        if ef and eg:
                            clsname = "both"
                        elif ef:
                            clsname = "L2"
                        else:
                            clsname = "L3"
                        rec = percls.setdefault(clsname, Counter())
                        rec["neg"] += 1
                        best = None
                        for t, mv in nbrs(c):
                            if eta_of(t) >= 1:
                                best = ("d1", mv)
                                break
                        if best:
                            rec["ok_d1"] += 1
                            rec["d1_" + best[1]] += 1
                            continue
                        found = None
                        for t1, mv1 in nbrs(c):
                            for t2, mv2 in nbrs(t1):
                                if eta_of(t2) >= 1:
                                    found = (mv1, mv2)
                                    break
                            if found:
                                break
                        if found:
                            rec["ok_d2"] += 1
                            rec["d2_%s+%s" % found] += 1
                        else:
                            rec["fail"] += 1
    print("== R1459 full negatives move profile (n=%d, maxH=%d) =="
          % (n, maxH))
    for cl, rec in sorted(percls.items()):
        print("   class %-5s: neg=%d  d1=%d  d2=%d  fail=%d"
              % (cl, rec["neg"], rec["ok_d1"], rec["ok_d2"], rec["fail"]))
        for kk in sorted(rec):
            if kk.startswith("d1_") or kk.startswith("d2_"):
                print("      ", kk, rec[kk])


if __name__ == "__main__":
    nn = int(sys.argv[1]) if len(sys.argv) > 1 else 6
    mh = int(sys.argv[2]) if len(sys.argv) > 2 else 2
    main(nn, mh)
