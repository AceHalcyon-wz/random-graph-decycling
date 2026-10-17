# -*- coding: utf-8 -*-
"""
R1429 -- structure dump of the (L2) instances (v1+v2 < 0) for paper proof.

Full-forest domain (S+star forest).  For every such support S with
v1+v2 < 0, dump the four cell type-pairs and the component data of S:
  K1 = comp_S(y1), K2 = comp_S(y2), Cg, Ca, Cb, comp(u), comp(v).

Aggregate by type-signature (v1t, v2t, v3t, v4t) and by component pattern.

Usage: python research/r1429_l2_analysis.py [n] [maxH]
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
    m10 = load("r1410", "research/r1410_verify_reduction.py")
    g, a, b, y1, y2 = n - 1, 0, 1, 2, 3
    npairs = list(itertools.combinations(range(n - 1), 2))
    star = [(g, y1), (g, y2)]
    stat = Counter()
    sigc = Counter()
    compc = Counter()
    for maskH in range(1 << len(npairs)):
        if bin(maskH).count("1") > maxH:
            continue
        H = [npairs[i] for i in range(len(npairs)) if maskH >> i & 1]
        Nedges = set(H) | set(star)
        cands = [p for p in itertools.combinations(range(n), 2)
                 if p not in Nedges]
        for e in cands:
            u, v = e
            k = len(H)
            for nu2 in itertools.product([0, 2], repeat=k):
                S = [H[i] for i in range(k) if nu2[i] == 2]
                L = len(S)
                Esup = list(S) + star
                fs = set(m10.forest_masks(n, Esup))
                full = (1 << (L + 2)) - 1
                if full not in fs:
                    continue
                patterns = [(0b11, 0b00), (0b00, 0b11),
                            (0b01, 0b10), (0b10, 0b01)]
                vals = []
                typs = []
                for Fs, Gs in patterns:
                    mf = ((1 << L) - 1) | (Fs << L)
                    mg = ((1 << L) - 1) | (Gs << L)
                    ft = m10.type_f(Esup, mf, n, u, v, g, a, b)
                    gt = m10.type_g(Esup, mg, n, g, a, b)
                    vals.append(0 if ft == "ux" else m10.TAB[(ft, gt)])
                    typs.append((ft, gt))
                v1, v2, v3, v4 = vals
                if v1 + v2 >= 0:
                    continue
                stat["L2_instances"] += 1
                sigc[(tuple(map(str, typs[0])), tuple(map(str, typs[1])),
                      tuple(map(str, typs[2])), tuple(map(str, typs[3])),
                      v1 + v2, v3 + v4)] += 1
                # component data of S
                par = list(range(n))

                def find(x):
                    while par[x] != x:
                        par[x] = par[par[x]]
                        x = par[x]
                    return x
                for i, (xx, yy) in enumerate(S):
                    r1, r2 = find(xx), find(yy)
                    if r1 != r2:
                        par[r1] = r2
                cs = [find(x) for x in range(n)]
                tag = (cs[g] == cs[a], cs[g] == cs[b], cs[a] == cs[b],
                       cs[y1] == cs[g], cs[y1] == cs[a], cs[y1] == cs[b],
                       cs[y2] == cs[g], cs[y2] == cs[a], cs[y2] == cs[b],
                       cs[u] == cs[a], cs[u] == cs[b], cs[v] == cs[a],
                       cs[v] == cs[b], g in e)
                compc[(tag, v1 + v2, v3 + v4)] += 1
    print("== R1429 (L2) analysis (n=%d, maxH=%d) ==" % (n, maxH))
    for kk in sorted(stat):
        print("   ", kk, stat[kk])
    print("== signatures (v1t,v2t,v3t,v4t,v1+v2,v3+v4) ==")
    for s, c in sigc.most_common(30):
        print("   S", c, s)
    print("== top comp tags (S-sep,ga,gb,ab,K1x,K2x,ux, g-in-e ; sums) ==")
    for s, c in compc.most_common(25):
        print("   C", c, s)


if __name__ == "__main__":
    nn = int(sys.argv[1]) if len(sys.argv) > 1 else 6
    mh = int(sys.argv[2]) if len(sys.argv) > 2 else 3
    main(nn, mh)
