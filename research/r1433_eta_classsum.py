# -*- coding: utf-8 -*-
"""
R1433 -- class-sum test: aggregate eta sums by abstract cell class.

For each c00-cell c=(f,G) in a context, its eta depends only on
  alpha = partition of {g,a,b,u,v,x,y} by (f + j)-components  ... wait:
  alpha = partition of {g,a,b,u,v,x,y} by f-components (j-extension
          determined by x,y membership);
  beta  = partition of {g,a,b,x,y} by G-components.
(Here x,y = endpoints of j; membership/validity of extensions determined by
the two partitions.)
We canonicalize (alpha,beta) and aggregate eta by class; report classes with
NEGATIVE total and their multiplicity -- if all class sums are >= 0, the fill
step would be provable per abstract class.

Usage: python research/r1433_eta_classsum.py [n] [maxH]
"""
import sys
import itertools
from collections import Counter, defaultdict

sys.path.insert(0, ".")
sys.path.insert(0, "..")
import importlib.util


def load(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def canon(membership):
    """membership: list of comp-ids -> restricted growth string."""
    m = {}
    out = []
    for c in membership:
        if c not in m:
            m[c] = len(m)
        out.append(m[c])
    return tuple(out)


def main(n=6, maxH=3):
    m = load("r1371", "research/r1371_case1_kernel.py")
    m10 = load("r1410", "research/r1410_verify_reduction.py")
    g, a, b, y1, y2 = n - 1, 0, 1, 2, 3
    npairs = list(itertools.combinations(range(n - 1), 2))
    star = [(g, y1), (g, y2)]
    stat = Counter()
    classsum = defaultdict(int)
    classcnt = defaultdict(int)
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
            for jj in range(k):
                jf = edges[jj]
                x, y = jf
                A = {}
                for (nuH, mf, mg, V) in entries:
                    aj = (mf >> jj) & 1
                    bj = (mg >> jj) & 1
                    mu = tuple(nuH[i] for i in range(k) if i != jj)
                    A.setdefault(mu, {}).setdefault((aj, bj), []).append(
                        (mf, mg, V))
                for mu, cls in A.items():
                    c00 = cls.get((0, 0), [])
                    if not c00:
                        continue
                    m10d = {(p, q): v for (p, q, v) in cls.get((1, 0), [])}
                    m01d = {(p, q): v for (p, q, v) in cls.get((0, 1), [])}
                    m11d = {(p, q): v for (p, q, v) in cls.get((1, 1), [])}
                    for (mf, mg, v) in c00:
                        mf2 = mf | (1 << jj)
                        mg2 = mg | (1 << jj)
                        ef = (mf2, mg) in m10d
                        eg = (mf, mg2) in m01d
                        efg = (mf2, mg2) in m11d
                        V10 = m10d.get((mf2, mg), 0) if ef else 0
                        V01 = m01d.get((mf, mg2), 0) if eg else 0
                        V11 = m11d.get((mf2, mg2), 0) if efg else 0
                        eta = V10 + V01 - V11

                        def comps_of(mask):
                            par = list(range(n))

                            def find(z):
                                while par[z] != z:
                                    par[z] = par[par[z]]
                                    z = par[z]
                                return z
                            for i2, (xx, yy) in enumerate(edges):
                                if mask >> i2 & 1:
                                    r1, r2 = find(xx), find(yy)
                                    if r1 != r2:
                                        par[r1] = r2
                            return par
                        pf = comps_of(mf)
                        pg = comps_of(mg)
                        alpha = canon([pf[t] for t in
                                       (g, a, b, 3 * 0 + x, y)])  # placeholder
                        # build alpha over {g,a,b,u,v,x,y}:
                        labs7 = (g, a, b, e[0], e[1], x, y)
                        alpha = canon([pf[t] for t in labs7])
                        labs5 = (g, a, b, x, y)
                        beta = canon([pg[t] for t in labs5])
                        classsum[(alpha, beta)] += eta
                        classcnt[(alpha, beta)] += 1
    print("== R1433 eta class sums (n=%d, maxH=%d) ==" % (n, maxH))
    neg_classes = [(k, v) for k, v in classsum.items() if v < 0]
    print("   classes:", len(classsum),
          " negative-sum classes:", len(neg_classes))
    for k, v in sorted(neg_classes, key=lambda t: t[1])[:20]:
        print("   NEGSUM", v, "cnt", classcnt[k], k)
    pos = sum(1 for v in classsum.values() if v > 0)
    zer = sum(1 for v in classsum.values() if v == 0)
    print("   pos-sum classes:", pos, " zero-sum:", zer)


if __name__ == "__main__":
    nn = int(sys.argv[1]) if len(sys.argv) > 1 else 6
    mh = int(sys.argv[2]) if len(sys.argv) > 2 else 3
    main(nn, mh)
