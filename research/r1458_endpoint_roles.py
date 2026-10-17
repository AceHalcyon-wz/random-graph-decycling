# -*- coding: utf-8 -*-
"""
R1458 -- endpoint-role census of negative cells.

For every double-extendable non-ux cell with eta = -1, record the ROLE of
the two endpoints of j: which of {g,a,b,u,v,other} they are exactly, plus
the transition type (X',X,Y,Y').  Aggregate to find the structural law
that will drive the canonical move rule.

Runs per (config, e, j, mu); j's endpoints = edges[jj].

Usage: python research/r1458_endpoint_roles.py [n] [maxH]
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


def role(x, g, a, b, u, v):
    if x == g:
        return "g"
    if x == a:
        return "a"
    if x == b:
        return "b"
    if x == u:
        return "u"
    if x == v:
        return "v"
    return "o"


def main(n=6, maxH=3):
    m = load("r1371", "research/r1371_case1_kernel.py")
    m10 = load("r1410", "research/r1410_verify_reduction.py")
    g, a, b, y1, y2 = n - 1, 0, 1, 2, 3
    npairs = list(itertools.combinations(range(n - 1), 2))
    star = [(g, y1), (g, y2)]
    stat = Counter()
    joint = Counter()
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
                A = {}
                for (nuH, mf, mg, V) in entries:
                    aj = (mf >> jj) & 1
                    bj = (mg >> jj) & 1
                    mu = tuple(nuH[i] for i in range(k) if i != jj)
                    A.setdefault(mu, {}).setdefault((aj, bj), []).append(
                        (mf, mg, V))
                x, y = edges[jj]
                rx = role(x, g, a, b, e[0], e[1])
                ry = role(y, g, a, b, e[0], e[1])
                for mu, cls in A.items():
                    m10d = {(p, q): v for (p, q, v) in cls.get((1, 0), [])}
                    m01d = {(p, q): v for (p, q, v) in cls.get((0, 1), [])}
                    m11d = {(p, q): v for (p, q, v) in cls.get((1, 1), [])}
                    c00 = [(p, q) for (p, q, v) in cls.get((0, 0), [])]
                    for (mf, mg) in c00:
                        mf2, mg2 = mf | (1 << jj), mg | (1 << jj)
                        if not ((mf2, mg) in m10d and (mf, mg2) in m01d
                                and (mf2, mg2) in m11d):
                            continue
                        Xp = m10.type_f(edges, mf, n, e[0], e[1], g, a, b)
                        X = m10.type_f(edges, mf2, n, e[0], e[1], g, a, b)
                        Y = m10.type_g(edges, mg, n, g, a, b)
                        Yp = m10.type_g(edges, mg2, n, g, a, b)
                        if X == "ux" or Xp == "ux":
                            continue
                        eta = (m10d[(mf2, mg)] + m01d[(mf, mg2)]
                               - m11d[(mf2, mg2)])
                        if eta != -1:
                            continue
                        stat["neg"] += 1
                        joint[(rx, ry, (Xp, X, Y, Yp))] += 1
                        stat["role_%s%s" % (rx, ry)] += 1
    print("== R1458 endpoint roles of negative cells (n=%d, maxH=%d) =="
          % (n, maxH))
    for kk in sorted(stat):
        print("   ", kk, stat[kk])
    print("   -- (rx, ry, type) joint census (top 40) --")
    for kk, c in joint.most_common(40):
        print("     %-30s %d" % (str(kk), c))


if __name__ == "__main__":
    nn = int(sys.argv[1]) if len(sys.argv) > 1 else 6
    mh = int(sys.argv[2]) if len(sys.argv) > 2 else 3
    main(nn, mh)
