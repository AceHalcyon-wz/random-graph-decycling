# -*- coding: utf-8 -*-
"""
R1442 -- closed-form eta identity (candidate lemma) for the single-step fill
inequality of the R1420 fill chain (B_11 route).

Setting: identical to r1437 / r1418 (r1371 case-1 kernel).  Context =
(H, e, j, mu); c00-cells; per-cell
    eta(c) = V10 + V01 - V11
with V from TAB and V := 0 when type_f == "ux".

Conjectured closed form.  With connection types
    X  = tf(mf+j),   Xp = tf(mf),   Y = tg(mg),   Yp = tg(mg+j),
per-type scalars p = [g not~ a], q = [g not~ b], r = [type == 'ab'], and
    W(f,g) = -(p_f - p_g)(q_f - q_g) + r_f + r_g,
    ef = [mf+j is a forest],  eg = [mg+j is a forest],
the exact identity should be
    eta = 1[ef]*W'(X, Y) + 1[eg]*W'(Xp, Yp) - 1[ef*eg]*W'(X, Yp),
where W'(f, g) = 0 if f == 'ux' (the V:=0 rule on the f-side type only),
W' = W otherwise.

Equivalently, in the nondegenerate case (ef = eg = 1, no ux on the f-side):
    eta = W(X, Y) + W(Xp, Yp) - W(X, Yp)
        = -Dp1*Dq1 - Dp2*Dq2 + Dp3*Dq3 + r(Xp) + r(Y)
with Dp1 = p(X)-p(Y), Dp2 = p(Xp)-p(Yp), Dp3 = p(X)-p(Yp) and Dq*
analogous.  (The two quadratic pairs p(X)*q(X) etc. cancel exactly;
also r(X) and r(Yp) cancel -- the "high-order exact cancellation".)

Mode: check [n] [maxH]   (default 6 3)

Usage: python research/r1442_eta_formula.py [n] [maxH]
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


P_OF = {"gab": 0, "ga": 0, "gb": 1, "ab": 1, "sep": 1}
Q_OF = {"gab": 0, "ga": 1, "gb": 0, "ab": 1, "sep": 1}
R_OF = {"gab": 0, "ga": 0, "gb": 0, "ab": 1, "sep": 0}


def W(f, g):
    return -(P_OF[f] - P_OF[g]) * (Q_OF[f] - Q_OF[g]) + R_OF[f] + R_OF[g]


def Wp(f, g):
    return 0 if f == "ux" else W(f, g)


def main(n=6, maxH=3):
    m = load("r1371", "research/r1371_case1_kernel.py")
    m10 = load("r1410", "research/r1410_verify_reduction.py")
    g, a, b, y1, y2 = n - 1, 0, 1, 2, 3
    npairs = list(itertools.combinations(range(n - 1), 2))
    star = [(g, y1), (g, y2)]
    stat = Counter()
    bad = []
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
                    for (mf, mg) in c00:
                        mf2, mg2 = mf | (1 << jj), mg | (1 << jj)
                        ef = (mf2, mg) in m10d
                        eg = (mf, mg2) in m01d
                        efg = (mf2, mg2) in m11d
                        eta_mach = ((m10d.get((mf2, mg), 0) if ef else 0)
                                    + (m01d.get((mf, mg2), 0) if eg else 0)
                                    - (m11d.get((mf2, mg2), 0) if efg else 0))
                        # formula
                        X = m10.type_f(edges, mf2, n, e[0], e[1], g, a, b)
                        Xp = m10.type_f(edges, mf, n, e[0], e[1], g, a, b)
                        Y = m10.type_g(edges, mg, n, g, a, b)
                        Yp = m10.type_g(edges, mg2, n, g, a, b)
                        eta_f = (1 if ef else 0) * Wp(X, Y)
                        eta_g = (1 if eg else 0) * Wp(Xp, Yp)
                        eta_fg = (1 if (ef and eg) else 0) * Wp(X, Yp)
                        eta_form = eta_f + eta_g - eta_fg
                        if eta_form != eta_mach:
                            stat["mismatch"] += 1
                            if len(bad) < 8:
                                bad.append((n, H, e, jj, mu, (mf, mg),
                                            X, Xp, Y, Yp, ef, eg,
                                            eta_mach, eta_form))
                        else:
                            stat["ok"] += 1
                        # d-form cross-check (only nondegenerate, no ux)
                        if ef and eg and X != "ux" and Xp != "ux":
                            d1 = ((P_OF[X] != P_OF[Yp]) + (Q_OF[X] != Q_OF[Yp]))
                            d2 = ((P_OF[X] != P_OF[Y]) + (Q_OF[X] != Q_OF[Y]))
                            d3 = ((P_OF[Xp] != P_OF[Yp]) + (Q_OF[Xp] != Q_OF[Yp]))
                            dform = d1 - d2 - d3 + R_OF[Xp] + R_OF[Y]
                            stat["dform_%s" % ("ok" if dform == eta_mach
                                               else "bad")] += 1
    print("== R1442 eta formula (n=%d, maxH=%d) ==" % (n, maxH))
    for kk in sorted(stat):
        print("   ", kk, stat[kk])
    for r in bad:
        print("   BAD", r)


if __name__ == "__main__":
    nn = int(sys.argv[1]) if len(sys.argv) > 1 else 6
    mh = int(sys.argv[2]) if len(sys.argv) > 2 else 3
    main(nn, mh)
