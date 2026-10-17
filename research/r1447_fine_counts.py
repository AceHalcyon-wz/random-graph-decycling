# -*- coding: utf-8 -*-
"""
R1447 -- candidate fine-grained inequalities for A11 >= 0 (the grid ledger).

For each context (H,e,j,mu), count over c11-cells (ux cells skipped):
  n_gsep  = #(gab,sep)      n_sepg  = #(sep,gab)
  n_absep = #(ab,sep)       n_sepab = #(sep,ab)
  n_gagb  = #(ga,gb)+#(gb,ga)
  n_abx   = #(f=ab,g!=gab) + #(g=ab,f!=gab)   [= R - #{gab-ab crossings}]
  n_abab  = #(ab,ab)

Identities verified in this run:
  A11 == B + R - A with A = n_gsep+n_sepg+n_gabab+n_abgab.
Candidate fine inequalities (report violation counts):
  G  : n_gsep + n_sepg <= n_gagb + n_abx            [= A11>=0 after cancelling M]
  C1 : n_gsep <= n_absep + n_gagb
  C2 : n_sepg <= n_sepab + n_gagb
  C3 : n_gsep <= n_absep + n_abx
  C4 : n_sepg <= n_sepab + n_abx
  C5 : n_gsep + n_sepg <= n_absep + n_sepab + n_gagb
  C6 : n_gsep <= n_absep + n_gagb + n_abab
  C7 : n_sepg <= n_sepab + n_gagb + n_abab
  C8 : n_gsep + n_sepg <= n_gagb + n_abx + n_abab
Also dump the global grid-count census.

Usage: python research/r1447_fine_counts.py [n] [maxH]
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
    grid = Counter()
    worstG = (0, None)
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
                for mu, cls in A.items():
                    m11d = {(p, q): v for (p, q, v) in cls.get((1, 1), [])}
                    if not m11d:
                        continue
                    cnt = Counter()
                    A11 = 0
                    for (mf, mg), v in m11d.items():
                        tf = m10.type_f(edges, mf, n, e[0], e[1], g, a, b)
                        tg = m10.type_g(edges, mg, n, g, a, b)
                        if tf == "ux":
                            continue
                        cnt[(tf, tg)] += 1
                        grid[(tf, tg)] += 1
                        A11 += v
                    n_gsep = cnt[("gab", "sep")]
                    n_sepg = cnt[("sep", "gab")]
                    n_absep = cnt[("ab", "sep")]
                    n_sepab = cnt[("sep", "ab")]
                    n_gagb = cnt[("ga", "gb")] + cnt[("gb", "ga")]
                    n_abab = cnt[("ab", "ab")]
                    n_abx = (sum(cnt[("ab", x)] for x in ("ga", "gb", "ab",
                                                          "sep"))
                             + sum(cnt[(y, "ab")] for y in ("ga", "gb",
                                                            "ab", "sep")))
                    M = cnt[("gab", "ab")] + cnt[("ab", "gab")]
                    R = (sum(cnt[(f2, x2)] for f2 in ("gab", "ga", "gb",
                                                      "ab", "sep")
                             for x2 in ("ab",)) +
                         sum(cnt[(x3, g2)] for g2 in ("gab", "ga", "gb",
                                                      "ab", "sep")
                             for x3 in ("ab",)))
                    stat["ctx"] += 1
                    if A11 != n_gagb + R - (n_gsep + n_sepg + M):
                        stat["identity_fail"] += 1
                    tests = {
                        "G": n_gsep + n_sepg <= n_gagb + n_abx,
                        "C1": n_gsep <= n_absep + n_gagb,
                        "C2": n_sepg <= n_sepab + n_gagb,
                        "C3": n_gsep <= n_absep + n_abx,
                        "C4": n_sepg <= n_sepab + n_abx,
                        "C5": n_gsep + n_sepg <= (n_absep + n_sepab
                                                  + n_gagb),
                        "C6": n_gsep <= n_absep + n_gagb + n_abab,
                        "C7": n_sepg <= n_sepab + n_gagb + n_abab,
                        "C8": n_gsep + n_sepg <= n_gagb + n_abx + n_abab,
                    }
                    for tn, ok in tests.items():
                        if not ok:
                            stat[tn + "_viol"] += 1
                    slack = (n_gagb + n_abx) - (n_gsep + n_sepg)
                    if slack < worstG[0] or worstG[1] is None:
                        if slack <= worstG[0]:
                            worstG = (slack, (n, H, e, jj, mu,
                                              dict(cnt)))
    print("== R1447 fine counts (n=%d, maxH=%d) ==" % (n, maxH))
    for kk in sorted(stat):
        print("   ", kk, stat[kk])
    print("   worst G slack =", worstG[0])
    if worstG[1]:
        print("   worst ctx:", worstG[1][:5])
        print("   worst cnt:", worstG[1][5])
    print("   -- global grid census (top 30) --")
    for kk, c in grid.most_common(30):
        print("     %-14s %d" % (str(kk), c))


if __name__ == "__main__":
    nn = int(sys.argv[1]) if len(sys.argv) > 1 else 6
    mh = int(sys.argv[2]) if len(sys.argv) > 2 else 3
    main(nn, mh)
