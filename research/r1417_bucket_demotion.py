# -*- coding: utf-8 -*-
"""
R1417 -- per-mu dissection of the "2->1" bucket demotion (Kahn-chain step 3).

Setting (r1371 case-1 kernel, n=6 machine, H subset of pairs({0..4}), stars
(5,2),(5,3), ghost e a non-edge).  Cells are star-complementary forest pairs
(mf, mg); value V = 0 if ft=="ux" else TAB[(ft,gt)].

For a fixed edge j and fixed "rest profile" mu (profile over H minus j):

    A_ab := sum of V over cells whose j-usage is (a,b) in {0,1}^2 and whose
            other coordinates have exponents given by mu.

Then  S(nu - e_j) = A_01 + A_10   and   S(nu) = A_11  for nu = mu plus j->2,
so the "2->1" law is exactly   Delta := A_01 + A_10 - A_11 >= 0.

Findings (n=6 exhaustive, maxH=3, 42530 checks):
  * Delta >= 0 always (zero violations); Delta is always even.
  * A_00 >= 0 always (A_00 = bucket sum of the j-DELETED configuration).
  * Near-identity  Delta = A_00  in 41103/42530 = 96.6%,
    Delta >= A_00 in 41417/42530 = 97.4%;
    deviations Delta - A_00 in {+-2,+-4,+-6,+-8}.

Usage: python research/r1417_bucket_demotion.py [maxH]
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


def main(maxH=3):
    m = load("r1371", "research/r1371_case1_kernel.py")
    n = 6
    g, a, b, y1, y2 = 5, 0, 1, 2, 3
    npairs = list(itertools.combinations(range(5), 2))
    star = [(g, y1), (g, y2)]
    stat = Counter()
    dev = Counter()
    dev_touch = Counter()
    dev_notouch = Counter()
    for maskH in range(1 << len(npairs)):
        if bin(maskH).count("1") > maxH:
            continue
        H = [npairs[i] for i in range(len(npairs)) if maskH >> i & 1]
        Nedges = set(H) | set(star)
        cands = [p for p in itertools.combinations(range(n), 2)
                 if p not in Nedges]
        for e in cands:
            entries, edges, mm2 = m.build_case1(n, H, g, a, b, y1, y2, e)
            k = len(H)
            for jj in range(k):
                A = {}
                for (nuH, mf, mg, V) in entries:
                    aj = (mf >> jj) & 1
                    bj = (mg >> jj) & 1
                    mu = tuple(nuH[i] for i in range(k) if i != jj)
                    A[(mu, aj, bj)] = A.get((mu, aj, bj), 0) + V
                mus = set(mu for (mu, aj, bj) in A)
                for mu in mus:
                    a00 = A.get((mu, 0, 0), 0)
                    a01 = A.get((mu, 0, 1), 0)
                    a10 = A.get((mu, 1, 0), 0)
                    a11 = A.get((mu, 1, 1), 0)
                    D = a01 + a10 - a11
                    stat["checks"] += 1
                    if D < 0:
                        stat["Delta_VIOL"] += 1
                    if a00 < 0:
                        stat["A00_VIOL"] += 1
                    if D == a00:
                        stat["D_eq_A00"] += 1
                    if D >= a00:
                        stat["D_ge_A00"] += 1
                    dev[D - a00] += 1
                    jedge = H[jj]
                    touch = (e[0] in jedge) or (e[1] in jedge)
                    (dev_touch if touch else dev_notouch)[D - a00] += 1
    print("== R1417 per-mu 2->1 dissection (n=6, maxH=%d) ==" % maxH)
    for kk in sorted(stat):
        print("   ", kk, stat[kk])
    print("   D==A00 rate: %.4f" % (stat["D_eq_A00"] / max(1, stat["checks"])))
    print("== Delta - A00 distribution ==")
    for kk in sorted(dev):
        print("   ", kk, dev[kk], " (e-touch:", dev_touch[kk],
              " e-notouch:", dev_notouch[kk], ")")


if __name__ == "__main__":
    mh = int(sys.argv[1]) if len(sys.argv) > 1 else 3
    main(mh)
