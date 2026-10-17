# -*- coding: utf-8 -*-
"""
R1418 -- bijection skeleton of the "2->1" bucket demotion.

For a fixed edge j and fixed rest-profile mu, let
  c00 = cells with j used by neither side,  c01 / c10 = single use,
  c11 = double use.  Write  V^f(c) := value of (f+j, G),  V^G(c) := (f, G+j),
  V^{fG}(c) := (f+j, G+j).

Established (n=6 exhaustive, maxH=3; value-level, zero failures):

  R1418-A (three bijections, exact):
     A10 = sum_{c in c00, f-extendable} V^f(c)
     A01 = sum_{c in c00, G-extendable} V^G(c)
     A11 = sum_{c in c00, both-extendable} V^{fG}(c)
   (proof two lines each: (f,G)->(f+j,G) is a bijection onto c10.)

  R1418-B (eta identity):  Delta = A01 + A10 - A11 = sum_{c in c00} eta(c),
     eta(c) = 1_f V^f(c) + 1_G V^G(c) - 1_{f and G} V^{fG}(c).
     Measured: eta in {-1, 0, 1, 2}, net positive; hence "2->1" <=> sum eta >= 0.
     Also Delta - A00 = sum chi with chi in {-2,-1,0,1} (95% zero).

  R1418-C (swap no-go): the swap sigma:(f,G)->(G,f) acts on c00 always
     (279164/279164), but the orbit sum eta(c)+eta(sigma c) >= 0 FAILS in
     5356/139582 orbits -> sigma-pairing is NOT sufficient (do not retry).

Usage: python research/r1418_bucket_bijections.py [n] [maxH]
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
    eta_dist = Counter()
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
                    A.setdefault(mu, {}).setdefault((aj, bj), []).append(
                        (mf, mg, V))
                for mu, cls in A.items():
                    m10d = {}
                    m01d = {}
                    m11d = {}
                    for (mf, mg, v) in cls.get((1, 0), []):
                        m10d[(mf, mg)] = v
                    for (mf, mg, v) in cls.get((0, 1), []):
                        m01d[(mf, mg)] = v
                    for (mf, mg, v) in cls.get((1, 1), []):
                        m11d[(mf, mg)] = v
                    c00 = {}
                    for (mf, mg, v) in cls.get((0, 0), []):
                        c00[(mf, mg)] = v
                    a01 = sum(m01d.values())
                    a10 = sum(m10d.values())
                    a11 = sum(m11d.values())
                    a00 = sum(c00.values())
                    sf = sg = sfg = 0
                    eta_sum = 0
                    done = set()
                    for (mf, mg), v in c00.items():
                        mf2 = mf | (1 << jj)
                        mg2 = mg | (1 << jj)
                        ef = (mf2, mg) in m10d
                        eg = (mf, mg2) in m01d
                        efg = (mf2, mg2) in m11d
                        sf += m10d.get((mf2, mg), 0) if ef else 0
                        sg += m01d.get((mf, mg2), 0) if eg else 0
                        sfg += m11d.get((mf2, mg2), 0) if efg else 0
                        eta = ((m10d.get((mf2, mg), 0) if ef else 0)
                               + (m01d.get((mf, mg2), 0) if eg else 0)
                               - (m11d.get((mf2, mg2), 0) if efg else 0))
                        eta_sum += eta
                        eta_dist[eta] += 1
                        if efg != (ef and eg):
                            stat["efg_not_and"] += 1
                        # swap orbit bookkeeping
                        if (mf, mg) in done:
                            continue
                        done.add((mf, mg))
                        if mf == mg:
                            stat["fixed"] += 1
                            if eta >= 0:
                                stat["fixed_ok"] += 1
                            else:
                                stat["fixed_BAD"] += 1
                            continue
                        if (mg, mf) not in c00:
                            stat["no_partner"] += 1
                            continue
                        done.add((mg, mf))
                        mf2b = mg | (1 << jj)
                        mg2b = mf | (1 << jj)
                        ef2 = (mf2b, mf) in m10d
                        eg2 = (mg, mg2b) in m01d
                        eta2 = ((m10d.get((mf2b, mf), 0) if ef2 else 0)
                                + (m01d.get((mg, mg2b), 0) if eg2 else 0)
                                - (m11d.get((mf2b, mg2b), 0)
                                   if (ef2 and eg2) else 0))
                        stat["orbits"] += 1
                        if eta + eta2 >= 0:
                            stat["orbit_ok"] += 1
                        else:
                            stat["orbit_BAD"] += 1
                    stat["rows"] += 1
                    if sf == a10:
                        stat["bij10_ok"] += 1
                    else:
                        stat["bij10_FAIL"] += 1
                    if sg == a01:
                        stat["bij01_ok"] += 1
                    else:
                        stat["bij01_FAIL"] += 1
                    if sfg == a11:
                        stat["bij11_ok"] += 1
                    else:
                        stat["bij11_FAIL"] += 1
                    if eta_sum == a01 + a10 - a11:
                        stat["eta_sum_ok"] += 1
                    else:
                        stat["eta_sum_FAIL"] += 1
                    stat["Delta_viol"] += 1 if (a01 + a10 - a11) < 0 else 0
    print("== R1418 bijection skeleton (n=%d, maxH=%d) ==" % (n, maxH))
    for kk in sorted(stat):
        print("   ", kk, stat[kk])
    print("== eta distribution ==")
    for kk in sorted(eta_dist):
        print("   eta=", kk, ":", eta_dist[kk])


if __name__ == "__main__":
    nn = int(sys.argv[1]) if len(sys.argv) > 1 else 6
    mh = int(sys.argv[2]) if len(sys.argv) > 2 else 3
    main(nn, mh)
