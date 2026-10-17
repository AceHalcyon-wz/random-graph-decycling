# -*- coding: utf-8 -*-
"""
R1350-B -- symmetrized pairwise kernel of C11.

C11(e) = sum over UNORDERED forest pairs {F,G} with e(F,G)=e of
  Omega(F,G) := w(F,G) + w(G,F),
  w(F,G) = sigma2(F)tau1(G) + sigma1(F)tau2(G)      (cross, PosA_cross)
         + W(G)                                      (PosA_same + PosB - NegA)
         - Y12(F)*AB(G)                              (NegB)
  W(G) = [P1](G)+[P2](G)+[M](G)-[J1](G)-[J2](G),
  M = merged-block view non-all-connected class on {y1!~y2}.

If Omega >= 0 for every unordered pair --> C11 coefficientwise >= 0
follows by summing.  Test on sampled configurations (n=5).

Usage: python research/r1350b_sympair.py 5 100
"""
import sys
import itertools
import random
from collections import Counter

sys.path.insert(0, ".")
sys.path.insert(0, "..")
from r1341b_level3_lowerbound import forests, comps


def classify(n, H, mask, a, b, y1, y2):
    """return per-forest class tuple used by w(F,G).

    NOTE the weight of the merged-block classes:  M~ = S~ + 2 P~ + Ta~ + Tb~
    (the 2 P~ factor is essential -- missing it was the R1350 debut bug).
    """
    find = comps(n, H, mask)
    sig1 = 1.0 if find(b) == find(y1) else 0.0   # b~y1
    sig2 = 1.0 if find(b) == find(y2) else 0.0   # b~y2
    tau1 = 1.0 if find(a) == find(y1) else 0.0   # a~y1
    tau2 = 1.0 if find(a) == find(y2) else 0.0   # a~y2
    ab = find(a) == find(b)
    j1 = 1.0 if (ab and find(a) == find(y1)) else 0.0
    j2 = 1.0 if (ab and find(a) == find(y2)) else 0.0
    p1 = 1.0 if (ab and find(y1) != find(a)) else 0.0
    p2 = 1.0 if (ab and find(y2) != find(a)) else 0.0
    ysep = find(y1) != find(y2)
    Xa = (find(y1) == find(a)) or (find(y2) == find(a))
    Xb = (find(y1) == find(b)) or (find(y2) == find(b))
    # merged-block classes (only on y1!~y2 forests)
    tS = tP = tTa = tTb = 0.0
    if ysep and not (Xa and Xb):
        if Xa:
            tTa = 1.0
        elif Xb:
            tTb = 1.0
        elif ab:
            tP = 1.0
        else:
            tS = 1.0
    Mw = tS + 2.0 * tP + tTa + tTb
    W = p1 + p2 + Mw - j1 - j2
    return dict(sig1=sig1, sig2=sig2, tau1=tau1, tau2=tau2,
                Y12=1.0 if ysep else 0.0, AB=1.0 if not ab else 0.0,
                W=W)


def kernel(cf, cg):
    return (cf["sig2"] * cg["tau1"] + cf["sig1"] * cg["tau2"]
            + cg["W"] - cf["Y12"] * cg["AB"])


def main(nmax=5, trials=100, seed=1350):
    rnd = random.Random(seed)
    st = Counter()
    cfg = 0
    ex = []
    for n in range(5, nmax + 1):
        for g in range(n):
            rest = [v for v in range(n) if v != g]
            allp = list(itertools.combinations(range(n), 2))
            free = [(u, v) for (u, v) in allp if g not in (u, v)]
            for mm in range(1, min(7, len(free)) + 1):
                for eset in itertools.combinations(free, mm):
                    if rnd.random() > 0.5:
                        continue
                    for a, b, y1, y2 in itertools.permutations(rest, 4):
                        if not (a < b and y1 < y2):
                            continue
                        if cfg >= trials:
                            break
                        configs = []
                        try:
                            for mask in forests(n, list(eset)):
                                configs.append(classify(n, list(eset), mask,
                                                        a, b, y1, y2))
                        except Exception:           # noqa: BLE001
                            continue
                        cfg += 1
                        L = len(configs)
                        for i in range(L):
                            for j in range(i, L):
                                om = (kernel(configs[i], configs[j])
                                      + kernel(configs[j], configs[i]))
                                if om < -1e-12:
                                    st["neg"] += 1
                                    if len(ex) < 5:
                                        ex.append((n, list(eset),
                                                   (a, b, y1, y2), i, j, om))
                                elif om == 0:
                                    st["zero"] += 1
                                else:
                                    st["pos"] += 1
                        st["pairs"] += L * (L + 1) // 2
                    if cfg >= trials:
                        break
                if cfg >= trials:
                    break
            if cfg >= trials:
                break
        print(f"[sympair] n={n}: cfg={cfg} {dict(st)}", flush=True)
        if cfg >= trials:
            break
    print("== sympair summary ==", dict(st), flush=True)
    for e_ in ex:
        print("neg pair:", e_, flush=True)
    return st


if __name__ == "__main__":
    nmax = int(sys.argv[1]) if len(sys.argv) > 1 else 5
    tr = int(sys.argv[2]) if len(sys.argv) > 2 else 100
    main(nmax, tr)
