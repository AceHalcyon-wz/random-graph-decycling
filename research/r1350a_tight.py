# -*- coding: utf-8 -*-
"""
R1350-A -- structure of the TIGHT spots C11(e) = 0 (45.7% of points).

Hypothesis search: is C11(e) = 0 pinned to a simple structural property
of supp(e) (the edge set with positive exponent)?
Classify each (config, e):
  acyc = is supp(e) a forest (in H)?
  val  = C11(e).
Report the 2x2 table (acyclic/non) x (val>0 / val=0 / absent) plus, among
non-tight acyclic ones, the min margin and example.

Usage: python research/r1350a_tight.py 5 300
"""
import sys
import itertools
import random
from collections import Counter

sys.path.insert(0, ".")
sys.path.insert(0, "..")
from r1349f_budget2 import build_parts  # noqa: E402


def is_forest_edges(n, edges):
    par = list(range(n))

    def find(x):
        while par[x] != x:
            par[x] = par[par[x]]
            x = par[x]
        return x
    for (u, v) in edges:
        ru, rv = find(u), find(v)
        if ru == rv:
            return False
        par[ru] = rv
    return True


def main(nmax=5, trials=300, seed=1350):
    rnd = random.Random(seed)
    st = Counter()
    cfg = 0
    ex = []
    for n in range(5, nmax + 1):
        for g in range(n):
            rest = [v for v in range(n) if v != g]
            allp = list(itertools.combinations(range(n), 2))
            free = [(u, v) for (u, v) in allp if g not in (u, v)]
            for mm in range(1, min(8, len(free)) + 1):
                for eset in itertools.combinations(free, mm):
                    if rnd.random() > 0.5:
                        continue
                    for a, b, y1, y2 in itertools.permutations(rest, 4):
                        if not (a < b and y1 < y2):
                            continue
                        if cfg >= trials:
                            break
                        try:
                            (PC, PS, PB, NA, NB) = build_parts(
                                n, list(eset), g, a, b, y1, y2)
                        except Exception:           # noqa: BLE001
                            continue
                        cfg += 1
                        keys = set(PC) | set(PS) | set(PB) | set(NA) | set(NB)
                        for e in keys:
                            val = (PC.get(e, 0) + PS.get(e, 0)
                                   + PB.get(e, 0) - NA.get(e, 0)
                                   - NB.get(e, 0))
                            supp = [list(eset)[i] for i, ex_ in
                                    enumerate(e) if ex_ > 0]
                            acyc = is_forest_edges(n, supp)
                            tag = ("acyc" if acyc else "cyc")
                            if val > 0:
                                st[tag + "_pos"] += 1
                                if acyc and len(ex) < 5:
                                    ex.append((n, list(eset),
                                               (g, a, b, y1, y2), e, val))
                            elif val == 0:
                                st[tag + "_zero"] += 1
                            else:
                                st[tag + "_neg"] += 1
                    if cfg >= trials:
                        break
                if cfg >= trials:
                    break
            if cfg >= trials:
                break
        print(f"[tight] n={n}: cfg={cfg} {dict(st)}", flush=True)
        if cfg >= trials:
            break
    print("== tight summary ==", dict(st), flush=True)
    for e_ in ex:
        print("acyc-pos example:", e_[0], e_[1], e_[2], "e=", e_[3],
              "val=", e_[4], flush=True)
    return st


if __name__ == "__main__":
    nmax = int(sys.argv[1]) if len(sys.argv) > 1 else 5
    tr = int(sys.argv[2]) if len(sys.argv) > 2 else 300
    main(nmax, tr)
