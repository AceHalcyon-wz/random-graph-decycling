# -*- coding: utf-8 -*-
"""
R1349-G -- rescue-quadrant structure of the s1/s2 split.

For each (config, e): s1(e), s2(e) as in R1349-F; C11(e) = s1+s2 >= 0.
Classify quadrants:
  (s1<0, s2>=0): rescue by s2 ("R2")
  (s1>=0, s2<0): rescue by s1 ("R1")
  (both >=0)   : "ok"
  (both <0)    : impossible (check should be 0)
Hypothesis: for s2<0 points, s1(e) >= -s2(e) with equality possible
(tight).  Report counts and the smallest margins |s1+s2| with their
quadrant.

Usage: python research/r1349g_quadrant.py 5 300
"""
import sys
import itertools
import random
from collections import Counter

sys.path.insert(0, ".")
sys.path.insert(0, "..")
sys.path.insert(0, "r1349f_budget2")
from r1349f_budget2 import build_parts  # noqa: E402


def main(nmax=5, trials=300, seed=1349):
    rnd = random.Random(seed)
    st = Counter()
    cfg = 0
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
                            s1 = PB.get(e, 0) - NA.get(e, 0)
                            s2 = (PC.get(e, 0) + PS.get(e, 0)
                                  - NB.get(e, 0))
                            c11 = s1 + s2
                            if s1 < 0 and s2 >= 0:
                                st["R2"] += 1
                            elif s1 >= 0 and s2 < 0:
                                st["R1"] += 1
                            elif s1 >= 0 and s2 >= 0:
                                st["ok"] += 1
                            else:
                                st["both_neg"] += 1
                            if c11 < 0:
                                st["c11neg"] += 1
                            if c11 == 0:
                                st["tight"] += 1
                    if cfg >= trials:
                        break
                if cfg >= trials:
                    break
            if cfg >= trials:
                break
        print(f"[quad] n={n}: cfg={cfg} {dict(st)}", flush=True)
        if cfg >= trials:
            break
    print("== quadrant summary ==", dict(st), flush=True)
    return st


if __name__ == "__main__":
    nmax = int(sys.argv[1]) if len(sys.argv) > 1 else 5
    tr = int(sys.argv[2]) if len(sys.argv) > 2 else 300
    main(nmax, tr)
