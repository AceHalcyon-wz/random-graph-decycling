# -*- coding: utf-8 -*-
"""
R1349-B -- the d2-LADDER conjecture (corrected K-3 form).

Conjecture (ladder form of K-3 / R1342(b)):
   [d1^2 d2^j] D_g  =  [w^j] D_{y1}( H + {y1y2; weight w} )   for all j >= 0,
and symmetrically
   [d1^j d2^2] D_g  =  [w^j] D_{y2}( H + {y1y2; weight w} ).

j = 0 recovers  C20 = D_{y1}(H)  and  C02 = D_{y2}(H).
j = 1,2 give C21, C12, C22 as edge-derivatives of lower-level D-objects
(one degree of freedom less).

The transported edge y1y2 is a SEPARATE variable (parallel edge if an
H-edge y1y2 already exists) -- independent-variable treatment.

Checks j = 0,1,2 on both sides; coefficient-level polynomial equality.

Usage: python research/r1349b_keyladder.py 5 300
"""
import sys
import itertools
import random

sys.path.insert(0, ".")
sys.path.insert(0, "..")
from r1341b_level3_lowerbound import padd
from r1341l_second_coeff import Dg_poly


def norm(P):
    return {e: c for e, c in P.items() if c != 0}


def extract_keys(Dg, mH):
    keys = {}
    for e, c in Dg.items():
        key = (e[mH], e[mH + 1])
        keys.setdefault(key, {})
        padd(keys[key], e[:mH], c)
    return {k: norm(v) for k, v in keys.items()}


def extract_levels(Dp, mHp, idx_edge):
    lvl = {}
    for e, c in Dp.items():
        j = e[idx_edge]
        coord = tuple(x for i, x in enumerate(e) if i != idx_edge)
        lvl.setdefault(j, {})
        padd(lvl[j], coord, c)
    return {k: norm(v) for k, v in lvl.items()}


def probe(n, H, g, a, b, y1, y2):
    Dg, mH = Dg_poly(n, H, g, a, b, [y1, y2])
    keys = extract_keys(Dg, mH)
    # side y1: H+{y1y2}, centre y1
    Hp1 = H + [(y1, y2)]
    Dp1, _ = Dg_poly(n, Hp1, y1, a, b, [])
    lv1 = extract_levels(Dp1, None, len(H))
    # side y2: H+{y1y2}, centre y2
    Dp2, _ = Dg_poly(n, Hp1, y2, a, b, [])
    lv2 = extract_levels(Dp2, None, len(H))
    res = []
    for j in (0, 1, 2):
        okA = keys.get((2, j), {}) == lv1.get(j, {})
        okB = keys.get((j, 2), {}) == lv2.get(j, {})
        res.append((f"2,j={j}", okA))
        res.append((f"j,2={j}", okB))
    return res


def main(nmax=5, trials=300, seed=1349):
    rnd = random.Random(seed)
    agg = {}
    bad = []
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
                            rs = probe(n, list(eset), g, a, b, y1, y2)
                        except Exception:               # noqa: BLE001
                            continue
                        cfg += 1
                        for tag, ok in rs:
                            agg[tag] = agg.get(tag, 0) + (1 if ok else 0)
                        if not all(ok for _, ok in rs) and len(bad) < 6:
                            bad.append((n, list(eset), (g, a, b, y1, y2),
                                        [(t, ok) for t, ok in rs]))
                    if cfg >= trials:
                        break
                if cfg >= trials:
                    break
            if cfg >= trials:
                break
        print(f"[ladder] n={n} cfg={cfg}: {agg}", flush=True)
        if cfg >= trials:
            break
    print("== ladder summary ==", agg, "cfg =", cfg, flush=True)
    for b in bad:
        print("MISMATCH:", b[0], b[1], b[2], [(t, ok) for t, ok in b[3]],
              flush=True)
    return agg


if __name__ == "__main__":
    nmax = int(sys.argv[1]) if len(sys.argv) > 1 else 5
    tr = int(sys.argv[2]) if len(sys.argv) > 2 else 300
    main(nmax, tr)
