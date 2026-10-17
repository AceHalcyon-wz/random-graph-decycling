# -*- coding: utf-8 -*-
"""
R1354-A -- the B-lemma: edge-insertion first-order coefficient of C11.

THEOREM CANDIDATE (three-term recursion):
    C11(N + e) = C11(N) + w_e * B_e(N) + w_e^2 * C11(N/e)
for internal edges e (contraction = merge endpoints, markers remapped).
B_e(N) = first-order coefficient.

LEMMA CANDIDATE (B-lemma):  B_e(N) is coefficientwise >= 0 in the other
edge weights, for every N, e and marker placement.

If both hold: C11 >=coeff 0 follows by double recursion (delete+contract)
from the edgeless base case C11 == 0.

This script: exhaustive-ish scan over configs; for each new edge e
(placed in several positions: ordinary-ordinary, marker-ordinary,
parallel, pendant/leaf, etc.), verify C0/C2 identity and B >=coeff 0.

Usage: python research/r1354a_b_lemma.py [trials]
"""
import sys
import itertools
import random

sys.path.insert(0, ".")
sys.path.insert(0, "..")
from r1341l_second_coeff import Dg_poly


def c11_poly_dict(n, H, g, a, b, y1, y2):
    Dg, mH = Dg_poly(n, H, g, a, b, [y1, y2])
    out = {}
    for e, c in Dg.items():
        if e[mH] == 1 and e[mH + 1] == 1:
            key = e[:mH]
            out[key] = out.get(key, 0) + c
    return {k: v for k, v in out.items() if v != 0}


def split_by_idx(P, idx):
    lvl = {}
    for e, c in P.items():
        j = e[idx]
        rest = tuple(x for i, x in enumerate(e) if i != idx)
        lvl.setdefault(j, {})
        lvl[j][rest] = lvl[j].get(rest, 0) + c
    return {k: {e: c for e, c in v.items() if c != 0}
            for k, v in lvl.items()}


def check_edge(n, H, g, a, b, y1, y2, e):
    """returns (ok0, ok2, Bneg, Bmin)."""
    H_e = H + [e]
    C_plus = c11_poly_dict(n, H_e, g, a, b, y1, y2)
    lvl = split_by_idx(C_plus, len(H))
    C0 = lvl.get(0, {})
    C1 = lvl.get(1, {})
    C2 = lvl.get(2, {})
    C_base = c11_poly_dict(n, H, g, a, b, y1, y2)
    # contraction: merge e[1] -> e[0] (assume e[0] < e[1])
    u, v = e
    base_c = [(x if x != v else u, y if y != v else u) for (x, y) in H]
    # normalize edge orientation
    base_c = [(min(x, y), max(x, y)) for (x, y) in base_c]
    gc = g if g != v else u
    ac = a if a != v else u
    bc = b if b != v else u
    y1c = y1 if y1 != v else u
    y2c = y2 if y2 != v else u
    C_contr = c11_poly_dict(n, base_c, gc, ac, bc, y1c, y2c)
    ok0 = (C0 == C_base)
    ok2 = (C2 == C_contr)
    negs = sum(1 for c in C1.values() if c < 0)
    bmin = min(C1.values()) if C1 else 0
    return ok0, ok2, negs, bmin


def main(trials=400, seed=1354):
    rnd = random.Random(seed)
    st = {"cfg": 0, "ok0": 0, "ok2": 0, "Bneg": 0, "Bmin": 10**9}
    ex = []
    cfg = 0
    for n in range(5, 7):
        for trial in range(trials):
            g = rnd.randrange(n)
            rest = [w for w in range(n) if w != g]
            a, b, y1, y2 = rnd.sample(rest, 4)
            allp = [p for p in itertools.combinations(range(n), 2)
                    if g not in p]
            mm = rnd.randint(1, min(7, len(allp)))
            H = sorted(rnd.sample(allp, mm))
            # candidate edges to add: pick e not in H (may be parallel)
            cands = [p for p in allp if p not in H] or allp
            e = rnd.choice(cands)
            u, v = min(e), max(e)
            if u == v:
                continue
            try:
                ok0, ok2, negs, bmin = check_edge(
                    n, H, g, a, b, y1, y2, (u, v))
            except Exception as exc:            # noqa: BLE001
                st.setdefault("exc", 0)
                st["exc"] += 1
                continue
            cfg += 1
            st["cfg"] += 1
            st["ok0"] += ok0
            st["ok2"] += ok2
            if negs:
                st["Bneg"] += 1
                if len(ex) < 6:
                    ex.append((n, H, (g, a, b, y1, y2), (u, v), negs, bmin))
            st["Bmin"] = min(st["Bmin"], bmin)
        print(f"[B-lemma] n={n}: {st}", flush=True)
    print("== B-lemma summary ==", st, flush=True)
    for t in ex:
        print("B-NEG example:", t, flush=True)


if __name__ == "__main__":
    main(int(sys.argv[1]) if len(sys.argv) > 1 else 400)
