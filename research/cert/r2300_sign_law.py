# -*- coding: utf-8 -*-
"""R2300g: search for an EXPLICIT LAW for Wagner's signs c(S,A) = +-1.

If the signs found by the Ising solver are a simple function of the unique
cycle C (arc lengths between e and f, |S|, which arc S lies on, ...), then
Wagner's SOS conjecture can be proved for ALL graphs by writing the signs
explicitly instead of searching for them -- this would close Kahn k=2 and
hence the (L) half of P1a.

Replays the exact enumeration order of r2300_wagner_signs.py, records for
each spin (S,A) the unique cycle C, the two arc lengths l1,l2 of C between
e and f, the split of S across the arcs, |S|, |A-S|, and tests candidate
formulas c = (-1)^{f(features)} against the solved signs.

Output: research/cert/r2300_sign_law.json
"""
import json
import os
from itertools import combinations

from r2290_wagner_newton import forest_masks
from r2300_wagner_basis import wagner_groups, unique_cycle
from r2290_square_cert import named

HERE = os.path.dirname(os.path.abspath(__file__))


def cycle_arcs(nv, E, cyc, e_idx, f_idx):
    """cyc: set of edge indices forming a simple cycle containing e_idx,f_idx.
    Return (l1,l2, arc1_set, arc2_set) where arc_i are the H-edge indices on
    the two arcs of C between e and f (excluding e,f themselves)."""
    adj = {}
    for i in cyc:
        u, v = E[i]
        adj.setdefault(u, []).append((v, i))
        adj.setdefault(v, []).append((u, i))
    # walk from one endpoint of e, do not traverse e itself
    a, b = E[e_idx]
    fverts = set(E[f_idx])
    order = []
    seen = {a}
    cur = a
    while True:
        nxt = None
        for v, i in adj[cur]:
            if i == e_idx or i in [x[1] for x in order]:
                continue
            nxt = (v, i)
            break
        if nxt is None:
            break
        v, i = nxt
        order.append((v, i))
        if v in fverts and i != f_idx:
            break
        if v == b:
            break
        cur = v
        if v in seen:
            break
        seen.add(v)
    # simpler: split C into two arcs by removing e and f from the cyclic order
    edges_c = [i for i in cyc if i not in (e_idx, f_idx)]
    # build graph on H edges only; find the two path components
    Hadj = {}
    for i in edges_c:
        u, v = E[i]
        Hadj.setdefault(u, []).append((v, i))
        Hadj.setdefault(v, []).append((u, i))
    # endpoints: e's two ends and f's two ends
    eu, ev = E[e_idx]
    fu, fv = E[f_idx]
    arcs = []
    for start, target in ((eu, fu), (ev, fv), (eu, fv), (ev, fu)):
        stack = [(start, [])]
        seenv = {start}
        found = None
        while stack and found is None:
            x, path = stack.pop()
            if x == target:
                found = path
                break
            for y, i in Hadj.get(x, []):
                if y not in seenv:
                    seenv.add(y)
                    stack.append((y, path + [i]))
        if found is not None:
            arcs.append(found)
    # pick two disjoint arcs covering all H edges of C
    if len(arcs) >= 2:
        for a1, a2 in combinations(arcs, 2):
            if set(a1).isdisjoint(a2) and set(a1) | set(a2) == set(edges_c):
                return len(a1), len(a2), set(a1), set(a2)
    return len(edges_c), 0, set(edges_c), set()


def features(name, E, e_idx, f_idx):
    nv = max(max(x) for x in E) + 1
    e, f = E[e_idx], E[f_idx]
    H = [E[k] for k in range(len(E)) if k not in (e_idx, f_idx)]
    m = len(H)
    Eg = list(H) + [e, f]
    ie, iff = m, m + 1
    masks = forest_masks(H, nv)
    groups, _ = wagner_groups(H, nv, e, f)
    rows = []
    for S, lst in groups.items():
        for A, gamma in lst:
            chosen = [i for i in range(m) if (A >> i) & 1] + [ie, iff]
            nc, cyc = unique_cycle(nv, Eg, chosen)
            l1 = l2 = -1
            arc1 = arc2 = set()
            if nc == 1 and cyc:
                l1, l2, arc1, arc2 = cycle_arcs(nv, Eg, cyc, ie, iff)
            s1 = sum(1 for i in arc1 if S[i])
            s2 = sum(1 for i in arc2 if S[i])
            g1 = sum(1 for i in arc1 if gamma[i])
            g2 = sum(1 for i in arc2 if gamma[i])
            rows.append({"S": S, "gamma": gamma,
                         "l1": l1, "l2": l2, "s1": s1, "s2": s2,
                         "g1": g1, "g2": g2,
                         "sizeS": sum(S), "sizeG": sum(gamma),
                         "cycle_len": len(cyc) if cyc else -1})
    return rows


def main():
    signs = json.load(open(os.path.join(HERE, "r2300_wagner_signs.json"),
                          encoding="utf-8"))["detail"]
    out = {}
    for name in ("K4", "K5", "K33", "W5"):
        E = named().get(name)
        pairs = [(i, j) for i, j in combinations(range(len(E)), 2)
                 if len(set(E[i]) | set(E[j])) == 4]
        e_idx, f_idx = pairs[0]
        rows = features(name, E, e_idx, f_idx)
        cs = signs[name]["signs"]
        assert len(rows) == len(cs), (name, len(rows), len(cs))
        cand = {
            "const_plus": lambda r: 1,
            "minus_sizeS": lambda r: (-1) ** r["sizeS"],
            "minus_sizeG": lambda r: (-1) ** r["sizeG"],
            "minus_l1": lambda r: (-1) ** r["l1"],
            "minus_l2": lambda r: (-1) ** r["l2"],
            "minus_s1": lambda r: (-1) ** r["s1"],
            "minus_g1": lambda r: (-1) ** r["g1"],
            "minus_l1_plus_s1": lambda r: (-1) ** (r["l1"] + r["s1"]),
            "minus_l1_plus_g1": lambda r: (-1) ** (r["l1"] + r["g1"]),
            "minus_cycle_len": lambda r: (-1) ** r["cycle_len"],
        }
        hits = {k: sum(1 for r, c in zip(rows, cs) if f(r) == c)
                for k, f in cand.items()}
        best = max(hits, key=hits.get)
        out[name] = {"nspins": len(cs), "candidate_hits": hits,
                     "best": best, "best_hit": hits[best],
                     "features": rows[:6]}
        print(name, "nspins", len(cs), "best", best, hits[best],
              "all", hits, flush=True)
    p = os.path.join(HERE, "r2300_sign_law.json")
    with open(p, "w", encoding="utf-8") as fh:
        json.dump(out, fh, ensure_ascii=False, indent=1)
    print("written", p, flush=True)


if __name__ == "__main__":
    main()
