# -*- coding: utf-8 -*-
"""R2301: resolve the R2300-A(vii) F_2 obstruction by fixing the A(S) scope.

Erickson arXiv:1008.3660 Definition 2.1 (Wagner's original SOS form):

  S-sets:  S subset E-ef with S union {e,f} contained in SOME cycle of G.
  A(S):    spanning forests A subset E-ef such that
           S union {e,f} subset C subset A union {e,f}
           for a UNIQUE cycle C.

The R2300 code required A union {e,f} to have EXACTLY ONE cycle in total.
That is stricter than Wagner: A union {e,f} may have two independent cycles,
as long as only one of the cycles containing e and f contains S.  Since A is a
forest, adding e,f creates at most two cycles, so a rank-2 subgraph is easy to
enumerate.  The missing rank-2 members change BOTH the diagonal counts and
the cross-pair set P_alpha, hence can remove the F_2 contradiction.

This script builds Wagner groups under the correct (rank-1 OR rank-2) scope,
recomputes the exact F_2 parity system and (optionally) the Ising sign solver.
All arithmetic is integer / GF(2); no floating point decides anything.
"""
import json
import os
from collections import defaultdict
from itertools import combinations

from r2290_wagner_newton import forest_masks
from r2290_square_cert import named
from r2300_f2_system import check
from r2300_wagner_gate import delta_on_H
from r2300_q3_single import build

HERE = os.path.dirname(os.path.abspath(__file__))


def bfs_path(nv, E, edge_ids, s, t):
    adj = defaultdict(list)
    for i in edge_ids:
        u, v = E[i]
        adj[u].append((v, i))
        adj[v].append((u, i))
    stack = [(s, [])]
    seen = {s}
    while stack:
        x, path = stack.pop()
        if x == t:
            return path
        for y, i in adj[x]:
            if y not in seen:
                seen.add(y)
                stack.append((y, path + [i]))
    return None


def all_simple_cycles(nv, E, chosen):
    """all simple cycles as frozensets of edge indices."""
    out = set()
    for g in chosen:
        rest = [i for i in chosen if i != g]
        u, v = E[g]
        path = bfs_path(nv, E, rest, u, v)
        if path is not None:
            out.add(frozenset(path + [g]))
    return out


def wagner_groups_v2(H, nv, e, f):
    """correct scope: A union {e,f} may have rank 0,1,2; for each S require
    exactly one e,f-cycle of A union {e,f} to contain S."""
    m = len(H)
    E = list(H) + [e, f]
    ie, iff = m, m + 1
    groups = defaultdict(list)
    seen_pairs = set()
    for A in forest_masks(H, nv):
        chosen = [i for i in range(m) if (A >> i) & 1] + [ie, iff]
        cycles = all_simple_cycles(nv, E, chosen)
        C_ef = [C for C in cycles if ie in C and iff in C]
        if not C_ef:
            continue
        for C in C_ef:
            S_edges = sorted(i for i in C if i < m and (A >> i) & 1)
            for r in range(len(S_edges) + 1):
                for sub in combinations(S_edges, r):
                    S = tuple(1 if i in sub else 0 for i in range(m))
                    if sum(1 for C2 in C_ef if set(sub).issubset(C2)) != 1:
                        continue
                    key = (S, A)
                    if key in seen_pairs:
                        continue
                    seen_pairs.add(key)
                    gamma = tuple(1 if ((A >> i) & 1 and not S[i]) else 0
                                  for i in range(m))
                    groups[S].append((A, gamma))
    return dict(groups)


def main():
    cases = []
    for name in ("K4", "K5", "K33", "Q3"):
        E = named()[name]
        m = len(E)
        nv = max(max(x) for x in E) + 1
        e_idx, f_idx = (0, 5) if name == "Q3" else (0, m - 1)
        if name != "Q3":
            pr = [(i, j) for i, j in combinations(range(m), 2)
                  if len(set(E[i]) | set(E[j])) == 4]
            e_idx, f_idx = pr[0]
        cases.append((name, E, nv, e_idx, f_idx))
    out = []
    for name, E, nv, e_idx, f_idx in cases:
        m = len(E)
        e, f = E[e_idx], E[f_idx]
        H = [E[k] for k in range(m) if k not in (e_idx, f_idx)]
        masks = forest_masks(E, nv)
        Delta, mm = delta_on_H(E, nv, masks, e_idx, f_idx)
        G = wagner_groups_v2(H, nv, e, f)
        D = build(name, E, nv, e_idx, f_idx, H, Delta, G)
        r = check(name + "-v2", D)
        rec = {"name": name, "e": e_idx, "f": f_idx,
               "Delta_terms": len(Delta),
               "Delta_neg": sum(1 for v in Delta.values() if v < 0),
               "S_groups": len(G), "spins": len(D["spins"]),
               "cross_pairs": len(D["cross"]),
               "C1_failures": r["C1_failures"],
               "C2_consistent": r["C2_consistent"],
               "gf2_rank": r["gf2_rank"],
               "contradiction": r["contradiction"]}
        out.append(rec)
        print(json.dumps(rec, ensure_ascii=False), flush=True)
    p = os.path.join(HERE, "r2301_wagner_v2.json")
    with open(p, "w", encoding="utf-8") as fh:
        json.dump({"detail": out}, fh, ensure_ascii=False, indent=1)
    print("written", p, flush=True)


if __name__ == "__main__":
    main()
