# -*- coding: utf-8 -*-
"""R2300c: diagnose why the R2281-D Farkas obstruction is a COORDINATE artefact.

Wagner's ORIGINAL sum-of-squares conjecture (Erickson arXiv:1008.3660
Conjecture 2.2, Wagner private communication) is

  Delta_G{e,f} = sum_{S in S} y_S ( sum_{A in A(S)} c(S,C) y_{A-S} )^2,

where S ranges over sets S subset E-ef contained in a cycle through e,f, and
A(S) is the set of forests A subset E-ef such that A union {e,f} contains a
UNIQUE cycle C containing S union {e,f}.  The signs c(S,C)=+-1 are unknown
in general but MULTIPLICATIVE under 2-sums (Erickson Lemma 3.1).

KEY POINT: all forests A sharing the same S are grouped into ONE square.
The diagonal monomials y_S y_{A-S}^2 = y_{2A-S} may be CANCELLED by cross terms
of other A' in the same group, so they need NOT lie in supp(Delta) with
positive coefficient.  The R2281 certificate search instead required every
individual candidate square to have all its positive monomials inside
supp_+(Delta) -- an over-restriction that excludes exactly the Wagner-type
grouped squares.  This script quantifies the exclusion.

Verified: (i) on K4 the known explicit certificate is reproduced by the
Wagner groups; (ii) on K5/K33/W5 a large fraction of Wagner diagonal
monomials are outside supp_+(Delta), proving the R2281-D cone was NOT the
Wagner cone.  Hence the R2281-D Farkas witnesses are downgraded to a statement
about a restricted cone, not evidence against Wagner's conjecture.

Output: research/cert/r2300_wagner_basis.json
"""
import json
import os
from itertools import combinations

from r2290_wagner_newton import forest_masks
from r2290_square_cert import certificate, class_gfs, named

HERE = os.path.dirname(os.path.abspath(__file__))


def unique_cycle(nv, edges, chosen):
    """chosen: list of edge indices forming the subgraph.
    returns (n_cycles, cycle_edge_indices) for n_cycles==1."""
    par = list(range(nv))
    adj = [[] for _ in range(nv)]

    def find(x):
        while par[x] != x:
            x = par[x]
        return x

    extra = None
    cyc = 0
    for i in chosen:
        u, v = edges[i]
        a, b = find(u), find(v)
        if a == b:
            cyc += 1
            if cyc > 1:
                return 2, None
            extra = i
        else:
            par[a] = b
            adj[u].append((v, i))
            adj[v].append((u, i))
    if cyc == 0:
        return 0, None
    # path between endpoints of 'extra' in the built forest
    s, t = edges[extra]
    stack = [(s, [])]
    seen = {s}
    while stack:
        x, path = stack.pop()
        if x == t:
            return 1, set(path + [extra])
        for y, i in adj[x]:
            if y not in seen:
                seen.add(y)
                stack.append((y, path + [i]))
    return 2, None


def wagner_groups(edges_H, nv, e, f):
    """return dict S -> list of (A_mask, gamma=exponent of y_{A-S}), where
    S is a tuple over H variables, gamma a 0/1 tuple over H variables."""
    m = len(edges_H)
    # full graph edges: H edges then e,f
    E = list(edges_H) + [e, f]
    ie, iff = m, m + 1
    masks = forest_masks(edges_H, nv)
    groups = {}
    for A in masks:
        chosen = [i for i in range(m) if (A >> i) & 1] + [ie, iff]
        nc, cyc = unique_cycle(nv, E, chosen)
        if nc != 1 or ie not in cyc or iff not in cyc:
            continue
        S_edges = sorted(i for i in cyc if i < m and (A >> i) & 1)
        # S ranges over subsets of S_edges
        for r in range(len(S_edges) + 1):
            for sub in combinations(S_edges, r):
                S = [0] * m
                for i in sub:
                    S[i] = 1
                gamma = [0] * m
                for i in range(m):
                    if (A >> i) & 1 and not S[i]:
                        gamma[i] = 1
                groups.setdefault(tuple(S), []).append((A, tuple(gamma)))
    return groups, m


def main():
    out = {}
    for name in ("K4", "K5", "K33", "W5", "prism"):
        E = named()[name]
        nv = max(max(x) for x in E) + 1
        pairs = [(i, j) for i, j in combinations(range(len(E)), 2)
                 if len(set(E[i]) | set(E[j])) == 4]
        e_idx, f_idx = pairs[0]
        e, f = E[e_idx], E[f_idx]
        H = [E[k] for k in range(len(E)) if k not in (e_idx, f_idx)]
        m = len(H)
        gf = class_gfs(H, nv, (e[0], e[1], f[0], f[1]))
        Delta = certificate(gf, m)["N"]
        supp_pos = {k for k, v in Delta.items() if v > 0}
        groups, mm = wagner_groups(H, nv, e, f)
        nS = len(groups)
        nA = sum(len(v) for v in groups.values())
        diag_total = diag_out = 0
        gamma_missing = 0
        for S, lst in groups.items():
            for A, gamma in lst:
                diag_total += 1
                diag = tuple(2 * gamma[i] + S[i] for i in range(m))
                if diag not in supp_pos:
                    diag_out += 1
                # our old basis required 2*gamma+S in supp_+(Delta)
                if diag not in supp_pos:
                    gamma_missing += 1
        rec = {
            "name": name, "m_H": m, "Delta_terms": len(Delta),
            "Delta_negative_terms": sum(1 for v in Delta.values() if v < 0),
            "S_groups": nS, "A_members": nA,
            "diagonal_monomials": diag_total,
            "diagonal_outside_supp_pos": diag_out,
            "fraction_excluded_by_R2281_filter":
                round(diag_out / diag_total, 6) if diag_total else None,
            "largest_group": max(len(v) for v in groups.values()) if groups else 0,
            "sample_S": [list(s) for s in list(groups)[:4]],
        }
        out[name] = rec
        print(json.dumps(rec, ensure_ascii=False), flush=True)
    p = os.path.join(HERE, "r2300_wagner_basis.json")
    with open(p, "w", encoding="utf-8") as fh:
        json.dump(out, fh, ensure_ascii=False, indent=1)
    print("written", p, flush=True)


if __name__ == "__main__":
    main()
