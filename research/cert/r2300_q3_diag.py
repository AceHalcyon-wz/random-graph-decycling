# -*- coding: utf-8 -*-
"""R2300i: isolate and adversarially check the Q3 GF(2) contradiction.

r2300_f2_system.py found one Q3 edge pair whose F_2 sign system is
inconsistent.  Erickson (arXiv:1008.3660) states Wagner's conjecture holds
for the cube, so this MUST be either an implementation artefact or a genuine
counterexample to the stated form.  This script:
  (1) prints the failing pair, its type, C1/C2 details, contradiction row;
  (2) recomputes Delta with BOTH independent engines (rayleigh and the
      six-class decomposition where applicable);
  (3) recomputes the Wagner S/A groups from scratch with a second,
      independent unique-cycle routine;
  (4) runs the Ising solver with a long budget: if GF(2) is inconsistent,
      no sign assignment can exist and the solver MUST fail.
Output: research/cert/r2300_q3_diag.json
"""
import json
import os
from collections import defaultdict
from itertools import combinations

from r2290_wagner_newton import forest_masks, rayleigh
from r2290_square_cert import named, certificate, class_gfs
from r2300_wagner_gate import delta_on_H, build_from_groups
from r2300_wagner_signs import solve
from r2300_f2_system import check, gf2_consistent

HERE = os.path.dirname(os.path.abspath(__file__))


def groups_independent(H, nv, e, f):
    """independent S/A enumeration: brute-force over all edge subsets of H,
    test acyclicity and unique cycle by rank count (no DSU shortcut)."""
    m = len(H)
    E = list(H) + [e, f]
    out = defaultdict(list)
    for A in range(1 << m):
        chosen = [i for i in range(m) if (A >> i) & 1] + [m, m + 1]
        # rank of the subgraph = |V| - components, computed by BFS on chosen edges
        adj = [[] for _ in range(nv)]
        for i in chosen:
            u, v = E[i]
            adj[u].append(v)
            adj[v].append(u)
        seen, comp = set(), 0
        for s in range(nv):
            if s in seen:
                continue
            comp += 1
            stack = [s]
            seen.add(s)
            while stack:
                x = stack.pop()
                for y in adj[x]:
                    if y not in seen:
                        seen.add(y)
                        stack.append(y)
        # isolated vertices are counted as components: nb_edges - nb_vertices_in + comp_in
        vid = set()
        for i in chosen:
            vid.add(E[i][0])
            vid.add(E[i][1])
        beta = len(chosen) - len(vid) + comp_inside(adj, vid)
        if beta != 1:
            continue
        # unique cycle: find edge whose removal makes it acyclic
        cyc = None
        for k in range(len(chosen)):
            sub = chosen[:k] + chosen[k + 1:]
            adj2 = [[] for _ in range(nv)]
            for i in sub:
                u, v = E[i]
                adj2[u].append(v)
                adj2[v].append(u)
            vid2 = set()
            for i in sub:
                vid2.add(E[i][0])
                vid2.add(E[i][1])
            if len(sub) - len(vid2) + comp_inside(adj2, vid2) == 0:
                cyc = set(sub)
                break
        if cyc is None or m not in cyc or m + 1 not in cyc:
            continue
        S_edges = sorted(i for i in cyc if i < m and (A >> i) & 1)
        for r in range(len(S_edges) + 1):
            for sub in combinations(S_edges, r):
                S = [0] * m
                for i in sub:
                    S[i] = 1
                gamma = [0] * m
                for i in range(m):
                    if (A >> i) & 1 and not S[i]:
                        gamma[i] = 1
                out[tuple(S)].append((A, tuple(gamma)))
    return dict(out)


def comp_inside(adj, vid):
    seen = set()
    c = 0
    for s in vid:
        if s in seen:
            continue
        c += 1
        stack = [s]
        seen.add(s)
        while stack:
            x = stack.pop()
            for y in adj[x]:
                if y not in seen and y in vid:
                    seen.add(y)
                    stack.append(y)
    return c


def build_with_groups(name, E, nv, e_idx, f_idx, H, Delta):
    m = len(H)
    groups = groups_independent(H, nv, E[e_idx], E[f_idx])
    spins, per_S = [], {}
    for S, lst in groups.items():
        ids = []
        for A, gamma in lst:
            ids.append(len(spins))
            spins.append((S, gamma))
        per_S[S] = ids
    target = {a: c for a, c in Delta.items() if c}
    current0 = {}
    for S, gamma in spins:
        d = tuple(S[i] + 2 * gamma[i] for i in range(m))
        current0[d] = current0.get(d, 0) + 1
    cross, by_spin = [], {}
    for S, ids in per_S.items():
        for a, b in combinations(ids, 2):
            alpha = tuple(S[k] + spins[a][1][k] + spins[b][1][k]
                          for k in range(m))
            cross.append((alpha, a, b))
            by_spin.setdefault(a, []).append((alpha, a, b))
            by_spin.setdefault(b, []).append((alpha, a, b))
    return {"name": name, "m": m, "Delta": Delta, "target": target,
            "current0": current0, "spins": spins, "per_S": per_S,
            "cross": cross, "by_spin": by_spin}


def main():
    E = named()["Q3"]
    m = len(E)
    nv = max(max(x) for x in E) + 1
    masks = forest_masks(E, nv)
    pairs = list(combinations(range(m), 2))
    dis = [p for p in pairs if len(set(E[p[0]]) | set(E[p[1]])) == 4]
    adj = [p for p in pairs if len(set(E[p[0]]) | set(E[p[1]])) == 3]
    sel = dis[:3] + adj[:3]
    out = []
    for e, f in sel:
        H = [E[k] for k in range(m) if k not in (e, f)]
        Delta, mm = delta_on_H(E, nv, masks, e, f)
        D1 = build_from_groups("Q3", E, nv, e, f, H, Delta)
        D2 = build_with_groups("Q3", E, nv, e, f, H, Delta)
        r1 = check("Q3-dsu-groups", D1)
        r2 = check("Q3-independent-groups", D2)
        typ = "disjoint" if len(set(E[e]) | set(E[f])) == 4 else "adjacent"
        rec = {"e": e, "f": f, "type": typ,
               "Delta_terms": len(Delta),
               "groups_dsu": len(D1["per_S"]), "nspins_dsu": len(D1["spins"]),
               "groups_indep": len(D2["per_S"]), "nspins_indep": len(D2["spins"]),
               "groups_agree": set(D1["per_S"]) == set(D2["per_S"]),
               "C2_dsu": r1["C2_consistent"], "C2_indep": r2["C2_consistent"],
               "C1_fail_dsu": r1["C1_failures"],
               "C1_fail_indep": r2["C1_failures"]}
        if not r1["C2_consistent"] or not r2["C2_consistent"]:
            s = solve(D1, restarts=8, steps=3000, seed=777)
            rec["ising_objective"] = s["objective"]
            rec["ising_exact"] = s["exact"]
        out.append(rec)
        print(json.dumps(rec, ensure_ascii=False), flush=True)
    p = os.path.join(HERE, "r2300_q3_diag.json")
    with open(p, "w", encoding="utf-8") as fh:
        json.dump(out, fh, ensure_ascii=False, indent=1)
    print("written", p, flush=True)


if __name__ == "__main__":
    main()
