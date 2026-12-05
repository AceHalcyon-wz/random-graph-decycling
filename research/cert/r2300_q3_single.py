# -*- coding: utf-8 -*-
"""R2300k: adversarial single-pair check of the Q3 GF(2) inconsistency.

Pair (e,f)=(0,5) of the cube Q3 has an inconsistent F_2 parity system in
r2300_f2_system.py.  Erickson states Wagner's SOS conjecture holds for the
cube, so we recompute with TWO independent Delta engines and TWO independent
S/A group engines before deciding whether this is a real obstruction.

Delta engine A: r2290_wagner_newton.rayleigh (full-graph forest enumeration).
Delta engine B: r2290_square_cert.certificate (six-class decomposition).
Group engine A: r2300_wagner_basis.wagner_groups (DSU + path).
Group engine B: rank-based independent enumeration (beta = |E'| - |V'| + comp).

Output: research/cert/r2300_q3_single.json
"""
import json
import os
from itertools import combinations

from r2290_wagner_newton import forest_masks, rayleigh
from r2290_square_cert import named, certificate, class_gfs
from r2300_wagner_basis import wagner_groups
from r2300_f2_system import check
from r2300_wagner_signs import solve

HERE = os.path.dirname(os.path.abspath(__file__))


def beta(nv, E, chosen):
    adj = [[] for _ in range(nv)]
    vid = set()
    for i in chosen:
        u, v = E[i]
        adj[u].append(v)
        adj[v].append(u)
        vid.add(u)
        vid.add(v)
    seen, comp = set(), 0
    for s in vid:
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
    return len(chosen) - len(vid) + comp


def rank_groups(H, nv, e, f):
    m = len(H)
    E = list(H) + [e, f]
    out = {}
    for A in range(1 << m):
        chosen = [i for i in range(m) if (A >> i) & 1] + [m, m + 1]
        if beta(nv, E, chosen) != 1:
            continue
        cyc = [g for g in chosen if beta(nv, E, [x for x in chosen if x != g]) == 0]
        if m not in cyc or m + 1 not in cyc:
            continue
        S_edges = sorted(g for g in cyc if g < m and (A >> g) & 1)
        for r in range(len(S_edges) + 1):
            for sub in combinations(S_edges, r):
                S = [0] * m
                for g in sub:
                    S[g] = 1
                gamma = [0] * m
                for i in range(m):
                    if (A >> i) & 1 and not S[i]:
                        gamma[i] = 1
                out.setdefault(tuple(S), []).append((A, tuple(gamma)))
    return out


def build(name, E, nv, e_idx, f_idx, H, Delta, groups):
    m = len(H)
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
    e_idx, f_idx = 0, 5
    e, f = E[e_idx], E[f_idx]
    H = [E[k] for k in range(m) if k not in (e_idx, f_idx)]
    masks = forest_masks(E, nv)
    Ra = rayleigh(E, nv, masks, e_idx, f_idx, m)
    keep = [i for i in range(m) if i not in (e_idx, f_idx)]
    Da = {}
    for k, v in Ra.items():
        if k[e_idx] or k[f_idx]:
            continue
        Da[tuple(k[i] for i in keep)] = Da.get(tuple(k[i] for i in keep), 0) + v
    Da = {k: v for k, v in Da.items() if v}
    gf = class_gfs(H, nv, (e[0], e[1], f[0], f[1]))
    Db = certificate(gf, len(H))["N"]
    GA, _ = wagner_groups(H, nv, e, f)
    GB = rank_groups(H, nv, e, f)
    res = {"pair": [e_idx, f_idx], "e": e, "f": f,
           "Delta_A_terms": len(Da), "Delta_B_terms": len(Db),
           "Delta_engines_agree": Da == Db,
           "groups_A_S": len(GA), "groups_B_S": len(GB),
           "groups_S_sets_agree": set(GA) == set(GB),
           "groups_A_members": sum(len(v) for v in GA.values()),
           "groups_B_members": sum(len(v) for v in GB.values()),
           "groups_members_agree": all(
               sorted(GA.get(s, [])) == sorted(GB.get(s, [])) for s in set(GA) | set(GB))}
    for tag, Delta, G in (("A", Da, GA), ("B", Db, GB)):
        D = build("Q3", E, nv, e_idx, f_idx, H, Delta, G)
        res["C2_" + tag] = check("Q3-" + tag, D)
    D = build("Q3", E, nv, e_idx, f_idx, H, Da, GA)
    s = solve(D, restarts=6, steps=1200, seed=42)
    res["ising"] = {"objective": s["objective"], "exact": s["exact"]}
    p = os.path.join(HERE, "r2300_q3_single.json")
    with open(p, "w", encoding="utf-8") as fh:
        json.dump(res, fh, ensure_ascii=False, indent=1)
    print(json.dumps({k: v for k, v in res.items()
                      if k not in ("C2_A", "C2_B", "ising")},
                     ensure_ascii=False), flush=True)
    print("C2_A", json.dumps(res["C2_A"], ensure_ascii=False), flush=True)
    print("C2_B", json.dumps(res["C2_B"], ensure_ascii=False), flush=True)
    print("ising", json.dumps(res["ising"], ensure_ascii=False), flush=True)


if __name__ == "__main__":
    main()
