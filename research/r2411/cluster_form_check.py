# -*- coding: utf-8 -*-
"""R2411-A addendum gate: disjoint-regime cluster form
   C_j = sum_k (-1)^k D_k^{<=j},
   D_k^{<=j} = #unions of k pairwise-disjoint witnesses of total size <= j.
Valid when all witnesses of size <= j are pairwise vertex-disjoint.
Independent engine: enumerate disjoint witness subfamilies directly.
"""
import io, json, os, sys
from itertools import combinations
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(os.path.dirname(HERE), "r2407"))
sys.path.insert(0, os.path.join(os.path.dirname(HERE), "r2409"))
from kleitman_shadow_bound import pf_spectrum_dsu, er_edges  # noqa
from rate_bridge import minimal_witnesses  # noqa
sys.path.insert(0, HERE)
from mobius_rate_localization import mobius_union_dp  # noqa

ROOT = os.path.dirname(os.path.dirname(HERE))
OUT = os.path.join(ROOT, "decycling_results", "finiten",
                   "r2411_cluster_form_check.json")


def cluster_C(n, W, jmax):
    # C_j = sum_k (-1)^k * #{unions of k pairwise-disjoint witnesses, size<=j}
    Cj = {}
    for j in range(jmax + 1):
        s = 0
        for k in range(0, len(W) + 1):
            cnt = 0
            for comb in combinations(range(len(W)), k):
                u = 0
                ok = True
                for i in comb:
                    S = W[i]
                    if u & S:
                        ok = False
                        break
                    u |= S
                if ok and bin(u).count("1") <= j:
                    cnt += 1
            s += (-1) ** k * cnt
        Cj[j] = s
    return Cj


def witnesses_disjoint_up_to(W, j):
    short = [S for S in W if bin(S).count("1") <= j]
    for a, b in combinations(short, 2):
        if a & b:
            return False
    return True


def main():
    res = {"instances": [], "summary": {}}
    insts = [("two_bowties", 10, [(0,1),(1,2),(0,2),(2,3),(2,4),(3,4),
                                  (5,6),(6,7),(5,7),(7,8),(7,9),(8,9)]),
             ("two_diamonds", 8, [(0,1),(0,2),(0,3),(1,2),(1,3),
                                  (4,5),(4,6),(4,7),(5,6),(5,7)])]
    for n in (8, 9, 10):
        for c0 in (3, 4):
            for s in (1, 2):
                insts.append((f"ER_n{n}_c{c0}_s{s}", n, er_edges(n, c0, 9000*n+71*s)))
    npass = ntot = 0
    for name, n, edges in insts:
        N = pf_spectrum_dsu(n, edges)
        K = max(k for k in range(n+1) if N[k] > 0)
        if K >= n or K < 3:
            continue
        W = minimal_witnesses(n, edges)
        if not W or len(W) > 16:
            continue
        c = mobius_union_dp(n, W)
        C = {}
        run = 0
        for j in range(n+1):
            run += c.get(j, 0)
            C[j] = run
        jmax = min(n, 2 * min(bin(S).count("1") for S in W) + 1)
        cl = cluster_C(n, W, jmax)
        disj = witnesses_disjoint_up_to(W, jmax)
        match = all(C[j] == cl[j] for j in range(jmax+1)) if disj else None
        rec = {"name": name, "n": n, "W": len(W), "jmax": jmax,
               "disjoint_up_to_jmax": bool(disj),
               "cluster_form_matches": (None if match is None else bool(match))}
        res["instances"].append(rec)
        if disj:
            ntot += 1
            npass += bool(match)
    res["summary"] = {"disjoint_instances": ntot, "cluster_form_pass": npass,
                      "all_pass": bool(ntot > 0 and npass == ntot)}
    os.makedirs(os.path.dirname(OUT), exist_ok=True)
    io.open(OUT, "w", encoding="utf-8", newline="\n").write(
        json.dumps(res, ensure_ascii=False, indent=1))
    print(json.dumps(res["summary"], ensure_ascii=False))
    for r in res["instances"]:
        print(r["name"], "W", r["W"], "disj", r["disjoint_up_to_jmax"],
              "match", r["cluster_form_matches"])


if __name__ == "__main__":
    main()