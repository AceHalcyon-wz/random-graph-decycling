# -*- coding: utf-8 -*-
"""R1509-E: 爬升引理判决（把 (CS) 归约到 m=2n-4）。

判据：
  (E1) exists e not in E with S(U+e) >= S(U)                [候选，期望零违例]
  (E2) 仅取两端皆非终端之边（更强）                          [期望假]
  (E3) 非边平均 sum_e S(U+e) >= (#miss) * S(U)              [期望假]
范围：networkx atlas 全部连通图 n<=7，m<=2n-5，全部三元组。
落盘：research/r1509e_climb.json
"""
from __future__ import annotations

import itertools
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from r1509a_pp_engine import part_pairs, matrix_from_pairs, stats  # noqa: E402

_CACHE = {}


def S_of(n, E, tri):
    key = (n, tuple(sorted(E)), tri)
    if key in _CACHE:
        return _CACHE[key]
    v = stats(matrix_from_pairs(n, part_pairs(n, list(E)), tri[0], tri[1], tri[2]))["S"]
    _CACHE[key] = v
    return v


def main():
    import networkx as nx
    nE1 = nE2 = nE3 = tot = 0
    ex1, ex2, ex3 = [], [], []
    for G in nx.graph_atlas_g():
        n = G.number_of_nodes()
        if n < 4 or n > 7 or not nx.is_connected(G):
            continue
        H = nx.convert_node_labels_to_integers(G)
        E = [tuple(sorted(e)) for e in H.edges()]
        m = len(E)
        if m > 2 * n - 5:
            continue
        allE = list(itertools.combinations(range(n), 2))
        S0 = set(E)
        miss = [e for e in allE if e not in S0]
        if not miss:
            continue
        for tri in itertools.combinations(range(n), 3):
            s0 = S_of(n, E, tri)
            vals = [(S_of(n, E + [e], tri), e) for e in miss]
            tot += 1
            best = max(v for v, _ in vals)
            if best < s0:
                nE1 += 1
                if len(ex1) < 5:
                    ex1.append(dict(n=n, m=m, edges=[list(x) for x in E], tri=list(tri), S0=s0, best=best))
            nt = [v for v, e in vals if e[0] not in tri and e[1] not in tri]
            if nt and max(nt) < s0:
                nE2 += 1
                if len(ex2) < 5:
                    ex2.append(dict(n=n, m=m, edges=[list(x) for x in E], tri=list(tri), S0=s0, best=max(nt)))
            avg = sum(v - s0 for v, _ in vals) / len(vals)
            if avg < 0:
                nE3 += 1
                if len(ex3) < 5:
                    ex3.append(dict(n=n, m=m, edges=[list(x) for x in E], tri=list(tri), S0=s0, avg=round(avg, 4)))
    out = dict(cases=tot, viol_E1=nE1, viol_E2=nE2, viol_E3=nE3,
               ex_E1=ex1, ex_E2=ex2, ex_E3=ex3)
    print(f"cases={tot}  E1 violations={nE1}  E2 violations={nE2}  E3 violations={nE3}")
    for k in ("ex_E1", "ex_E2", "ex_E3"):
        if out[k]:
            print(k, out[k][0])
    Path(__file__).resolve().parent.joinpath("r1509e_climb.json").write_text(
        json.dumps(out, indent=1), encoding="utf-8")
    print("wrote r1509e_climb.json")


if __name__ == "__main__":
    main()
