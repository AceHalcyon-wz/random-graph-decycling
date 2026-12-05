# -*- coding: utf-8 -*-
"""R1500-D：在 3-连通简单图上逐边检验 (DC)：S(U) <= S(U-e) + S(U/e)。"""
from __future__ import annotations
import itertools
import random
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from r1490l_delcon import S, delete_edge, contract_edge  # noqa: E402


def is_3conn(n, E):
    import networkx as nx
    G = nx.Graph()
    G.add_nodes_from(range(n))
    G.add_edges_from(E)
    if not nx.is_connected(G):
        return False
    return nx.node_connectivity(G) >= 3


def main():
    import networkx as nx
    rng = random.Random(31)
    rows = []
    tested = 0
    edge_fail = 0
    inst_no_edge = 0
    for _ in range(600):
        n = rng.choice([5, 6, 7])
        allp = list(itertools.combinations(range(n), 2))
        m = rng.randint(3 * n // 2, min(len(allp), 2 * n - 2))
        E = rng.sample(allp, m)
        if not is_3conn(n, E):
            continue
        tris = [(g, a, b) for (g, a, b) in itertools.permutations(range(n), 3) if a < b]
        tris = rng.sample(tris, min(6, len(tris)))
        for tri in tris:
            g, a, b = tri
            if len({g, a, b}) < 3:
                continue
            S0 = S(n, E, g, a, b)
            ok = 0
            bad = []
            for i in range(len(E)):
                Sd = S(n, delete_edge(n, E, i), g, a, b)
                n2, E2, g2, a2, b2 = contract_edge(n, E, i, g, a, b)
                Sc = S(n2, E2, g2, a2, b2)
                if S0 <= Sd + Sc:
                    ok += 1
                else:
                    bad.append((E[i], S0, Sd, Sc))
            tested += 1
            edge_fail += len(bad)
            if ok == 0:
                inst_no_edge += 1
                print("NO DC EDGE", n, E, tri, S0)
            elif bad and len(rows) < 12:
                rows.append((n, E, tri, S0, bad))
    print(f"instances={tested} edge-level fails={edge_fail} instances with no DC edge={inst_no_edge}")
    for r in rows[:8]:
        print("  partial:", r)


if __name__ == "__main__":
    main()
