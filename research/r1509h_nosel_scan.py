# -*- coding: utf-8 -*-
"""R1508-H: 「$P_{ab}$ 上必有负翻转」引理的全域判决（atlas n<=7，全三元组）。

lean 版：只算 nosel（$P_{ab}$ 上无负翻转的 (S,I) 染色数），记录 (n,m) 分布。
"""
from __future__ import annotations

import itertools
import json
import sys
from collections import defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from r1509a_pp_engine import RDSU, canon_partition, type_of_partition  # noqa: E402


def enum_legit(n, edges):
    m = len(edges)
    dA, dB = RDSU(n), RDSU(n)
    out = []

    def dfs(i, mask):
        if i == m:
            out.append((mask, canon_partition(n, dA), canon_partition(n, dB)))
            return
        u, v = edges[i]
        s = dA.snap()
        if dA.union(u, v):
            dfs(i + 1, mask | (1 << i))
        dA.roll(s)
        s = dB.snap()
        if dB.union(u, v):
            dfs(i + 1, mask)
        dB.roll(s)

    dfs(0, 0)
    return out


def nosel_for(n, edges, g, a, b):
    legit = enum_legit(n, edges)
    SI = []
    Negkeys = set()
    typ = {}
    for mask, PA, PB in legit:
        tA = type_of_partition(PA, g, a, b)
        tB = type_of_partition(PB, g, a, b)
        typ[mask] = (tA, tB)
        if tA == "S" and tB == "I":
            SI.append((mask, PA, PB))
        if ((tA == "T1" and tB == "T2") or (tA == "T2" and tB == "T1")
                or (tA == "P" and tB != "I")):
            Negkeys.add(mask)
    if not SI:
        return 0, 0
    # B 邻接
    bad = 0
    for mask, PA, PB in SI:
        Badj = defaultdict(list)
        for j, (u, v) in enumerate(edges):
            if not (mask >> j) & 1:
                Badj[u].append((v, j))
                Badj[v].append((u, j))
        par = {a: (None, None)}
        st = [a]
        while st:
            x = st.pop()
            if x == b:
                break
            for y, j in Badj[x]:
                if y not in par:
                    par[y] = (x, j)
                    st.append(y)
        if b not in par:
            bad += 1
            continue
        path = []
        cur = b
        while par[cur][0] is not None:
            px, j = par[cur]
            path.append(j)
            cur = px
        ok = False
        for j in path:
            u, v = edges[j]
            if PA[u] == PA[v]:
                continue
            nm = mask | (1 << j)
            if nm in Negkeys:
                ok = True
                break
        if not ok:
            bad += 1
    return len(SI), bad


def main():
    import networkx as nx
    agg = defaultdict(lambda: dict(nSI=0, bad=0, triples=0, worst=None))
    bad_list = []
    for G in nx.graph_atlas_g():
        n = G.number_of_nodes()
        if n < 3 or n > 7 or not nx.is_connected(G):
            continue
        H = nx.convert_node_labels_to_integers(G)
        E = list(H.edges())
        m = len(E)
        if m > 2 * n - 4:
            continue
        for tri in itertools.combinations(range(n), 3):
            nSI, bad = nosel_for(n, E, *tri)
            k = (n, m)
            agg[k]["nSI"] += nSI
            agg[k]["bad"] += bad
            agg[k]["triples"] += 1
            if bad:
                agg[k]["worst"] = (list(map(list, E)), tri, bad)
                bad_list.append(dict(n=n, m=m, edges=[list(e) for e in E], tri=list(tri), bad=bad))
    print(f"{'(n,m)':>9} {'triples':>8} {'nSI':>7} {'nosel':>7}")
    tot_bad = 0
    for k in sorted(agg):
        a = agg[k]
        print(f"{str(k):>9} {a['triples']:>8} {a['nSI']:>7} {a['bad']:>7}")
        tot_bad += a["bad"]
    print("TOTAL nosel =", tot_bad)
    if bad_list:
        print("examples:", bad_list[:3])
    table = {str(k): {kk: vv for kk, vv in v.items() if kk != "worst"} for k, v in agg.items()}
    out = dict(total_bad=tot_bad, table=table, examples=bad_list[:20])
    Path(__file__).resolve().parent.joinpath("r1508h_nosel.json").write_text(
        json.dumps(out, indent=1), encoding="utf-8")


if __name__ == "__main__":
    main()
