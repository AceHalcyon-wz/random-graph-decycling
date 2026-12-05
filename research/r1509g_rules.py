# -*- coding: utf-8 -*-
"""R1508-G: 「负翻转」邻域与规范选边规则的碰撞判决。

新引理（本轮）：以 $P_{ab}$ = B 中 a--b 路径。则
  (i) $P_{ab}$ 上必存在一条「负翻转」边 e（翻转后 eta=-1）；
  (ii) 负翻转 = cut(V_a,V_b) 的全部边 ∪ {cut(V_g,V_a) 且 b 在 g 侧}
       ∪ {cut(V_g,V_b) 且 a 在 g 侧}。
本脚本检验若干规范规则（首/末/最近 a/最近 b）的碰撞率。
"""
from __future__ import annotations

import itertools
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


def build_graph(n, edges, maskA):
    """返回 A 与 B 的邻接表。"""
    A = [[] for _ in range(n)]
    B = [[] for _ in range(n)]
    for j, (u, v) in enumerate(edges):
        if (maskA >> j) & 1:
            A[u].append((v, j))
            A[v].append((u, j))
        else:
            B[u].append((v, j))
            B[v].append((u, j))
    return A, B


def path_in(adj, s, t):
    par = {s: (None, None)}
    st = [s]
    while st:
        x = st.pop()
        if x == t:
            break
        for y, j in adj[x]:
            if y not in par:
                par[y] = (x, j)
                st.append(y)
    if t not in par:
        return None
    out = []
    cur = t
    while par[cur][0] is not None:
        px, j = par[cur]
        out.append(j)
        cur = px
    return out[::-1]


def flip_negative(n, edges, maskA, PA, PB, e, g, a, b):
    """把 B 边 e 移入 A，返回 (是否合法, 结果类型, 新 mask, PA2, PB2)。"""
    u, v = edges[e]
    if PA[u] == PA[v]:
        return None
    nm = maskA | (1 << e)
    dA2 = RDSU(n)
    for k, (x, y) in enumerate(edges):
        if (nm >> k) & 1:
            if not dA2.union(x, y):
                return None
    dB2 = RDSU(n)
    for k, (x, y) in enumerate(edges):
        if not (nm >> k) & 1:
            if not dB2.union(x, y):
                return None
    PA2 = canon_partition(n, dA2)
    PB2 = canon_partition(n, dB2)
    tA = type_of_partition(PA2, g, a, b)
    tB = type_of_partition(PB2, g, a, b)
    neg = ((tA == "T1" and tB == "T2") or (tA == "T2" and tB == "T1")
           or (tA == "P" and tB != "I"))
    return (neg, tA, tB, nm, PA2, PB2)


def run(n, edges, g, a, b):
    legit = enum_legit(n, edges)
    SI = [(mask, PA, PB) for mask, PA, PB in legit
          if type_of_partition(PA, g, a, b) == "S" and type_of_partition(PB, g, a, b) == "I"]
    neg_set = set()
    for mask, PA, PB in legit:
        tA = type_of_partition(PA, g, a, b)
        tB = type_of_partition(PB, g, a, b)
        if ((tA == "T1" and tB == "T2") or (tA == "T2" and tB == "T1")
                or (tA == "P" and tB != "I")):
            neg_set.add((mask, PA, PB))
    stats = dict(nSI=len(SI), nNeg=len(neg_set))
    rules = {}
    for rname in ("first", "last", "near_a", "near_b"):
        img = defaultdict(int)
        nosel = 0
        for mask, PA, PB in SI:
            A, B = build_graph(n, edges, mask)
            p = path_in(B, a, b)
            cands = []
            for idx, e in enumerate(p):
                r = flip_negative(n, edges, mask, PA, PB, e, g, a, b)
                if r and r[0]:
                    cands.append((idx, e, r))
            if not cands:
                nosel += 1
                continue
            if rname == "first":
                ch = cands[0]
            elif rname == "last":
                ch = cands[-1]
            elif rname == "near_a":
                ch = min(cands, key=lambda t: t[0])
            else:
                ch = max(cands, key=lambda t: t[0])
            img[(ch[2][3], ch[2][4], ch[2][5])] += 1
        coll = sum(v - 1 for v in img.values() if v > 1)
        rules[rname] = dict(nosel=nosel, nimg=len(img), collisions=coll)
    stats["rules"] = rules
    return stats


def main():
    import networkx as nx
    cases = [("Q3", 8, [tuple(sorted(e)) for e in nx.convert_node_labels_to_integers(nx.hypercube_graph(3)).edges()]),
             ("K33-e", 6, [(0, 3), (0, 4), (0, 5), (1, 3), (1, 4), (1, 5), (2, 3), (2, 4)])]
    for name, n, E in cases:
        print(f"\n=== {name} n={n} m={len(E)}")
        agg = defaultdict(int)
        for tri in itertools.combinations(range(n), 3):
            st = run(n, E, *tri)
            if st["nSI"] == 0:
                continue
            line = f"  tri={tri} |SI|={st['nSI']:3d} |Neg|={st['nNeg']:4d} " + " ".join(
                f"{k}:coll={v['collisions']},nosel={v['nosel']}" for k, v in st["rules"].items())
            print(line)
            for k, v in st["rules"].items():
                agg[k + "_coll"] += v["collisions"]
                agg[k + "_nosel"] += v["nosel"]
        print("  TOTAL:", dict(agg))


if __name__ == "__main__":
    main()
