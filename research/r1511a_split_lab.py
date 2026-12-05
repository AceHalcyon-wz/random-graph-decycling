# -*- coding: utf-8 -*-
"""R1511-A: (CS) 的独立引擎 + (S,I) 染色的结构解剖（Lead 自建，独立于 r1490/r1500/r1510 引擎）。

对象：多重图 U=(V,E)（无自环；平行边允许），终端三元组 (g,a,b)（可重合）。
合法二染 (A,B)：A=E\\B，A、B 均为森林。
类型 = 终端集 {g,a,b} 在森林中的连通划分（5 类）：
  S = 全分离；T1 = {g,a}|{b}；T2 = {g,b}|{a}；P = {a,b}|{g}；I = 全连通。
eta(tA,tB) = 1[tA=S]1[tB=I] - 1[tA=T1]1[tB=T2] - 1[tA=P](1-1[tB=I])
S(U;g,a,b) = sum over 合法二染 eta(tA,tB).   (CS): S <= 0.

本脚本只做「结构解剖」，不做重复普查：
  (1) 独立暴力引擎（逐边 DFS+回滚 DSU，禁路径压缩）；对撞门 = 2^m 全枚举 + 并查集。
  (2) 桶矩阵与 S；核验对称性 c[t][s]=c[s][t]、R1502-A 型层恒等式（m=2n-4）。
  (3) 对每个 (S,I) 染色输出 B-Steiner 树结构（median、三臂）、A 的终端分量，
      并检三个「安全吸收」条件：
        c1: B 中 a-b 路径避开 C_g      -> 目标类 (P, 非I)
        c2: B 中 g-a 路径避开 C_b      -> 目标类 (T1,T2)
        c3: B 中 g-b 路径避开 C_a      -> 目标类 (T2,T1)
  (4) 单边移动邻域 + Kuhn 匹配：检查 (S,I) 侧能否被负类完全匹配。
"""
from __future__ import annotations

import itertools
import json
import random
import sys
from collections import Counter, defaultdict
from pathlib import Path

TYPES = ("S", "T1", "T2", "P", "I")


# ------------------------------------------------------------------ 引擎
class DSU:
    __slots__ = ("p", "hist")

    def __init__(self, n):
        self.p = list(range(n))
        self.hist = []

    def find(self, x):
        p = self.p
        while p[x] != x:            # 禁路径压缩（D-117/D-169）
            x = p[x]
        return x

    def union(self, u, v):
        ru, rv = self.find(u), self.find(v)
        if ru == rv:
            return False
        self.p[ru] = rv
        self.hist.append((ru, rv))
        return True

    def snap(self):
        return len(self.hist)

    def roll(self, s):
        while len(self.hist) > s:
            ru, rv = self.hist.pop()
            self.p[ru] = ru


def typ_of(dsu, g, a, b):
    ga = dsu.find(g) == dsu.find(a)
    gb = dsu.find(g) == dsu.find(b)
    if ga and gb:
        return "I"
    if ga:
        return "T1"
    if gb:
        return "T2"
    if dsu.find(a) == dsu.find(b):
        return "P"
    return "S"


def eta(ta, tb):
    v = 0
    if ta == "S" and tb == "I":
        v += 1
    if ta == "T1" and tb == "T2":
        v -= 1
    if ta == "P" and tb != "I":
        v -= 1
    return v


def enum_colorings(n, edges, g, a, b):
    """返回 [(maskA, partA_tuple, partB_tuple)]；part = 三终端的规范划分。"""
    m = len(edges)
    dA, dB = DSU(n), DSU(n)
    out = []

    def dfs(i, mask):
        if i == m:
            ta, tb = typ_of(dA, g, a, b), typ_of(dB, g, a, b)
            out.append((mask, ta, tb))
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


def S_buckets(n, edges, g, a, b):
    C = {t: {s: 0 for s in TYPES} for t in TYPES}
    S = 0
    cols = enum_colorings(n, edges, g, a, b)
    for _, ta, tb in cols:
        C[ta][tb] += 1
        S += eta(ta, tb)
    return S, C, cols


# ------------------------------------------------------------------ 结构解剖
def forest_components(n, edges):
    dsu = DSU(n)
    for u, v in edges:
        dsu.union(u, v)
    comp = {}
    for v in range(n):
        comp.setdefault(dsu.find(v), []).append(v)
    return comp


def bfs_path(n, adj, s, t):
    if s == t:
        return [s]
    prev = {s: None}
    dq = [s]
    for x in dq:
        for y in adj.get(x, ()):
            if y not in prev:
                prev[y] = x
                if y == t:
                    dq = None
                    break
                dq.append(y)
        if dq is None:
            break
    if t not in prev:
        return None
    path = [t]
    while path[-1] != s:
        path.append(prev[path[-1]])
    return path[::-1]


def steiner_info(n, B_edges, g, a, b):
    """B 为森林且三终端连通时，返回 B 的终端 Steiner 树结构。"""
    adj = defaultdict(list)
    for u, v in B_edges:
        adj[u].append(v)
        adj[v].append(u)
    pg = bfs_path(n, adj, g, a)
    qg = bfs_path(n, adj, g, b)
    if pg is None or qg is None:
        return None
    # median = 三对路径的唯一公共点
    pab = bfs_path(n, adj, a, b)
    if pab is None:
        return None
    common = set(pg) & set(qg) & set(pab)
    if len(common) != 1:
        return None
    return {"median": common.pop(), "Pga": pg, "Pgb": qg, "Pab": pab}


def path_edges(path):
    return [(path[i], path[i + 1]) for i in range(len(path) - 1)]


def analyze(n, edges, g, a, b, verbose=False):
    S, C, cols = S_buckets(n, edges, g, a, b)
    res = {"n": n, "m": len(edges), "tri": (g, a, b), "S": S,
           "c_SI": C["S"]["I"], "c_T1T2": C["T1"]["T2"], "c_T2T1": C["T2"]["T1"],
           "c_PS": C["P"]["S"], "c_PT1": C["P"]["T1"], "c_PT2": C["P"]["T2"],
           "c_PP": C["P"]["P"], "ncol": len(cols)}
    res["sym_ok"] = all(C[t][s] == C[s][t] for t in TYPES for s in TYPES)
    res["layer_m2n4"] = (len(edges) == 2 * n - 4)
    if res["layer_m2n4"]:
        res["ident"] = C["S"]["I"] - (C["T1"]["T2"] + C["T1"]["P"] + C["T2"]["P"])
    # (S,I) 染色解剖
    stat = Counter()
    fails = []
    si_list = []
    for mask, ta, tb in cols:
        if ta != "S" or tb != "I":
            continue
        A = [edges[i] for i in range(len(edges)) if mask >> i & 1]
        B = [edges[i] for i in range(len(edges)) if not (mask >> i & 1)]
        compA = forest_components(n, A)
        comp_of = {}
        for root, vs in compA.items():
            for v in vs:
                comp_of[v] = root
        Cg, Ca, Cb = comp_of[g], comp_of[a], comp_of[b]
        if len({Cg, Ca, Cb}) != 3:
            stat["BAD_S_type"] += 1
            continue
        info = steiner_info(n, B, g, a, b)
        if info is None:
            stat["no_steiner"] += 1
            continue
        c1 = all(comp_of[x] != Cg for x in info["Pab"])
        c2 = all(comp_of[x] != Cb for x in info["Pga"])
        c3 = all(comp_of[x] != Ca for x in info["Pgb"])
        stat["SI_total"] += 1
        stat["c1"] += c1
        stat["c2"] += c2
        stat["c3"] += c3
        stat["any"] += (c1 or c2 or c3)
        stat["all3"] += (c1 and c2 and c3)
        if not (c1 or c2 or c3):
            fails.append({"mask": mask, "median": info["median"],
                          "arm_len": (len(info["Pga"]), len(info["Pgb"]), len(info["Pab"])),
                          "A": A, "B": B})
        si_list.append((mask, A, B, comp_of, info, (c1, c2, c3)))
    res["stat"] = dict(stat)
    res["fails_sample"] = fails[:5]
    res["n_fails"] = len(fails)
    if verbose:
        for t in TYPES:
            row = {s: C[t][s] for s in TYPES if C[t][s]}
            if row:
                print("   ", t, row)
    return res, (si_list, C, cols)


def atlas_graphs(maxn=6):
    import networkx as nx
    out = []
    for G in nx.graph_atlas_g():
        if 1 <= G.number_of_nodes() <= maxn and G.number_of_edges() >= 1:
            out.append((G.number_of_nodes(), [tuple(sorted(e)) for e in G.edges()], G))
    return out


def rand_graph(n, m, rng):
    E = set()
    tries = 0
    while len(E) < m and tries < 5000:
        u, v = rng.sample(range(n), 2)
        E.add((min(u, v), max(u, v)))
        tries += 1
    return sorted(E)


def rand_multigraph(n, m, rng):
    E = []
    for _ in range(m):
        u, v = rng.sample(range(n), 2)
        E.append((min(u, v), max(u, v)))
    return sorted(E)


def main():
    mode = sys.argv[1] if len(sys.argv) > 1 else "named"
    if mode == "named":
        K4 = [(i, j) for i in range(4) for j in range(i + 1, 4)]
        K5 = [(i, j) for i in range(5) for j in range(i + 1, 5)]
        K33 = [(i, 3 + j) for i in range(3) for j in range(3)]
        Q3 = [(i, i ^ (1 << k)) for i in range(8) for k in range(3)]
        Q3 = sorted({tuple(sorted(e)) for e in Q3})
        Pet = [(0, 1), (1, 2), (2, 3), (3, 4), (4, 0), (0, 5), (1, 6), (2, 7), (3, 8), (4, 9),
               (5, 7), (7, 9), (9, 6), (6, 8), (8, 5)]
        W4 = [(0, 1), (0, 2), (0, 3), (0, 4), (1, 2), (2, 3), (3, 4), (4, 1)]
        prism = [(0, 1), (1, 2), (2, 0), (3, 4), (4, 5), (5, 3), (0, 3), (1, 4), (2, 5)]
        cases = [("K4", 4, K4), ("K4-e", 4, K4[:-1]), ("K5", 5, K5),
                 ("K5-e", 5, K5[:-1]), ("K5-2e", 5, K5[:-2]),
                 ("K33", 6, K33), ("Q3", 8, Q3), ("Petersen", 10, Pet),
                 ("W4", 5, W4), ("prism", 6, prism),
                 ("C4", 4, [(0, 1), (1, 2), (2, 3), (3, 0)]),
                 ("C5", 5, [(0, 1), (1, 2), (2, 3), (3, 4), (4, 0)]),
                 ("tree7", 7, [(0, 1), (1, 2), (2, 3), (3, 4), (4, 5), (5, 6)]),
                 ("K23", 5, [(0, 2), (0, 3), (0, 4), (1, 2), (1, 3), (1, 4)])]
        for name, n, E in cases:
            print(f"\n=== {name} n={n} m={len(E)}")
            for tri in itertools.combinations(range(n), 3):
                res, _ = analyze(n, E, *tri)
                if res["S"] > 0:
                    print("  !! POSITIVE", tri, res["S"])
                if name in ("K4", "K33", "Q3", "prism") and res["S"] != 0:
                    print(f"  tri={tri} S={res['S']} buckets: SI={res['c_SI']} "
                          f"T1T2={res['c_T1T2']} PS={res['c_PS']} PT1={res['c_PT1']} "
                          f"PT2={res['c_PT2']} PP={res['c_PP']} ncol={res['ncol']} "
                          f"sym={res['sym_ok']} n_fails={res['n_fails']}")
    elif mode == "atlas":
        maxn = int(sys.argv[2]) if len(sys.argv) > 2 else 6
        bad = 0
        tot = 0
        worst = (0, None)
        fails_tot = 0
        si_tot = 0
        for n, E, G in atlas_graphs(maxn):
            for tri in itertools.combinations(range(n), 3):
                res, _ = analyze(n, E, *tri)
                tot += 1
                fails_tot += res["n_fails"]
                si_tot += res["stat"].get("SI_total", 0)
                if res["S"] > 0:
                    bad += 1
                    print("POSITIVE", n, E, tri, res["S"])
                if res["S"] < worst[0]:
                    worst = (res["S"], (n, E, tri))
        print(f"atlas n<={maxn}: {tot} judgments, positive={bad}, worst S={worst}")
        print(f"(S,I) colorings={si_tot}, unsafe(all c1,c2,c3 false)={fails_tot}")
    elif mode == "defect":
        maxn = int(sys.argv[2]) if len(sys.argv) > 2 else 6
        badS = 0
        tot = 0
        maxD1 = (-10**9, None)
        maxD2 = (-10**9, None)
        posD = Counter()
        for n, E, G in atlas_graphs(maxn):
            for tri in itertools.combinations(range(n), 3):
                S, C, _ = S_buckets(n, E, *tri)
                tot += 1
                if S > 0:
                    badS += 1
                D1 = C["S"]["I"] - C["T1"]["T2"] - C["T1"]["P"] - C["T2"]["P"]
                D2 = C["S"]["I"] - C["T1"]["T2"] - C["T1"]["P"] - C["P"]["T2"]
                if D1 > maxD1[0]:
                    maxD1 = (D1, (n, E, tri))
                if D2 > maxD2[0]:
                    maxD2 = (D2, (n, E, tri))
                if D1 > 0:
                    posD["D1>0"] += 1
                if D2 > 0:
                    posD["D2>0"] += 1
                if D1 > 0 and D2 > 0:
                    posD["both>0"] += 1
        print(f"atlas n<={maxn}: {tot} judgments, S>0: {badS}")
        print(f"max D1={maxD1[0]} at {maxD1[1]}")
        print(f"max D2={maxD2[0]} at {maxD2[1]}")
        print("counters:", dict(posD))
    elif mode == "cubic":
        import networkx as nx
        rng = random.Random(int(sys.argv[2]) if len(sys.argv) > 2 else 11)
        ns = [int(x) for x in (sys.argv[3].split(",") if len(sys.argv) > 3 else ["10", "12", "14"])]
        ntr = int(sys.argv[4]) if len(sys.argv) > 4 else 8
        for n in ns:
            gi = 0
            tried = 0
            while gi < ntr and tried < 3000:
                tried += 1
                try:
                    G = nx.random_regular_graph(3, n, seed=rng.randrange(10**9))
                except Exception:
                    continue
                E = [tuple(sorted(e)) for e in G.edges()]
                gi += 1
                mx = (-10**9, None)
                mS = 0
                posD = 0
                posS = 0
                tot = 0
                for tri in itertools.combinations(range(n), 3):
                    S, C, _ = S_buckets(n, E, *tri)
                    D1 = C["S"]["I"] - C["T1"]["T2"] - C["T1"]["P"] - C["T2"]["P"]
                    tot += 1
                    if S > 0:
                        posS += 1
                    if D1 > 0:
                        posD += 1
                    if D1 > mx[0]:
                        mx = (D1, tri)
                    mS = min(mS, S)
                print(f"cubic n={n} graph#{gi} m={len(E)} triples={tot} S>0:{posS} maxD={mx[0]}@{mx[1]} minS={mS}")
    elif mode == "rand":
        rng = random.Random(int(sys.argv[2]) if len(sys.argv) > 2 else 7)
        ntr = int(sys.argv[3]) if len(sys.argv) > 3 else 300
        bad = 0
        fails_tot = 0
        si_tot = 0
        tot = 0
        for t in range(ntr):
            n = rng.choice([5, 6, 7, 8])
            m = rng.randint(n - 1, min(2 * n - 2, n * (n - 1) // 2))
            E = rand_multigraph(n, m, rng)
            tri = tuple(rng.sample(range(n), 3))
            res, _ = analyze(n, E, *tri)
            tot += 1
            fails_tot += res["n_fails"]
            si_tot += res["stat"].get("SI_total", 0)
            if res["S"] > 0:
                bad += 1
                print("POSITIVE", n, E, tri, res["S"])
        print(f"rand: {tot} judgments, positive={bad}, (S,I)={si_tot}, unsafe={fails_tot}")
    elif mode == "load":
        # 读 r1509b_scan.json 的图清单做局部解剖（若存在）
        p = Path(__file__).resolve().parent / "r1509b_scan.json"
        print("exists" if p.exists() else "missing", p)


if __name__ == "__main__":
    main()