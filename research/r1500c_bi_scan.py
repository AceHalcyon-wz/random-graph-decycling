# -*- coding: utf-8 -*-
"""R1500-C：(BI) 不等式普查
  (BI) c[S][I] <= c[P][T1] + c[P][T2] + c[T1][T2]
以及 S<=0，在全部 n<=5 简单图 + n=6/7 采样上判决，并按 SP / 非 SP 分类。
SP 判定用 series-parallel 归约（度<=2 抑制 + 平行边合并 + 自环删除）。
"""
from __future__ import annotations
import itertools
import random
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from r1500_split_sym import solve_full  # noqa: E402


def sp_reduce(n, edges):
    """返回 True 若图为 series-parallel（K4-minor-free）的连通图。"""
    E = set()
    for u, v in edges:
        if u != v:
            E.add((min(u, v), max(u, v)))
    n = len({x for e in E for x in e}) if E else 0
    # 允许不连通：各分量分别判定（此处仅判整体，分量情形由调用方处理）
    while True:
        # 删自环（无）
        # 合并平行边
        # 度 <= 1 删除
        deg = {}
        for u, v in E:
            deg[u] = deg.get(u, 0) + 1
            deg[v] = deg.get(v, 0) + 1
        changed = False
        for x in list(deg):
            if deg.get(x, 0) <= 1:
                E = {e for e in E if x not in e}
                deg = {}
                for u, v in E:
                    deg[u] = deg.get(u, 0) + 1
                    deg[v] = deg.get(v, 0) + 1
                changed = True
                break
        if changed:
            continue
        # 度 2 抑制：把两条边替换为一条
        deg = {}
        nbr = {}
        for u, v in E:
            deg[u] = deg.get(u, 0) + 1
            deg[v] = deg.get(v, 0) + 1
            nbr.setdefault(u, set()).add(v)
            nbr.setdefault(v, set()).add(u)
        x2 = next((x for x in deg if deg[x] == 2 and len(nbr.get(x, ())) == 2), None)
        if x2 is not None:
            u, v = sorted(nbr[x2])
            E = {e for e in E if x2 not in e}
            E.add((min(u, v), max(u, v)))
            continue
        break
    # 归约后：空 / 单边 / 仍有多重结构
    if len(E) <= 1:
        return True
    # 若所有度 >=3 且边数 > ... 则非 SP（对 n>=4）
    # SP 图归约到底必为单边或空；若还有度>=3 的顶点，非 SP
    deg = {}
    for u, v in E:
        deg[u] = deg.get(u, 0) + 1
        deg[v] = deg.get(v, 0) + 1
    return max(deg.values()) <= 2 if deg else True


def analyze(n, E, tris):
    rows = []
    for tri in tris:
        S, C = solve_full(n, E, *tri)
        bi = C["S"]["I"] <= C["P"]["T1"] + C["P"]["T2"] + C["T1"]["T2"]
        rows.append((S, bi, tri, C))
    return rows


def main():
    # n <= 5 全枚举
    fails_bi = []
    fails_S = []
    cnt = 0
    for n in range(3, 6):
        allpairs = list(itertools.combinations(range(n), 2))
        for mask in range(1, 1 << len(allpairs)):
            E = [allpairs[i] for i in range(len(allpairs)) if mask >> i & 1]
            tris = list(itertools.permutations(range(n), 3))
            tris = [(g, a, b) for (g, a, b) in tris if len({g, a, b}) == 3 and a < b]
            for tri in tris:
                S, C = solve_full(n, E, *tri)
                cnt += 1
                bi = C["S"]["I"] <= C["P"]["T1"] + C["P"]["T2"] + C["T1"]["T2"]
                if not bi:
                    fails_bi.append((n, E, tri, S, sp_reduce(n, E)))
                if S > 0:
                    fails_S.append((n, E, tri, S))
    print(f"n<=5 exhaustive: checks={cnt}  BI_fail={len(fails_bi)}  S>0={len(fails_S)}")
    spfail = sum(1 for x in fails_bi if x[4])
    print(f"  BI failures that are SP: {spfail}/{len(fails_bi)}")
    for x in fails_bi[:10]:
        print("   BIfail", x)
    # n=6,7 采样
    rng = random.Random(7)
    fb = fs = 0
    tot = 0
    ex = []
    for _ in range(400):
        n = rng.choice([6, 7])
        allpairs = list(itertools.combinations(range(n), 2))
        m = rng.randint(n, min(len(allpairs), 2 * n - 2))
        E = rng.sample(allpairs, m)
        tris = [(g, a, b) for (g, a, b) in itertools.permutations(range(n), 3) if a < b]
        if len(tris) > 8:
            tris = rng.sample(tris, 8)
        for tri in tris:
            S, C = solve_full(n, E, *tri)
            tot += 1
            bi = C["S"]["I"] <= C["P"]["T1"] + C["P"]["T2"] + C["T1"]["T2"]
            if not bi:
                fb += 1
                if len(ex) < 8:
                    ex.append((n, E, tri, S, sp_reduce(n, E)))
            if S > 0:
                fs += 1
    print(f"n=6,7 sampled: checks={tot}  BI_fail={fb}  S>0={fs}")
    spf = sum(1 for x in ex if x[4])
    print(f"  sampled BI failures SP(full-graph reduce): {spf}/{len(ex)}")
    for x in ex:
        print("   ", x)


if __name__ == "__main__":
    main()
