# -*- coding: utf-8 -*-
"""R1510-A-1: m=2n-4 的 (3,1) 层 vs (2,2) 层的翻转关联结构普查。

目的（GAP-60）：
  m=2n-4 时逐染色 |P|+|Q|=4。已知 (S,I) 染色必在 (3,1) 层（A 三块、B 生成树），
  目标类 {(P,T1),(P,T2),(T1,T2)} 必在 (2,2) 层。恒等式 Δ=0 等价于
      2*c_SI = #{有序 (2,2) 染色: 两侧 together-pair 相异}
  本脚本做三件事：
  (1) 判决恒等式与层结构（c_PS=0, S=-c_PP, (S,I) 必 q=1, 目标必 p=q=2）；
  (2) 对每个 (S,I) 染色，把 B 的跨 A 块边翻入 A（单调单边翻转），
      记录像的无序类型；统计每个无序目标染色的「原像数」分布；
  (3) 输出逐 (P,Q) 划分对的计数与类型分布，供找局部相消机制。

判据：
  - 全部 (图,三元组) 上 delta==0；
  - 每个 (S,I) 染色恰有 2 条跨 A 块 B 边，两条翻转给出 2 个不同无序目标染色，
    且均落在 {(P,T1),(P,T2),(T1,T2)} 的无序类中；
  - 原像数分布：若恒为 2 则得到 2-正则双射；若为其他奇数分布则需跨染色配对。

复查：C:\\Users\\15272\\AppData\\Local\\Programs\\Python\\Python313\\python.exe research\\r1510a_layer_structure.py
落盘：research/r1510a_layer_structure.json
"""
from __future__ import annotations

import itertools
import json
import random
import sys
from collections import Counter, defaultdict
from pathlib import Path

TYPES = ("S", "T1", "T2", "P", "I")


# ---------------------------------------------------------------- 枚举引擎
def enum_legit(n, edges):
    """枚举全部合法二染（A,B 均森林）。返回 [(maskA, partA, partB)]。

    maskA 第 j 位 = 边 j 在 A 中；partX = 规范形划分元组。
    """
    m = len(edges)
    parA = list(range(n))
    szA = [1] * n
    parB = list(range(n))
    szB = [1] * n
    hA = []
    hB = []
    out = []

    def find(par, x):
        while par[x] != x:
            x = par[x]
        return x

    def canon(par):
        lab = {}
        res = []
        for v in range(n):
            r = find(par, v)
            if r not in lab:
                lab[r] = len(lab)
            res.append(lab[r])
        return tuple(res)

    def union(par, sz, h, a, b):
        ra, rb = find(par, a), find(par, b)
        if ra == rb:
            return False
        if sz[ra] > sz[rb]:
            ra, rb = rb, ra
        par[ra] = rb
        sz[rb] += sz[ra]
        h.append((ra, rb))
        return True

    def roll(par, sz, h, k):
        while len(h) > k:
            ra, rb = h.pop()
            sz[rb] -= sz[ra]
            par[ra] = ra

    def dfs(i, mask):
        if i == m:
            out.append((mask, canon(parA), canon(parB)))
            return
        u, v = edges[i]
        s = len(hA)
        if union(parA, szA, hA, u, v):
            dfs(i + 1, mask | (1 << i))
        roll(parA, szA, hA, s)
        s = len(hB)
        if union(parB, szB, hB, u, v):
            dfs(i + 1, mask)
        roll(parB, szB, hB, s)

    sys.setrecursionlimit(100000)
    dfs(0, 0)
    return out


def nblocks(P):
    return len(set(P))


def type_of(P, g, a, b):
    x = P[g] == P[a]
    y = P[g] == P[b]
    z = P[a] == P[b]
    if x and y:
        return "I"
    if x:
        return "T1"
    if y:
        return "T2"
    if z:
        return "P"
    return "S"


def bucket_matrix(legit, g, a, b):
    C = [[0] * 5 for _ in range(5)]
    ix = {t: i for i, t in enumerate(TYPES)}
    for mask, PA, PB in legit:
        C[ix[type_of(PA, g, a, b)]][ix[type_of(PB, g, a, b)]] += 1
    return C


def stats_from_C(C):
    ix = {t: i for i, t in enumerate(TYPES)}
    c = lambda t, s: C[ix[t]][ix[s]]
    delta = c("S", "I") - c("P", "T1") - c("P", "T2") - c("T1", "T2")
    S = (c("S", "I") - c("T1", "T2") - c("P", "S") - c("P", "T1") - c("P", "T2")
         - c("P", "P"))
    return dict(delta=delta, S=S, cSI=c("S", "I"), cPS=c("P", "S"), cPP=c("P", "P"),
                cPt1=c("P", "T1"), cPt2=c("P", "T2"), cT1T2=c("T1", "T2"),
                cIS=c("I", "S"), cT1P=c("T1", "P"), cT2P=c("T2", "P"))


# ---------------------------------------------------------------- 翻转结构
def blocks_of(P):
    d = defaultdict(list)
    for v, b in enumerate(P):
        d[b].append(v)
    return dict(d)


def cross_edges_of_A(edges, mask, PA):
    """B 边中连接不同 A 块的下标（跨 A 块 B 边）。"""
    out = []
    for j, (u, v) in enumerate(edges):
        if (mask >> j) & 1:
            continue
        if PA[u] != PA[v]:
            out.append(j)
    return out


def flip(n, edges, mask, j):
    """把边 j 从 B 翻入 A；返回 (mask2, PA2, PB2) 或 None（非法）。"""
    nm = mask | (1 << j)
    # A 必须仍为森林
    par = list(range(n))
    sz = [1] * n

    def find(x):
        while par[x] != x:
            x = par[x]
        return x

    for k, (u, v) in enumerate(edges):
        if not ((nm >> k) & 1):
            continue
        ru, rv = find(u), find(v)
        if ru == rv:
            return None
        if sz[ru] > sz[rv]:
            ru, rv = rv, ru
        par[ru] = rv
        sz[rv] += sz[ru]
    # B 必须仍为森林
    par = list(range(n))
    sz = [1] * n
    for k, (u, v) in enumerate(edges):
        if (nm >> k) & 1:
            continue
        ru, rv = find(u), find(v)
        if ru == rv:
            return None
        if sz[ru] > sz[rv]:
            ru, rv = rv, ru
        par[ru] = rv
        sz[rv] += sz[ru]
    parA = list(range(n))
    for k, (u, v) in enumerate(edges):
        if (nm >> k) & 1:
            ru, rv = find2(parA, u), find2(parA, v)
            parA[ru] = rv
    return nm


def find2(par, x):
    while par[x] != x:
        x = par[x]
    return x


def canon_part(n, edges, mask, inA=True):
    par = list(range(n))
    for k, (u, v) in enumerate(edges):
        if ((mask >> k) & 1) == (1 if inA else 0):
            ru, rv = find2(par, u), find2(par, v)
            if ru != rv:
                par[ru] = rv
    lab = {}
    out = []
    for v in range(n):
        r = find2(par, v)
        if r not in lab:
            lab[r] = len(lab)
        out.append(lab[r])
    return tuple(out)


def analyse_case(name, n, edges, g, a, b, legit, detail=True):
    """对单个 (图,三元组) 做完整层/翻转结构分析。"""
    m = len(edges)
    full = (1 << m) - 1
    C = bucket_matrix(legit, g, a, b)
    st = stats_from_C(C)
    rec = dict(case=name, n=n, m=m, tri=[g, a, b], stats=st)

    # 层结构
    rec["all_q1"] = all(nblocks(PB) == 1 for mask, PA, PB in legit
                        if type_of(PA, g, a, b) == "S" and type_of(PB, g, a, b) == "I")
    # (S,I) 染色：记录 p,q
    sources = [(mask, PA, PB) for mask, PA, PB in legit
               if type_of(PA, g, a, b) == "S" and type_of(PB, g, a, b) == "I"]
    rec["nSI"] = len(sources)
    rec["source_pq"] = dict(Counter((nblocks(PA), nblocks(PB)) for _, PA, PB in sources))

    # 无序目标集合
    tgt_ordered = []
    tgt_unordered = {}
    for mask, PA, PB in legit:
        ta = type_of(PA, g, a, b)
        tb = type_of(PB, g, a, b)
        if (ta, tb) in (("P", "T1"), ("P", "T2"), ("T1", "T2")):
            tgt_ordered.append((mask, PA, PB, ta, tb))
        sa, sb = {ta, tb}, None
        if ta in ("P", "T1", "T2") and tb in ("P", "T1", "T2") and ta != tb:
            key = (min(mask, full ^ mask), max(mask, full ^ mask))
            tgt_unordered[key] = (ta, tb)
    rec["n_target_ordered"] = len(tgt_ordered)
    rec["n_target_unordered"] = len(tgt_unordered)
    rec["target_pq"] = None

    # 目标类层：p,q
    pq = Counter()
    for mask, PA, PB, ta, tb in tgt_ordered:
        pq[(nblocks(PA), nblocks(PB))] += 1
    rec["target_ordered_pq"] = {str(k): v for k, v in pq.items()}

    # 全 (2,2) 层类型分布
    layer22 = Counter()
    for mask, PA, PB in legit:
        if nblocks(PA) == 2 and nblocks(PB) == 2:
            layer22[(type_of(PA, g, a, b), type_of(PB, g, a, b))] += 1
    rec["layer22_types"] = {k: v for k, v in sorted(layer22.items())}
    # 全 (3,1)/(1,3) 层类型分布
    layer31 = Counter()
    for mask, PA, PB in legit:
        p, q = nblocks(PA), nblocks(PB)
        if (p, q) in ((3, 1), (1, 3)):
            layer31[(p, q, type_of(PA, g, a, b), type_of(PB, g, a, b))] += 1
    rec["layer31_types"] = {str(k): v for k, v in sorted(layer31.items())}

    if not detail:
        return rec

    # 翻转关联
    preimg = defaultdict(list)   # 无序目标 -> [(source_idx, edge_j)]
    flip_fail = 0
    flip_not_target = 0
    src_layers = []
    for si, (mask, PA, PB) in enumerate(sources):
        ce = cross_edges_of_A(edges, mask, PA)
        src_layers.append((len(ce), nblocks(PA), nblocks(PB)))
        for j in ce:
            nm = mask | (1 << j)
            # 校验森林
            okA = is_forest(n, edges, nm)
            okB = is_forest(n, edges, full ^ nm)
            if not (okA and okB):
                flip_fail += 1
                continue
            PA2 = canon_part(n, edges, nm, True)
            PB2 = canon_part(n, edges, nm, False)
            key = (min(nm, full ^ nm), max(nm, full ^ nm))
            if key in tgt_unordered:
                preimg[key].append((si, j))
            else:
                flip_not_target += 1
    rec["cross_edge_counts"] = dict(Counter(x[0] for x in src_layers))
    rec["flip_fail"] = flip_fail
    rec["flip_not_target"] = flip_not_target
    rec["preimage_size_dist"] = dict(Counter(len(v) for v in preimg.values()))
    rec["n_targets_hit"] = len(preimg)
    rec["n_targets_unhit"] = len(tgt_unordered) - len(preimg)
    # 每个 (S,I) 的 2 个翻转是否给出 2 个不同无序目标
    per_src = defaultdict(list)
    for key, lst in preimg.items():
        for si, j in lst:
            per_src[si].append(key)
    multi = Counter()
    for si in range(len(sources)):
        ks = per_src.get(si, [])
        multi[(len(ks), len(set(ks)))] += 1
    rec["per_source_images"] = {str(k): v for k, v in multi.items()}

    # 逐 (P,Q) 划分对的无序计数与类型
    pq_counts = Counter()
    for mask, PA, PB in legit:
        key = (min(mask, full ^ mask), max(mask, full ^ mask))
        p = (nblocks(PA), nblocks(PB))
        if (mask, ) and (min(mask, full ^ mask) == mask):
            p = (nblocks(PA), nblocks(PB))
        pq_counts[p] += 1
    rec["layer_counts"] = {str(k): v for k, v in sorted(pq_counts.items())}
    return rec


def is_forest(n, edges, mask):
    par = list(range(n))

    def find(x):
        while par[x] != x:
            x = par[x]
        return x
    for k, (u, v) in enumerate(edges):
        if not ((mask >> k) & 1):
            continue
        ru, rv = find(u), find(v)
        if ru == rv:
            return False
        par[ru] = rv
    return True


# ---------------------------------------------------------------- 图样本
def graphs_sample():
    cases = []
    # n=4, m=4 = 2n-4: C4 / 三角+悬挂 / 多重
    cases.append(("C4", 4, [(0, 1), (1, 2), (2, 3), (3, 0)]))
    cases.append(("tri+pend", 4, [(0, 1), (1, 2), (2, 0), (0, 3)]))
    cases.append(("C4_par", 4, [(0, 1), (1, 2), (2, 3), (3, 0), (0, 1), (2, 3)]))  # m=6 非
    # n=5, m=6
    cases.append(("K4-e+pend", 5, [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (0, 4)]))
    # K33-e: n=6 m=8 = 2n-4
    K33e = [(0, 3), (0, 4), (0, 5), (1, 3), (1, 4), (1, 5), (2, 3), (2, 4)]
    cases.append(("K33-e", 6, K33e))
    # Q3: n=8 m=12
    Q3 = [(0, 1), (0, 2), (0, 4), (1, 3), (1, 5), (2, 3), (2, 6), (3, 7),
          (4, 5), (4, 6), (5, 7), (6, 7)]
    cases.append(("Q3", 8, Q3))
    # 多重图 n=5,m=6: 两条平行边
    cases.append(("multi5", 5, [(0, 1), (0, 1), (1, 2), (2, 3), (3, 4), (4, 0)]))
    cases.append(("multi5b", 5, [(0, 0), (0, 1), (1, 2), (2, 3), (3, 0), (0, 2)]))
    return cases


def rand_graph(n, m, rng, mult=False):
    pairs = list(itertools.combinations(range(n), 2))
    while True:
        if mult:
            E = [pairs[rng.randrange(len(pairs))] for _ in range(m)]
            # 自环不计（引擎已假定 u!=v，且题目多重图；这里避免自环）
            E = [(u, v) for (u, v) in E if u != v]
        else:
            E = rng.sample(pairs, m)
            E = [(u, v) for (u, v) in E if u != v]
        if len(E) != m:
            continue
        # 连通性
        par = list(range(n))

        def find(x):
            while par[x] != x:
                x = par[x]
            return x
        for u, v in E:
            ru, rv = find(u), find(v)
            if ru != rv:
                par[ru] = rv
        if len({find(i) for i in range(n)}) == 1:
            return E


def main():
    out = dict(cases=[], checks={})
    rng = random.Random(1510)

    # ---- 部分 1：小图 + 全部有序三元组（允许重合）验证 delta==0
    delta_bad = 0
    total_tri = 0
    examples_bad = []
    for name, n, E in graphs_sample():
        if len(E) != 2 * n - 4:
            print(f"skip {name} m={len(E)} != 2n-4={2*n-4}")
            continue
        legit = enum_legit(n, E)
        for tri in itertools.product(range(n), repeat=3):
            total_tri += 1
            C = bucket_matrix(legit, *tri)
            st = stats_from_C(C)
            if st["delta"] != 0:
                delta_bad += 1
                if len(examples_bad) < 5:
                    examples_bad.append((name, tri, st))
    out["checks"]["small_graphs_all_triples"] = dict(total=total_tri, delta_bad=delta_bad,
                                                     examples=examples_bad)

    # ---- 部分 2：详细结构分析（distinct 三元组）
    detail_cases = []
    for name, n, E in graphs_sample():
        if len(E) != 2 * n - 4:
            continue
        legit = enum_legit(n, E)
        print(f"{name}: n={n} m={len(E)} legit={len(legit)}")
        for tri in itertools.combinations(range(n), 3):
            rec = analyse_case(name, n, E, *tri, legit=legit, detail=True)
            detail_cases.append(rec)
            st = rec["stats"]
            print(f"  tri={tri} d={st['delta']} S={st['S']} |SI|={rec['nSI']} "
                  f"|T|={rec['n_target_ordered']}/{rec['n_target_unordered']} "
                  f"preimg={rec['preimage_size_dist']} hit={rec['n_targets_hit']}/{rec['n_target_unordered']} "
                  f"srcimg={rec['per_source_images']}")
    out["cases"] = detail_cases

    # ---- 部分 3：随机图判决（随机 n=6,7 简单图+多重图，全部有序三元组抽样）
    rand_bad = 0
    rand_tot = 0
    rand_ex = []
    for n, m, mult, cnt in [(6, 8, False, 40), (6, 8, True, 40),
                            (7, 10, False, 30), (7, 10, True, 30)]:
        for t in range(cnt):
            E = rand_graph(n, m, rng, mult=mult)
            legit = enum_legit(n, E)
            tris = list(itertools.product(range(n), repeat=3))
            rng.shuffle(tris)
            for tri in tris[:10]:
                rand_tot += 1
                C = bucket_matrix(legit, *tri)
                st = stats_from_C(C)
                if st["delta"] != 0 or st["cPS"] != 0:
                    rand_bad += 1
                    if len(rand_ex) < 5:
                        rand_ex.append((n, E, tri, st))
    out["checks"]["random_m2n4"] = dict(total=rand_tot, bad=rand_bad, examples=rand_ex)

    p = Path(__file__).resolve().parent / "r1510a_layer_structure.json"
    p.write_text(json.dumps(out, indent=1, ensure_ascii=False), encoding="utf-8")
    print(f"\n小图全部三元组: total={total_tri} delta_bad={delta_bad}")
    print(f"随机 m=2n-4: total={rand_tot} bad={rand_bad}")
    print(f"落盘 {p}")


if __name__ == "__main__":
    main()
