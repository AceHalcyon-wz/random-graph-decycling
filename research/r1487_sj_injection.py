# -*- coding: utf-8 -*-
"""
R1487 — D ≥ 0（= 相邻对 Kahn 全 fugacity）的 S×J 保权注入：构造、覆盖率与碰撞判决。

=========================== 目标 ===========================
由 R1486-A 的五类恒等式  D = T1·T2 + P·(Z−J) − S·J  （Z−J = S+T1+T2+P）
要证 D ≥ 0，只需构造保权单射
    S × J  ⟶  (T1 × T2) ⊎ (P × (Z−J)) ⊎ (T2 × T1) ⊎ ((Z−J) × P)
（乘积对称，故 T1×T2 与 T2×T1 同为合法靶；P×(Z−J) 与 (Z−J)×P 亦然。）

=========================== 移动构造 ===========================
F ∈ S（g,a,b 三项两两分离），G ∈ J（三项全连通）。G 是森林 ⟹ 两两间路唯一。
设 Y ⊆ G 为连接 {g,a,b} 的极小子树，分支点 c，三条臂 Q_ca, Q_cb, Q_cg（可退化）。
取 R ⊆ G \ F（保证边重数向量 ν 精确保持 ⟹ 保权），令 F* = F ∪ R，G* = G \ R。
要求：F* 森林（G* 自动森林），且 (F*, G*) 落在上述靶集内。

臂结构的关键事实（本弧新观察）：
  G 中 a–g 路唯一且必经过臂 Q_ca  ⟹  移走 Q_ca 后 G* 中 a ≁ g  ⟹  G* ∉ J。
  于是靶集 P×(Z−J) 的第二因子条件"G* ∈ Z−J"自动满足，只需管 F* 的类。

=========================== 用法 ===========================
python research/r1487_sj_injection.py cover [n] [ngraphs]   # 覆盖率（规则族命中率）
python research/r1487_sj_injection.py coll  [n] [ngraphs]   # 规范映射的碰撞统计
"""

from __future__ import annotations

import sys
import json
import random
import itertools
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from research.r1486_level3_polarization import (
    partition_of, pattern, forest_partitions, class_sums_from, five_from,
)


# ----------------------------------------------------------- 图 / 森林工具

def build_forests(n, edges):
    """枚举全部森林，返回 list[frozenset(边索引)]。"""
    m = len(edges)
    out = []
    for mask in range(1 << m):
        sel = [edges[i] for i in range(m) if (mask >> i) & 1]
        if partition_of(n, sel) is not None:
            out.append(frozenset(i for i in range(m) if (mask >> i) & 1))
    return out


def classes(n, edges, forests, g, a, b):
    """把森林列表按五类分组。"""
    d = {k: [] for k in ("S", "T1", "T2", "P", "J")}
    for F in forests:
        part = partition_of(n, [edges[i] for i in F])
        d[pattern(part, g, a, b)].append(F)
    return d


def adj_of(n, edges, F):
    adj = [[] for _ in range(n)]
    for i in F:
        x, y = edges[i]
        adj[x].append((y, i))
        adj[y].append((x, i))
    return adj


def path_edges(n, edges, F, s, t):
    """森林 F 中 s→t 的唯一路的边索引集；不连通返回 None。"""
    adj = adj_of(n, edges, F)
    prev = {s: None}
    stack = [s]
    while stack:
        v = stack.pop()
        if v == t:
            break
        for (u, ei) in adj[v]:
            if u not in prev:
                prev[u] = (v, ei)
                stack.append(u)
    if t not in prev:
        return None
    out = set()
    v = t
    while prev[v] is not None:
        p, ei = prev[v]
        out.add(ei)
        v = p
    return frozenset(out)


def arm_sets(n, edges, G, g, a, b):
    """
    返回 (Qab, Qag, Qbg, c, Qca, Qcb, Qcg)；c 为分支点（三路的公共顶点）。
    """
    Qab = path_edges(n, edges, G, a, b)
    Qag = path_edges(n, edges, G, a, g)
    Qbg = path_edges(n, edges, G, b, g)
    if Qab is None or Qag is None or Qbg is None:
        return None
    Y = set(Qab) | set(Qag) | set(Qbg)

    def verts(Q):
        s = set()
        for i in Q:
            s.add(edges[i][0]); s.add(edges[i][1])
        return s

    Va, Vg, Vb = verts(Qab), verts(Qag), verts(Qbg)
    inter = Va & Vg & Vb
    if inter:
        c = sorted(inter)[0]
    else:
        # Y 是一条路：分支点 = 位于中间的那个标记点
        cand = [v for v in (g, a, b) if v in Va and v in Vg and v in Vb]
        c = cand[0] if cand else None
    if c is None:
        return None
    Qca = path_edges(n, edges, G, c, a) or frozenset()
    Qcb = path_edges(n, edges, G, c, b) or frozenset()
    Qcg = path_edges(n, edges, G, c, g) or frozenset()
    return dict(Qab=Qab, Qag=Qag, Qbg=Qbg, c=c, Qca=Qca, Qcb=Qcb, Qcg=Qcg)


# ----------------------------------------------------------- 移动规则族

def rule_candidates(n, edges, F, G, arms):
    """
    单侧候选：R ⊆ G \\ F（移入）。
    返回 [(label, R)]。
    """
    cands = []
    for key in ("Qca", "Qcb", "Qcg", "Qab", "Qag", "Qbg"):
        Q = arms[key]
        R = frozenset(e for e in Q if e not in F)
        if R:
            cands.append((key, R))
    return cands


def two_sided_images(n, edges, F, G, arms, max_out=2):
    """
    双侧交换候选：移出 A ⊆ F\\G（|A| ≤ max_out），移入 R ⊆ G\\F（取自臂/路族）。
    ν（逐边重数）精确保持 ⟹ 保权。返回 [(label, F*, G*)]。
    """
    out = []
    FG = frozenset(e for e in F if e not in G)
    As = [frozenset()]
    fl = sorted(FG)
    for e in fl:
        As.append(frozenset([e]))
    for e1, e2 in itertools.combinations(fl, 2):
        As.append(frozenset([e1, e2]))
    if max_out >= 3:
        for tri in itertools.combinations(fl, 3):
            As.append(frozenset(tri))
    Rs = []
    for key in ("Qca", "Qcb", "Qcg", "Qab", "Qag", "Qbg"):
        Q = arms[key]
        R = frozenset(e for e in Q if e not in F)
        if R:
            Rs.append((key, R))
    for key, R in Rs:
        for A in As:
            Fs = frozenset((F - A) | R)
            Gs = frozenset((G - R) | A)
            if not is_forest(n, edges, Fs) or not is_forest(n, edges, Gs):
                continue
            if legal_image(n, edges, Fs, Gs) is None:
                continue
            out.append((key + ("-out%d" % len(A)), Fs, Gs))
    return out


def is_forest(n, edges, S):
    return partition_of(n, [edges[i] for i in S]) is not None


def legal_image(n, edges, Fs, Gs):
    """
    严格靶集（容量纪律）：S×J 的权为 S·J，靶的权必须恰为 T1·T2 + P·(Z−J)。
    故只取单一朝向 (T1,T2) 与 (P, Z−J)；**禁止**同时纳入 (T2,T1) / (Z−J,P)
    （后者使靶权翻倍为 2T1T2+2P(Z−J)，匹配将只证更弱命题）。
    返回靶标签或 None。
    """
    pf = pattern(partition_of(n, [edges[i] for i in Fs]), *MARKS)
    pg = pattern(partition_of(n, [edges[i] for i in Gs]), *MARKS)
    if pf == "T1" and pg == "T2":
        return "TT"
    if pf == "P" and pg in ("S", "T1", "T2", "P"):
        return "PZ"
    return None


MARKS = (0, 0, 0)


def run(n=4, ngraphs=None, seed=1487, mode="cover"):
    global MARKS
    rng = random.Random(seed)
    pairs = list(itertools.combinations(range(n), 2))
    all_masks = list(range(1 << len(pairs)))
    if ngraphs and ngraphs < len(all_masks):
        masks = rng.sample(all_masks, ngraphs)
    else:
        masks = all_masks
    tot_pairs = 0
    hit = 0
    by_rule = {}
    coll = {}
    unmatched = []
    for mk in masks:
        edges = [pairs[i] for i in range(len(pairs)) if (mk >> i) & 1]
        if not edges:
            continue
        if mmax and len(edges) > mmax:
            continue
        forests = build_forests(n, edges)
        for (g, a, b) in itertools.permutations(range(n), 3):
            MARKS = (g, a, b)
            cl = classes(n, edges, forests, g, a, b)
            if not cl["S"] or not cl["J"]:
                continue
            for F in cl["S"]:
                for G in cl["J"]:
                    tot_pairs += 1
                    arms = arm_sets(n, edges, G, g, a, b)
                    if arms is None:
                        continue
                    got = False
                    for key, R in rule_candidates(n, edges, F, G, arms):
                        Fs = frozenset(F | R)
                        Gs = frozenset(G - R)
                        if not is_forest(n, edges, Fs):
                            continue
                        lab = legal_image(n, edges, Fs, Gs)
                        if lab is None:
                            continue
                        got = True
                        by_rule[key] = by_rule.get(key, 0) + 1
                        if mode == "coll":
                            coll.setdefault((Fs, Gs), []).append((F, G))
                        break
                    if got:
                        hit += 1
                    elif len(unmatched) < 5:
                        unmatched.append((edges, (g, a, b), sorted(F), sorted(G)))
    res = dict(n=n, graphs=len(masks), SJ_pairs=tot_pairs, hit=hit,
               miss=tot_pairs - hit,
               cover=(hit / tot_pairs if tot_pairs else 0.0), by_rule=by_rule)
    if mode == "coll":
        multi = sum(1 for k, v in coll.items() if len(v) > 1)
        res.update(dict(distinct_images=len(coll), images_with_collision=multi,
                        max_preimage=max((len(v) for v in coll.values()), default=0)))
    print(json.dumps(res, ensure_ascii=False))
    for u in unmatched[:3]:
        print("  [MISS] E=%s marks=%s F=%s G=%s" % u)
    return res


def kuhn_match(pre_images, cand_of):
    """
    pre_images: 需求列表（原像）
    cand_of:   原像 -> 候选像列表
    返回 (匹配数, 未匹配数)；匈牙利/Kuhn 增广路。
    """
    match_of_target = {}

    def try_assign(pi, seen):
        for tg in cand_of[pi]:
            if tg in seen:
                continue
            seen.add(tg)
            if tg not in match_of_target or try_assign(match_of_target[tg], seen):
                match_of_target[tg] = pi
                return True
        return False

    unmatched = 0
    for pi in pre_images:
        if not try_assign(pi, set()):
            unmatched += 1
    return len(match_of_target), unmatched


def run_match(n=4, ngraphs=None, seed=1488, max_out=2, cap=4000, mmax=None):
    """逐 (图, 标记) 建二分图（S×J → 合法靶），跑 Kuhn 最大匹配。"""
    global MARKS
    rng = random.Random(seed)
    pairs = list(itertools.combinations(range(n), 2))
    all_masks = list(range(1 << len(pairs)))
    masks = rng.sample(all_masks, ngraphs) if (ngraphs and ngraphs < len(all_masks)) else all_masks
    inst = tot_pre = tot_match = tot_unmatched = 0
    skipped = 0
    bad_inst = 0
    worst = None
    for mk in masks:
        edges = [pairs[i] for i in range(len(pairs)) if (mk >> i) & 1]
        if not edges:
            continue
        if mmax and len(edges) > mmax:
            continue
        forests = build_forests(n, edges)
        for (g, a, b) in itertools.permutations(range(n), 3):
            MARKS = (g, a, b)
            cl = classes(n, edges, forests, g, a, b)
            if not cl["S"] or not cl["J"]:
                continue
            if len(cl["S"]) * len(cl["J"]) > cap:
                skipped += 1
                continue
            inst += 1
            pre = []
            cand_of = {}
            for F in cl["S"]:
                for G in cl["J"]:
                    pre.append((F, G))
                    arms = arm_sets(n, edges, G, g, a, b)
                    cands = []
                    if arms is not None:
                        for lab, Fs, Gs in two_sided_images(n, edges, F, G, arms, max_out=max_out):
                            cands.append((Fs, Gs))
                        if not cands:
                            for key, R in rule_candidates(n, edges, F, G, arms):
                                Fs = frozenset(F | R)
                                Gs = frozenset(G - R)
                                if not is_forest(n, edges, Fs):
                                    continue
                                if legal_image(n, edges, Fs, Gs) is None:
                                    continue
                                cands.append((Fs, Gs))
                    cand_of[(F, G)] = cands
            m, u = kuhn_match(pre, cand_of)
            tot_pre += len(pre)
            tot_match += m
            tot_unmatched += u
            if u > 0:
                bad_inst += 1
                if worst is None or u > worst[0]:
                    worst = (u, edges, (g, a, b), len(pre))
    res = dict(n=n, graphs=len(masks), instances=inst, SJ_pairs=tot_pre,
               matched=tot_match, unmatched=tot_unmatched,
               instances_with_deficit=bad_inst,
               skipped_instances=skipped,
               worst=(dict(unmatched=worst[0], E=worst[1], marks=worst[2], pre=worst[3])
                      if worst else None))
    print(json.dumps(res, ensure_ascii=False))
    return res


if __name__ == "__main__":
    cmd = sys.argv[1] if len(sys.argv) > 1 else "cover"
    n = int(sys.argv[2]) if len(sys.argv) > 2 else 4
    ng = int(sys.argv[3]) if len(sys.argv) > 3 else 0
    if cmd == "match":
        mo = int(sys.argv[4]) if len(sys.argv) > 4 else 2
        cp = int(sys.argv[5]) if len(sys.argv) > 5 else 4000
        mm = int(sys.argv[6]) if len(sys.argv) > 6 else 0
        run_match(n=n, ngraphs=(ng or None), max_out=mo, cap=cp, mmax=(mm or None))
    else:
        run(n=n, ngraphs=(ng or None), mode=("coll" if cmd == "coll" else "cover"))
