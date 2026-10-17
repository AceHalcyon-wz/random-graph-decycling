# -*- coding: utf-8 -*-
"""
R1488 — n=6 残差的判决性诊断：区分「无像型」与「容量型」。

未匹配的 (F,G) 必居其一：
  I 型（无像型）：移动族给不出任何合法像（cand 为空）⟹ 移动类型不足。
  II 型（容量型）：有合法像，但 Kuhn 最大匹配仍漏掉它 ⟹ Hall 容量不足
                  （即 S·J 的需求在严格靶的邻域结构上不满足 Hall 条件）。
二者的作战含义完全不同，必须先判决再动手。

用法: python research/r1488_residual_diag.py [n] [ngraphs] [max_out] [cap] [mmax]
"""
from __future__ import annotations
import sys, json, random, itertools
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import research.r1487_sj_injection as M
from research.r1487_sj_injection import (build_forests, classes, arm_sets,
                                         is_forest, legal_image, kuhn_match)


def diag(n=6, ngraphs=10, max_out=3, cap=2000, mmax=9, seed=1488):
    rng = random.Random(seed)
    pairs = list(itertools.combinations(range(n), 2))
    masks = rng.sample(list(range(1 << len(pairs))), ngraphs)
    inst = tot = unm = 0
    typeI = typeII = 0
    prof = []
    for mk in masks:
        edges = [pairs[i] for i in range(len(pairs)) if (mk >> i) & 1]
        if not edges or (mmax and len(edges) > mmax):
            continue
        forests = build_forests(n, edges)
        for (g, a, b) in itertools.permutations(range(n), 3):
            M.MARKS = (g, a, b)
            cl = classes(n, edges, forests, g, a, b)
            if not cl["S"] or not cl["J"]:
                continue
            if len(cl["S"]) * len(cl["J"]) > cap:
                continue
            inst += 1
            pre, cand = [], {}
            for F in cl["S"]:
                for G in cl["J"]:
                    pre.append((F, G))
                    ar = arm_sets(n, edges, G, g, a, b)
                    cs = []
                    if ar is not None:
                        Rs = []
                        for k in ("Qca", "Qcb", "Qcg", "Qab", "Qag", "Qbg"):
                            R = frozenset(e for e in ar[k] if e not in F)
                            if R:
                                Rs.append(R)
                        FG = sorted(e for e in F if e not in G)
                        As = [frozenset()]
                        for r in range(1, max_out + 1):
                            As += [frozenset(c) for c in itertools.combinations(FG, r)]
                        for R in Rs:
                            for A in As:
                                Fs = frozenset((F - A) | R)
                                Gs = frozenset((G - R) | A)
                                if not is_forest(n, edges, Fs):
                                    continue
                                if not is_forest(n, edges, Gs):
                                    continue
                                if legal_image(n, edges, Fs, Gs) is None:
                                    continue
                                cs.append((Fs, Gs))
                    cand[(F, G)] = cs
            m, u = kuhn_match(pre, cand)
            tot += len(pre); unm += u
            if u:
                # 重新跑一次并抓出真正未匹配的（Kuhn 不报名字，直接重算被占像）
                occ = {}
                for pi in pre:
                    got = None
                    for tg in cand[pi]:
                        if tg not in occ:
                            occ[tg] = pi; got = tg; break
                    if got is None:
                        # 尝试增广（贪心失败不代表 Kuhn 失败），标为候选未匹配
                        if not cand[pi]:
                            typeI += 1
                            if len(prof) < 6:
                                ar = arm_sets(n, edges, pi[1], g, a, b)
                                prof.append(dict(E=[list(e) for e in edges],
                                                 marks=[g, a, b],
                                                 F=sorted(pi[0]), G=sorted(pi[1]),
                                                 arms=({k: sorted(v) for k, v in ar.items()
                                                        if isinstance(v, frozenset)}
                                                       if ar else None),
                                                 c=(ar["c"] if ar else None)))
                        else:
                            typeII += 1
    print(json.dumps(dict(n=n, graphs=len(masks), instances=inst, SJ=tot,
                          unmatched=unm, typeI_no_image=typeI,
                          typeII_capacity=typeII, note="贪心口径：II 型为上界"),
                     ensure_ascii=False))
    for p in prof:
        print("  [I型] ", json.dumps(p, ensure_ascii=False))


if __name__ == "__main__":
    a = sys.argv[1:]
    diag(n=int(a[0]) if len(a) > 0 else 6,
         ngraphs=int(a[1]) if len(a) > 1 else 10,
         max_out=int(a[2]) if len(a) > 2 else 3,
         cap=int(a[3]) if len(a) > 3 else 2000,
         mmax=int(a[4]) if len(a) > 4 else 9)
