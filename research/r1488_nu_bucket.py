# -*- coding: utf-8 -*-
"""
R1488 — D ≥_coeff 0 的逐 ν 桶判决（极大族 = 同 ν 任意重分配）。

结构事实（R1488-A）：移动只在重数-1 边上交换归属（A ⊆ F\\G 出、R ⊆ G\\F 入），
故可达像集 ≡ 与 (F,G) 有相同逐边重数向量 ν 的**全部**森林对（2^{|U|} 个，U = ν 的 1-边集）。
⟹ 极大族下 "匹配存在" ⟺ 逐 ν 桶计数不等式
     #{(F,G) ∈ S×J : ν_F+ν_G = ν}  ≤  #{(F*,G*) ∈ (T1×T2)⊎(P×(Z−J)) : ν_{F*}+ν_{G*} = ν}
而 ν 恰是单项式的边重数向量 ⟹ 该不等式对一切 ν 成立 **⟺ D ≥_coeff 0**。

用法: python research/r1488_nu_bucket.py [n] [ngraphs] [mmax] [seed]
"""
from __future__ import annotations
import sys, json, random, itertools
from collections import Counter
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import research.r1487_sj_injection as M
from research.r1487_sj_injection import build_forests, classes, is_forest, pattern


def nu_of(n_edges, F, G):
    v = [0] * n_edges
    for e in F:
        v[e] += 1
    for e in G:
        v[e] += 1
    return tuple(v)


def run(n=6, ngraphs=10, mmax=9, seed=14881, cap=20000):
    rng = random.Random(seed)
    pairs = list(itertools.combinations(range(n), 2))
    masks = rng.sample(list(range(1 << len(pairs))), ngraphs)
    inst = 0
    viol_buckets = 0
    viol_inst = 0
    worst = None
    tot_src = tot_tgt = 0
    for mk in masks:
        edges = [pairs[i] for i in range(len(pairs)) if (mk >> i) & 1]
        if not edges or (mmax and len(edges) > mmax):
            continue
        m = len(edges)
        forests = build_forests(n, edges)
        for (g, a, b) in itertools.permutations(range(n), 3):
            M.MARKS = (g, a, b)
            cl = classes(n, edges, forests, g, a, b)
            if not cl["S"] or not cl["J"]:
                continue
            if len(cl["S"]) * len(cl["J"]) > cap:
                continue
            inst += 1
            src = Counter()
            for F in cl["S"]:
                for G in cl["J"]:
                    src[nu_of(m, F, G)] += 1
            tgt = Counter()
            ZmJ = set(cl["S"]) | set(cl["T1"]) | set(cl["T2"]) | set(cl["P"])
            for F in cl["T1"]:
                for G in cl["T2"]:
                    tgt[nu_of(m, F, G)] += 1
            for F in cl["P"]:
                for G in ZmJ:
                    tgt[nu_of(m, F, G)] += 1
            tot_src += sum(src.values()); tot_tgt += sum(tgt.values())
            bad = 0
            for v, c in src.items():
                d = tgt.get(v, 0)
                if c > d:
                    bad += 1
                    viol_buckets += 1
                    if worst is None or (c - d) > worst[0]:
                        worst = (c - d, [list(e) for e in edges], [g, a, b], list(v), c, d)
            if bad:
                viol_inst += 1
    print(json.dumps(dict(n=n, graphs=len(masks), instances=inst,
                          src_pairs=tot_src, tgt_pairs=tot_tgt,
                          violating_buckets=viol_buckets,
                          violating_instances=viol_inst,
                          worst=(dict(deficit=worst[0], E=worst[1], marks=worst[2],
                                      nu=worst[3], src=worst[4], tgt=worst[5])
                                 if worst else None)), ensure_ascii=False))
    return 0 if viol_buckets == 0 else 1


if __name__ == "__main__":
    a = sys.argv[1:]
    sys.exit(run(n=int(a[0]) if len(a) > 0 else 6,
                 ngraphs=int(a[1]) if len(a) > 1 else 10,
                 mmax=int(a[2]) if len(a) > 2 else 9,
                 seed=int(a[3]) if len(a) > 3 else 14881))
