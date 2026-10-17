# -*- coding: utf-8 -*-
"""A29 验证批 · 任务 EXH-5：T3（拼接步）的恒等式验证 —— f(G) = f(C₂) + |fringe|（森林与伪森林两版）。

背景（R997 的 T3）：(U) 的三层分解中，fringe 段与 kernel 段的"拼接"依赖 §2.5 的**边际自由因子化**：
  $f(G)=f(C_2(G))+(n-n_2n)$ **精确**（每个 fringe 分量恰以 1 条边挂在 2-核上）；
  R894-B 进一步给出逐图恒等式 #F_G(k)=Σ_a #F_C(a)·C(n_f,k−a)（森林/伪森林两版皆然）。
本任务在随机图上**独立验证**这两条（含"每 fringe 分量恰 1 条挂边"的结构前提）：
  对每个 (G)：① 算 2-核 C 与 fringe F；② 验"每个 F 的连通分量在 G 中恰有 1 条边进入 C"；
  ③ 暴力枚举 f（最大诱导森林）与 g（最大诱导伪森林）：验 f(G)=f(C)+|F|、g(G)=g(C)+|F|；
  ④ 验 #F_G(k) 的卷积恒等式（逐 k）。
用法: python research/finiten/verify_splicing_T3.py [c_csv] [n_csv] [seeds] [tag]
输出：decycling_results/finiten/verify_splicing_T3_<tag>.json
"""
from __future__ import annotations

import json
import os
import sys
import math

import numpy as np

_HERE = os.path.dirname(os.path.abspath(__file__))
_ROOT = os.path.dirname(os.path.dirname(_HERE))
if _ROOT not in sys.path:
    sys.path.insert(0, _ROOT)

from decycling.paths import out  # noqa: E402
from decycling.graphthy.graphs import sample_er_edges, sample_regular_edges_swap  # noqa: E402


def two_core(n, edges):
    alive = np.ones(n, dtype=bool)
    deg = np.zeros(n, dtype=int)
    for (a, b) in edges:
        deg[a] += 1
        deg[b] += 1
    changed = True
    while changed:
        changed = False
        for v in range(n):
            if alive[v] and deg[v] < 2:
                alive[v] = False
                changed = True
                for (a, b) in edges:
                    if a == v and alive[b]:
                        deg[b] -= 1
                    elif b == v and alive[a]:
                        deg[a] -= 1
                deg[v] = 0
    core = [v for v in range(n) if alive[v]]
    return core


def enum_counts(n, edges, sub):
    """在子集 sub（索引列表）上枚举：返回 (N_forest[k], N_pf[k])，k 为 |A|（全局计数用映射）。"""
    k = len(sub)
    idx = {v: i for i, v in enumerate(sub)}
    sub_edges = [(idx[a], idx[b]) for (a, b) in edges if a in idx and b in idx]
    nf = [0] * (k + 1)
    npp = [0] * (k + 1)
    for mask in range(1 << k):
        parent = list(range(k))
        vs = [(mask >> v) & 1 for v in range(k)]
        es = [0] * k
        ok = True
        for (u, v) in sub_edges:
            if (mask >> u) & 1 and (mask >> v) & 1:
                a, b = u, v
                while parent[a] != a:
                    parent[a] = parent[parent[a]]
                    a = parent[a]
                while parent[b] != b:
                    parent[b] = parent[parent[b]]
                    b = parent[b]
                if a == b:
                    es[a] += 1
                    if es[a] > vs[a]:
                        ok = False
                        break
                else:
                    parent[a] = b
                    vs[b] += vs[a]
                    es[b] += es[a] + 1
                    vs[a] = 0
                    es[a] = 0
                    if es[b] > vs[b]:
                        ok = False
                        break
        if not ok:
            continue
        npp[bin(mask).count("1")] += 1
    # 森林计数：另一次枚举（判 e_i == v_i - 1）
    for mask in range(1 << k):
        parent = list(range(k))
        vs = [(mask >> v) & 1 for v in range(k)]
        es = [0] * k
        ok = True
        for (u, v) in sub_edges:
            if (mask >> u) & 1 and (mask >> v) & 1:
                a, b = u, v
                while parent[a] != a:
                    parent[a] = parent[parent[a]]
                    a = parent[a]
                while parent[b] != b:
                    parent[b] = parent[parent[b]]
                    b = parent[b]
                if a == b:
                    ok = False
                    break
                parent[a] = b
                vs[b] += vs[a]
                vs[a] = 0
        if ok:
            nf[bin(mask).count("1")] += 1
    return nf, npp


def fringe_attachment_check(n, edges, core, fringe):
    """每个 fringe 连通分量在 G 中进入 core 的边数（用并查集在其上的分量）。"""
    core_set = set(core)
    fr_set = set(fringe)
    parent = {v: v for v in fringe}

    def find(a):
        while parent[a] != a:
            parent[a] = parent[parent[a]]
            a = parent[a]
        return a

    for (a, b) in edges:
        if a in fr_set and b in fr_set:
            ra, rb = find(a), find(b)
            if ra != rb:
                parent[ra] = rb
    cross = {}
    for (a, b) in edges:
        for (x, y) in ((a, b), (b, a)):
            if x in fr_set and y in core_set:
                r = find(x)
                cross[r] = cross.get(r, 0) + 1
    vals = sorted(cross.values())
    return vals


def main():
    cs = [float(x) for x in (sys.argv[1].split(",") if len(sys.argv) > 1 else "2.5,3,4")]
    ns = [int(x) for x in (sys.argv[2].split(",") if len(sys.argv) > 2 else "12,14,16")]
    seeds = int(sys.argv[3]) if len(sys.argv) > 3 else 3
    tag = sys.argv[4] if len(sys.argv) > 4 else "er"
    rows = []
    for c in cs:
        for n in ns:
            for s in range(seeds):
                rng = np.random.default_rng(7777 + 31 * n + s)
                u, v = sample_er_edges(n, c, rng)
                edges = list(dict.fromkeys([tuple(sorted((int(a), int(b))))
                                            for a, b in zip(u.tolist(), v.tolist())]))
                core = two_core(n, edges)
                fringe = [x for x in range(n) if x not in set(core)]
                nfG, nppG = enum_counts(n, edges, list(range(n)))
                core_set = set(core)
                nfC, nppC = enum_counts(len(core),
                                        [e for e in edges if e[0] in core_set
                                         and e[1] in core_set],
                                        list(core))
                fG = max(k for k in range(n + 1) if nfG[k] > 0)
                gG = max(k for k in range(n + 1) if nppG[k] > 0)
                fC = max(k for k in range(len(core) + 1) if nfC[k] > 0)
                gC = max(k for k in range(len(core) + 1) if nppC[k] > 0)
                nf_ = len(fringe)
                # 卷积恒等式：#F_G(k) = Σ_a #F_C(a)·C(nf_, k-a)
                conv_ok = True
                for k in range(n + 1):
                    rhs = sum(nfC[a] * math.comb(nf_, k - a)
                              for a in range(0, min(k, len(core)) + 1)
                              if 0 <= k - a <= nf_)
                    if rhs != nfG[k]:
                        conv_ok = False
                        break
                att = fringe_attachment_check(n, edges, core, fringe)
                row = {"c": c, "n": n, "seed": s, "n_core": len(core), "n_fringe": nf_,
                       "f_G": fG, "f_C_plus_fringe": fC + nf_,
                       "forest_splice_ok": bool(fG == fC + nf_),
                       "g_G": gG, "g_C_plus_fringe": gC + nf_,
                       "pf_splice_ok": bool(gG == gC + nf_),
                       "conv_identity_ok": bool(conv_ok),
                       "fringe_cross_edges": att,
                       "all_fringe_comps_cross_one": bool(all(x == 1 for x in att))}
                rows.append(row)
                print(json.dumps(row, ensure_ascii=False), flush=True)
    bad = [r for r in rows if not (r["forest_splice_ok"] and r["pf_splice_ok"]
                                   and r["conv_identity_ok"]
                                   and r["all_fringe_comps_cross_one"])]
    rep = {"task": "EXH-5", "rows": rows, "n_bad": len(bad), "bad_examples": bad[:5],
           "ok": len(bad) == 0,
           "verdict": ("T3 拼接恒等式（含每 fringe 分量恰 1 挂边 + 逐 k 卷积）在全部实例上成立"
                       if not bad else "存在违例，见 bad_examples")}
    p_out = out("finiten", f"verify_splicing_T3_{tag}.json")
    with open(p_out, "w", encoding="utf-8") as fh:
        json.dump(rep, fh, ensure_ascii=False, indent=1, default=str)
    print("=" * 50)
    print(json.dumps({"ok": rep["ok"], "verdict": rep["verdict"], "n_cases": len(rows),
                      "out": p_out}, ensure_ascii=False))


if __name__ == "__main__":
    main()
