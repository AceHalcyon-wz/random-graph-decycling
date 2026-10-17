# -*- coding: utf-8 -*-
"""A29 验证批 · 任务 NUM-7「针尖探针」：极大可行集的**个数**（(L)/(U) 的"1 到 e^{o(n)}"窗口检验）。

动机（R960(iii) / R988 / A30）：(U) 在 κ_q 处要求 $H_q(\kappa_q)=0$（计数次指数），而 R959(iii) 的
存在侧只需**一个**对象。两者合起来的图像 = "极大可行集是极少数（针尖）：至少 1 个、至多 e^{o(n)} 个"。
若该图像为真，则任何只用局部信息的算法只能到 $\kappa_q-\delta_{\rm algo}$（解释 R984 的 0.002 残余）。

本任务：对小 n 用**精确枚举**测
  (a) $m_{\max}$ = 极大可行（伪森林）集大小，与森林版对照（检验 $E_0\approx\varphi$）；
  (b) $N_{m_{\max}}$ = 达到最大值的可行集**个数**（及 $N_{m_{\max}-1}$），逐 n 报分布；
  (c) 计数增长的标度：$\log N_{m_{\max}}$ 随 n 的斜率是否→0（针尖）还是 Θ(1)（大量极大集）。
「是否针尖」在小 n 不可能定谳（有限尺寸），故本任务只给**趋势与上界**，并按 D-50 报逐规模分布。
用法: python research/finiten/verify_needle_count.py [c_csv] [n_csv] [seeds] [tag]
输出：decycling_results/finiten/verify_needle_count_<tag>.json
"""
from __future__ import annotations

import json
import os
import sys

import numpy as np

_HERE = os.path.dirname(os.path.abspath(__file__))
_ROOT = os.path.dirname(os.path.dirname(_HERE))
if _ROOT not in sys.path:
    sys.path.insert(0, _ROOT)

from decycling.paths import out  # noqa: E402
from decycling.graphthy.graphs import sample_er_edges  # noqa: E402


def counts_by_k(n, edges):
    """一次枚举同时数 forest / pseudoforest：返回 (N_for[k], N_pf[k])。"""
    nf = [0] * (n + 1)
    npp = [0] * (n + 1)
    for mask in range(1 << n):
        parent = list(range(n))
        vs = [(mask >> v) & 1 for v in range(n)]
        es = [0] * n
        forest, pf = True, True
        for (u, v) in edges:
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
                        pf = False
                        break
                    if not forest:
                        pass
                    else:
                        # 每分量 e <= v-1：加圈即破森林
                        forest = False
                else:
                    parent[a] = b
                    vs[b] += vs[a]
                    es[b] += es[a] + 1
                    vs[a] = 0
                    es[a] = 0
                    if es[b] > vs[b]:
                        pf = False
                        break
        k = bin(mask).count("1")
        # 逐分量再确认森林性（上面的早退可能漏判）
        if pf or forest:
            npp[k] += 1
        if forest:
            nf[k] += 1
    # 森林的严格判定：用并查集逐分量复核 e == v-1
    return nf, npp


def counts_by_k_strict(n, edges):
    """严格版：逐分量判断 e <= v-1（forest）与 e <= v（pseudoforest）。"""
    nf = [0] * (n + 1)
    npp = [0] * (n + 1)
    for mask in range(1 << n):
        parent = list(range(n))
        vs = [(mask >> v) & 1 for v in range(n)]
        es = [0] * n
        ok_pf = True
        for (u, v) in edges:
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
                        ok_pf = False
                        break
                else:
                    parent[a] = b
                    vs[b] += vs[a]
                    es[b] += es[a] + 1
                    vs[a] = 0
                    es[a] = 0
                    if es[b] > vs[b]:
                        ok_pf = False
                        break
        if not ok_pf:
            continue
        k = bin(mask).count("1")
        npp[k] += 1
        # 森林性：逐分量 e == v-1
        roots = {}
        for v in range(n):
            if (mask >> v) & 1:
                a = v
                while parent[a] != a:
                    a = parent[a]
                roots[a] = True
        e_by_root = {r: 0 for r in roots}
        for (u, v) in edges:
            if (mask >> u) & 1 and (mask >> v) & 1:
                a = u
                while parent[a] != a:
                    a = parent[a]
                e_by_root[a] = e_by_root.get(a, 0) + 1
        v_by_root = {}
        for v in range(n):
            if (mask >> v) & 1:
                a = v
                while parent[a] != a:
                    a = parent[a]
                v_by_root[a] = v_by_root.get(a, 0) + 1
        if all(e_by_root[r] == v_by_root[r] - 1 for r in roots):
            nf[k] += 1
    return nf, npp


def main():
    cs = [float(x) for x in (sys.argv[1].split(",") if len(sys.argv) > 1 else "3,4")]
    ns = [int(x) for x in (sys.argv[2].split(",") if len(sys.argv) > 2
                           else "10,12,14,16,18")]
    seeds = int(sys.argv[3]) if len(sys.argv) > 3 else 3
    tag = sys.argv[4] if len(sys.argv) > 4 else "er"
    rows = []
    for c in cs:
        for n in ns:
            for s in range(seeds):
                rng = np.random.default_rng(4242 + 97 * n + 13 * int(c) + s)
                u, v = sample_er_edges(n, c, rng)
                edges = list(dict.fromkeys([tuple(sorted((int(a), int(b))))
                                            for a, b in zip(u.tolist(), v.tolist())]))
                nf, npp = counts_by_k_strict(n, edges)
                kmax_pf = max(k for k in range(n + 1) if npp[k] > 0)
                kmax_f = max(k for k in range(n + 1) if nf[k] > 0)
                row = {"c": c, "n": n, "seed": s, "m": len(edges),
                       "kmax_pf": kmax_pf, "kmax_forest": kmax_f,
                       "N_at_kmax_pf": npp[kmax_pf], "N_at_kmax_forest": nf[kmax_f],
                       "N_at_kmax_minus1_pf": npp[kmax_pf - 1],
                       "phi_over_n": (n - kmax_f) / n, "E0_over_n": (n - kmax_pf) / n,
                       "logN_kmax": float(np.log(npp[kmax_pf]))}
                rows.append(row)
                print(json.dumps(row, ensure_ascii=False), flush=True)
    dist = []
    for c in cs:
        for n in ns:
            sel = [r for r in rows if r["c"] == c and r["n"] == n]
            if not sel:
                continue
            dist.append({"c": c, "n": n, "seeds": len(sel),
                         "kmax_pf": [r["kmax_pf"] for r in sel],
                         "N_at_kmax_pf": [r["N_at_kmax_pf"] for r in sel],
                         "N_at_kmax_minus1_pf": [r["N_at_kmax_minus1_pf"] for r in sel],
                         "logN_kmax_list": [round(r["logN_kmax"], 3) for r in sel],
                         "phi_med": float(np.median([r["phi_over_n"] for r in sel]))})
    rep = {"task": "NUM-7", "rows": rows, "per_scale": dist,
           "verdict_hint": ("极大集个数为小整数（针尖图像的有限 n 支持）"
                            if all(max(d["N_at_kmax_pf"]) <= 20 for d in dist)
                            else "极大集个数较大，须看 logN 随 n 的标度")}
    p_out = out("finiten", f"verify_needle_count_{tag}.json")
    with open(p_out, "w", encoding="utf-8") as fh:
        json.dump(rep, fh, ensure_ascii=False, indent=1, default=str)
    print("=" * 50)
    print(json.dumps(rep["verdict_hint"], ensure_ascii=False))
    for d in dist:
        print(json.dumps(d, ensure_ascii=False))
    print("->", p_out)


if __name__ == "__main__":
    main()
