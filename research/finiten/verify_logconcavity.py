# -*- coding: utf-8 -*-
"""A29 验证批 · 任务 EXH-3：有限 n 对数凹性压力测试（H_q 凹性猜想的边界搜索）。

动机：EXH-2 在 ER(12/14/16) 14 个实例上未发现 k ↦ log N_k 的凹性违例（lc = N_k²/(N_{k-1}N_{k+1}) ≥ 1.4）。
      若凹性对**全部图**成立，则 R960(ii) 的切线不等式可约化为"κ_q 处右导数 = −β*"这一单条件
      （凹函数被其切线从上方控制）——这是新猜想 conj:Hqconcave 的核心。
本任务：对全部 n=6 的 32768 个图 + n=7/8 的随机样本做穷举搜索，找凹性反例（含 ALOV 型超对数凹的读数）。
输出：decycling_results/finiten/verify_logconcavity.json
"""
from __future__ import annotations

import json
import os
import sys
import itertools

import numpy as np

_HERE = os.path.dirname(os.path.abspath(__file__))
_ROOT = os.path.dirname(os.path.dirname(_HERE))
if _ROOT not in sys.path:
    sys.path.insert(0, _ROOT)

from decycling.paths import out  # noqa: E402


def pf_counts(n, edges):
    """N_k（逐分量 e_i <= v_i，单趟并查集），返回 list。"""
    cnt = [0] * (n + 1)
    for mask in range(1 << n):
        parent = list(range(n))
        vs = [(mask >> v) & 1 for v in range(n)]
        es = [0] * n
        ok = True
        for (u, v) in edges:
            if (mask >> u) & 1 and (mask >> v) & 1:
                a, b = u, v
                while parent[a] != a:
                    a = parent[a]
                while parent[b] != b:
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
        if ok:
            cnt[bin(mask).count("1")] += 1
    return cnt


def worst_lc(N, n):
    """返回 (min_lc, argmin_k, violations)。"""
    best, arg, viol = float("inf"), None, []
    for k in range(1, n):
        if N[k] > 0 and N[k - 1] > 0 and N[k + 1] > 0:
            r = N[k] ** 2 / (N[k - 1] * N[k + 1])
            if r < best:
                best, arg = r, k
            if N[k] ** 2 < N[k - 1] * N[k + 1]:
                viol.append(k)
    return best, arg, viol


def main():
    rep = {"task": "EXH-3", "hypothesis": "k -> log N_k concave (conj:Hqconcave)",
           "violations": [], "n_graphs": 0, "min_lc_overall": None}

    # ---- 全部 n = 6 的图 ----
    n = 6
    pairs = list(itertools.combinations(range(n), 2))
    best_overall, best_graph = float("inf"), None
    nviol = 0
    for em in range(1 << len(pairs)):
        edges = [pairs[i] for i in range(len(pairs)) if (em >> i) & 1]
        N = pf_counts(n, edges)
        lc, argk, viol = worst_lc(N, n)
        rep["n_graphs"] += 1
        if viol:
            nviol += 1
            if len(rep["violations"]) < 20:
                rep["violations"].append({"n": n, "edges": edges, "Nk": N,
                                          "viol_k": viol, "min_lc": lc})
        if lc < best_overall:
            best_overall, best_graph = lc, {"edges": edges, "Nk": N, "argmin_k": argk}
    rep["n6"] = {"graphs": 1 << len(pairs), "graph_with_violation": nviol,
                 "min_lc": best_overall, "argmin_graph": best_graph}

    # ---- n = 7, 8 随机样本 ----
    rng = np.random.default_rng(11)
    for (nn, nsm) in [(7, 4000), (8, 800)]:
        pr = list(itertools.combinations(range(nn), 2))
        best, nv, argbest = float("inf"), 0, None
        for _ in range(nsm):
            keep = rng.random(len(pr)) < 0.35
            edges = [pr[i] for i in range(len(pr)) if keep[i]]
            N = pf_counts(nn, edges)
            lc, argk, viol = worst_lc(N, nn)
            rep["n_graphs"] += 1
            if viol:
                nv += 1
                if len(rep["violations"]) < 20:
                    rep["violations"].append({"n": nn, "edges": edges, "Nk": N,
                                              "viol_k": viol, "min_lc": lc})
            if lc < best:
                best, argbest = lc, {"edges": edges, "Nk": N, "argmin_k": argk}
        rep[f"n{nn}"] = {"sampled": nsm, "graph_with_violation": nv,
                         "min_lc": best, "argmin_graph": argbest}
        print(f"n={nn}: sampled={nsm} violations={nv} min_lc={best}", flush=True)

    _mins = []
    for _key in ("n6", "n7", "n8"):
        if isinstance(rep.get(_key), dict) and rep[_key].get("min_lc") is not None:
            _mins.append(rep[_key]["min_lc"])
    rep["min_lc_overall"] = min(_mins) if _mins else None
    rep["verdict"] = ("未发现凹性违例：conj:Hqconcave 在 n<=8 全图 (n=6) 与样本上成立"
                      if not rep["violations"] else "发现凹性违例：conj:Hqconcave 被证伪")
    rep["ok"] = len(rep["violations"]) == 0
    p_out = out("finiten", "verify_logconcavity.json")
    with open(p_out, "w", encoding="utf-8") as fh:
        json.dump(rep, fh, ensure_ascii=False, indent=1, default=str)
    print(json.dumps({"ok": rep["ok"], "verdict": rep["verdict"],
                      "n_graphs": rep["n_graphs"],
                      "n6": rep["n6"], "out": p_out}, ensure_ascii=False, indent=1))


if __name__ == "__main__":
    main()
