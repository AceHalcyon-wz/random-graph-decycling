# -*- coding: utf-8 -*-
"""A29 验证批 · 任务 EXH-2：有限 n 精确熵结构与 R960 的等价链条（Laplace / 切线 / 对数凹性 / ALOV）。

验证对象（权威文档附录 F：R942 / R960）：
  (1) Laplace 恒等式的有限形态：|log Z(e^β)/n − max_k(βk + log N_k)/n| ≤ log(n+1)/n（逐图精确上界）
  (2) R942(C)：#{A 可行: |A| ≥ κn} ≤ Z(e^β) e^{−βκn}（逐图精确）
  (3) R960(ii) 的结构前提：k ↦ log N_k 是否凹（凹 ⟹ 任意切线均为上界 ⟹ 切线不等式机制成立）；
      并检查 ALOV 型超对数凹（拟阵不变量）是否成立——R961(i) 已证族非拟阵，此处给出定量读数。
  (4) 退火—淬火缺口：E[N_{κn}] 的率 vs N_{κn} 的逐图率（同 κ，多 seed）。

方法：2^n 全枚举（n ≤ 16），独立并查集可行性判定；输出逐图/逐 k 的精确量。
输出：decycling_results/finiten/verify_entropy_R960.json
"""
from __future__ import annotations

import json
import math
import os
import sys

import numpy as np

_HERE = os.path.dirname(os.path.abspath(__file__))
_ROOT = os.path.dirname(os.path.dirname(_HERE))
if _ROOT not in sys.path:
    sys.path.insert(0, _ROOT)

from decycling.paths import out  # noqa: E402


def pf_counts(n, edges, subsets=None):
    """N_k = # 可行 size-k 集（穷举 + 单趟并查集记账：逐分量 e_i <= v_i）。"""
    cnt = [0] * (n + 1)
    rangem = range(1 << n) if subsets is None else subsets
    for mask in rangem:
        parent = list(range(n))
        vs = [0] * n
        es = [0] * n
        for v in range(n):
            if (mask >> v) & 1:
                vs[v] = 1

        def find(a):
            while parent[a] != a:
                parent[a] = parent[parent[a]]
                a = parent[a]
            return a

        ok = True
        for (u, v) in edges:
            if (mask >> u) & 1 and (mask >> v) & 1:
                ru, rv = find(u), find(v)
                if ru == rv:
                    es[ru] += 1
                    if es[ru] > vs[ru]:
                        ok = False
                        break
                else:
                    parent[ru] = rv
                    vs[rv] += vs[ru]
                    es[rv] += es[ru] + 1
                    vs[ru] = 0
                    es[ru] = 0
                    if es[rv] > vs[rv]:
                        ok = False
                        break
        if ok:
            cnt[bin(mask).count("1")] += 1
    return cnt


def er_sample(n, c, rng):
    p = c / n
    A = rng.random((n, n)) < p
    A = np.triu(A, 1)
    iu, iv = np.nonzero(A)
    return [(int(a), int(b)) for a, b in zip(iu, iv)]


def main():
    rep = {"task": "EXH-2", "round": "A29-verify", "runs": [], "failures": []}
    rng = np.random.default_rng(7)

    plan = [(12, 3.0, 4), (14, 3.0, 3), (16, 3.0, 3), (16, 5.0, 2), (14, 2.0, 2)]
    agg = {}
    for (n, c, nseed) in plan:
        for si in range(nseed):
            edges = er_sample(n, c, rng)
            Nk = pf_counts(n, edges)
            LZ = {}   # log Z at lambda
            for beta in [1.0, 3.0, 6.0, 12.0]:
                Z = sum(cnt * math.exp(beta * k) for k, cnt in enumerate(Nk))
                LZ[beta] = math.log(Z) / n
            # (1) Laplace
            lap = {}
            for beta in [1.0, 3.0, 6.0, 12.0]:
                best = max(beta * k + math.log(cnt) for k, cnt in enumerate(Nk) if cnt > 0)
                lap[beta] = {"logZ_over_n": LZ[beta], "maxplus_over_n": best / n,
                             "gap": LZ[beta] - best / n,
                             "bound": math.log(n + 1) / n}
            # (2) R942(C)
            r942 = []
            m_max = max(k for k in range(n + 1) if Nk[k] > 0)
            for kappa in [0.3, 0.5, 0.7]:
                thr = int(math.ceil(kappa * n))
                lhs = sum(Nk[k] for k in range(thr, n + 1))
                beta = 3.0
                Z = math.exp(n * LZ[beta])
                rhs = Z * math.exp(-beta * thr)
                r942.append({"kappa": kappa, "lhs_count_le_rhs": bool(lhs <= rhs + 1e-9),
                             "lhs": lhs, "rhs": rhs})
            # (3) log-concavity / ALOV
            ks = [k for k in range(n + 1) if Nk[k] > 0]
            lc_viol = []
            ulc_min, ulc_arg = 1e18, None
            for k in range(1, n):
                if Nk[k] > 0 and Nk[k - 1] > 0 and Nk[k + 1] > 0:
                    if Nk[k] ** 2 < Nk[k - 1] * Nk[k + 1]:
                        lc_viol.append(k)
                    Cn = math.comb
                    ulc = (Nk[k] / Cn(n, k)) ** 2 / (
                        (Nk[k - 1] / Cn(n, k - 1)) * (Nk[k + 1] / Cn(n, k + 1)))
                    if ulc < ulc_min:
                        ulc_min, ulc_arg = ulc, k
            # (4) 退火 vs 淬火
            agg.setdefault((n, c), []).append(Nk)
            run = {"n": n, "c": c, "seed": si, "Nk": Nk, "m_max": m_max,
                   "laplace": lap, "r942C": r942,
                   "logconcave_violations": lc_viol, "ulc_min": round(ulc_min, 5),
                   "ulc_argmin_k": ulc_arg}
            rep["runs"].append(run)
            for beta, d in lap.items():
                if d["gap"] > d["bound"] + 1e-12:
                    rep["failures"].append(f"Laplace gap exceeds bound: n={n} beta={beta}")
            if not all(r["lhs_count_le_rhs"] for r in r942):
                rep["failures"].append(f"R942(C) violated: n={n} c={c}")

    # 汇总：逐 (n,c) 的退火/淬火对比
    summary = []
    for (n, c), runs in sorted(agg.items()):
        arr = np.array([r for r in runs], dtype=float)
        mean = arr.mean(axis=0)
        ann = np.where(mean > 0, np.log(np.maximum(mean, 1e-300)) / n, -np.inf)
        with np.errstate(divide="ignore"):
            q_mean = np.mean(np.where(arr > 0, np.log(np.maximum(arr, 1)), 0.0), axis=0) / n
        key = [(k, round(float(ann[k]), 4), round(float(q_mean[k]), 4))
               for k in range(n + 1) if mean[k] > 0]
        summary.append({"n": n, "c": c, "nseeds": len(runs),
                        "k_annealed_quenched": key})
    rep["annealed_vs_quenched"] = summary
    rep["ok"] = len(rep["failures"]) == 0

    p_out = out("finiten", "verify_entropy_R960.json")
    with open(p_out, "w", encoding="utf-8") as fh:
        json.dump(rep, fh, ensure_ascii=False, indent=1, default=str)

    # 控制台摘要
    print(json.dumps({"ok": rep["ok"], "failures": rep["failures"][:5],
                      "n_runs": len(rep["runs"]), "out": p_out}, ensure_ascii=False))
    for r in rep["runs"][:20]:
        print(f"n={r['n']} c={r['c']} s={r['seed']} m_max={r['m_max']} "
              f"lc_viol={r['logconcave_violations']} ulc_min={r['ulc_min']}@{r['ulc_argmin_k']}")
    for s in summary:
        print("annealed/quenched n,c =", s["n"], s["c"], s["k_annealed_quenched"])


if __name__ == "__main__":
    main()
