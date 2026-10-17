# -*- coding: utf-8 -*-
"""R1245：openai/math 可借鉴方法 B（阈值收敛三段式）在 GAP-48/P1b 上的可判定探针。

来源：附录 H.3-B（家族 235 三段式：封顶中心 + 亚线性涨落 + 跨尺寸比较）
      与附录 H 的 P1 行动（"先做亚线性涨落的可判定数值探针，复用既有精确谱机器"）。

数据：既有精确伪森林全谱 JSON（`pf_lean_n{26,28,30}_c30_{s}`，每 n 20 seed，等种子数合规 D-75）。
产出（全部逐 seed + 跨 seed 统计）：
  (1) 封顶中心 m_n = k_max/n 的跨 seed 涨落（均值/std/min/max）；
  (2) 涨落直方图量：对每个 k ≤ min_s k_max，中心 c_k = mean_s log N_k，逐 seed 偏差 |log N_k − c_k|，
      报 max_{s,k} 与逐 k 的最大跨 seed std —— 检验"亚线性"（是否随 n 有界/慢增长）；
  (3) 与退火率 A(κ)=H(κ)−cκ²/2+κln(cκ)+1/(2c) 的逐点差（淬火—退火缺口）：
      逐 seed max_k[(1/n)log N_k − A(k/n)]、均值、以及 κ_q 邻域的值（对表 −A(κ_q)=−0.26446）；
  (4) 针尖 N_{k_max} 的逐 seed 值（重尾核查）与 GAP-48 预算量 B_k = β* − log(κ_q/(θ_RS·BO_k)) 的对照。
落盘：decycling_results/finiten/r1245_fluctuation_probe.json
"""
import json
import glob
import math

import numpy as np

from decycling.paths import out

C = 3.0
BETA_STAR = 44.0          # §0.2（c=3 退化危机边缘的 β*）
THETA_RS = 0.13480        # §0.1 锁定值
KAPPA_Q = 1.0 - THETA_RS  # 0.8652


def load(n):
    rows = []
    for f in sorted(glob.glob(out("finiten", f"pf_lean_n{n}_c30_*.json"))):
        d = json.load(open(f, encoding="utf-8"))
        rows.append(d)
    return rows


def H(x):
    if x <= 0 or x >= 1:
        return 0.0
    return -x * math.log(x) - (1 - x) * math.log(1 - x)


def A(kappa):
    return H(kappa) - C * kappa ** 2 / 2 + kappa * math.log(C * kappa) + 1 / (2 * C)


def main():
    report = {"c": C, "seeds_per_n": {}, "diagnostics": {}}
    for n in (26, 28, 30):
        rows = load(n)
        seeds = len(rows)
        report["seeds_per_n"][n] = seeds
        kmax = np.array([r["k_max"] for r in rows], dtype=float)
        nkmax = np.array([r["N_kmax"] for r in rows], dtype=float)
        # (1) 封顶中心涨落
        rec = {
            "k_max_over_n_mean": float(np.mean(kmax) / n),
            "k_max_over_n_std": float(np.std(kmax) / n),
            "k_max_min": int(kmax.min()), "k_max_max": int(kmax.max()),
            "k_max_std": float(np.std(kmax)),
            "N_kmax_values": sorted(int(x) for x in nkmax),
            "N_kmax_mean": float(np.mean(nkmax)), "N_kmax_median": float(np.median(nkmax)),
            "logN_kmax_mean": float(np.mean(np.log(np.maximum(nkmax, 1)))),
        }
        # (2) 全谱跨 seed 涨落
        K = int(kmax.min())
        logN = np.full((seeds, K + 1), np.nan)
        for s, r in enumerate(rows):
            Npf = r["Npf"]
            for k in range(K + 1):
                logN[s, k] = math.log(Npf[k]) if Npf[k] > 0 else np.nan
        center = np.nanmean(logN, axis=0)
        dev = np.abs(logN - center[None, :])
        rec["K_common"] = K
        rec["max_dev_logN"] = float(np.nanmax(dev))
        rec["max_dev_logN_over_n"] = float(np.nanmax(dev) / n)
        std_k = np.nanstd(logN, axis=0)
        rec["max_std_logN"] = float(np.nanmax(std_k))
        rec["max_std_over_sqrt_n"] = float(np.nanmax(std_k) / math.sqrt(n))
        # (3) 淬火—退火缺口
        gap = np.full_like(logN, np.nan)
        for s in range(seeds):
            for k in range(1, K + 1):
                if not math.isnan(logN[s, k]):
                    gap[s, k] = logN[s, k] / n - A(k / n)
        rec["gap_max_overs_k"] = float(np.nanmax(gap))
        rec["gap_mean_over_seeds_at_max"] = float(np.nanmean([np.nanmax(gap[s]) for s in range(seeds)]))
        # κ_q 邻域（k 最接近 κ_q n 的两个点）
        kq = KAPPA_Q * n
        kids = sorted(range(1, K + 1), key=lambda k: abs(k - kq))[:2]
        rec["gap_near_kappa_q"] = {int(k): float(np.nanmean(gap[:, k])) for k in kids}
        rec["A_at_kappa_q_neg"] = -A(KAPPA_Q)
        # (4) GAP-48 预算对照（BO_k 与预算）
        p = C / n
        budgets = {}
        for k in range(1, K + 1):
            BO = (1 - p) ** k + k * p * (1 - p) ** (k - 1)
            budgets[k] = BETA_STAR - math.log(KAPPA_Q / (THETA_RS * BO))
        rec["budget_min"] = float(min(budgets.values()))
        rec["budget_max"] = float(max(budgets.values()))
        rec["max_dev_vs_budget_ratio"] = float(np.nanmax(dev) / min(budgets.values()))
        # (3b) 秩基顶层读数（k = k_max(s), k_max(s)−1）：不受跨 seed 固定 k 截断影响
        top = []
        for s, r in enumerate(rows):
            km = r["k_max"]
            Npf = r["Npf"]
            for j in (0, 1, 2):
                k = km - j
                if k >= 1 and Npf[k] > 0:
                    lv = math.log(Npf[k])
                    top.append((s, j, k, lv / n, lv / n - A(k / n)))
        import collections
        agg = collections.defaultdict(list)
        for (s, j, k, r1, gr) in top:
            agg[j].append((r1, gr))
        rec["top_layer"] = {int(j): {
            "rate_mean": float(np.mean([a for a, _ in agg[j]])),
            "rate_std": float(np.std([a for a, _ in agg[j]])),
            "gap_mean": float(np.mean([b for _, b in agg[j]])),
            "gap_min": float(np.min([b for _, b in agg[j]])),
            "gap_max": float(np.max([b for _, b in agg[j]])),
            "n_obs": len(agg[j]),
        } for j in agg}
        report["diagnostics"][n] = rec
        print(f"n={n} seeds={seeds} k_max/n={rec['k_max_over_n_mean']:.4f}"
              f"(±{rec['k_max_over_n_std']:.4f}) maxdev={rec['max_dev_logN']:.2f}"
              f"(/n={rec['max_dev_logN_over_n']:.4f}) maxstd={rec['max_std_logN']:.2f}"
              f" gapmax={rec['gap_max_overs_k']:.4f} budgetmin={rec['budget_min']:.1f}"
              f" ratio={rec['max_dev_vs_budget_ratio']:.3f}", flush=True)
        print(f"   N_kmax values: {rec['N_kmax_values']}", flush=True)
        print(f"   gap near kappa_q: {rec['gap_near_kappa_q']} (target {rec['A_at_kappa_q_neg']:.5f})", flush=True)
        tl = rec["top_layer"]
        print(f"   top layer rates: j=0 {tl[0]['rate_mean']:.4f}±{tl[0]['rate_std']:.4f}"
              f" (gap {tl[0]['gap_mean']:+.4f}); j=1 {tl[1]['rate_mean']:.4f}±{tl[1]['rate_std']:.4f}"
              f" (gap {tl[1]['gap_mean']:+.4f})", flush=True)

    with open(out("finiten", "r1245_fluctuation_probe.json"), "w", encoding="utf-8") as fh:
        json.dump(report, fh, ensure_ascii=False, indent=1)
    print("saved", out("finiten", "r1245_fluctuation_probe.json"), flush=True)


if __name__ == "__main__":
    main()