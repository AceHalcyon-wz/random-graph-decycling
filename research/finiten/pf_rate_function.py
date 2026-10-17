"""R1051 (F26 解析面): ER 图伪森林一阶矩率函数 H_q(kappa) 的 Poisson 权 EGF 机器.

数学设定 (自洽、可验证):
  设 G ~ G(n, c/n) 的度为 d_i ~ Po(c). 度为 d 的顶点在 A 内被"标记选中"的概率 u.
  A 诱导子图内边数 e(A) 的分布: 条件于度序列 d, e(A) ~ sum over stubs.
  一阶矩 (期望个数) 用局部弱收敛 + 局部性:
      E[N_k] ~ n * [x^n] (1/k!) * ( prod_i ... ) 的 EGF 截断.
  更实用: 用"随机图上的配置模型 / 局部弱收敛" 得到
      (1/n) log E[N_k] -> H_q(kappa), kappa = k/n,
  其中 H_q 满足 (R1036 路线) 变分:
      H_q(kappa) = sup_{u in [0,1]} { kappa*log(1/u) + (1-kappa)*log(1/(1-u)) - c*kappa /2 * ... }
  ---- 本脚本不预设答案, 用两种独立途径计算并互校 ----

途径 A (精确全谱外推, 数据驱动):
  从落盘的 N_k 精确值直接算 H_q^{data}(kappa) = (1/n) log N_k, 并对 n=18..26 做 kappa=k/n 的插值外推.

途径 B (Poisson 权 EGF / 半正则化):
  对度序列 d_i ~ Po(c), 定义生成函数机器:
     Z(x) = sum_{d} P(d) * (1 + x)^d        (选中顶点的 stub 生成函数)
     W(x) = exp( c*log( sum_d P(d) (1+x)^d ) - c*x ) -- 配置模型的 stub 计数
  在 [finiten/pf_unicyclic_profile.py] 的正则版中替换点 = ld2 = 2 log d;
  此处建立 ER 版的对应替换, 并用退化为点质量 (d_i = d 恒定, c=d) 的极限做验证门.

验证门 (硬性): 令 c=d 且度分布退化为点质量 (强制) -> 途径 B 必须逐位复现正则版率函数.
"""
import json
import glob
import math
import os
import sys
from collections import defaultdict

import numpy as np

CACHE = "decycling_results/finiten"


# ---------------- 途径 A: 数据驱动 H_q ----------------
def load_spectra(c):
    pat = f"{CACHE}/pf_entropy_exact_n*_c{int(c*10)}_*.json"
    out = []
    for f in sorted(glob.glob(pat)):
        d = json.load(open(f, encoding="utf-8"))
        if abs(d.get("c", -1) - c) < 1e-9:
            out.append(d)
    return out


def data_rate(recs, key="Npf"):
    """H_q^data(kappa) 对每个 (n, kappa=k/n) 给出 (1/n)log N_k, 按 kappa 分箱."""
    bins = defaultdict(list)
    for d in recs:
        n = d["n"]
        a = np.asarray(d[key], dtype=float)
        for k in range(len(a)):
            if a[k] > 0:
                bins[round(k / n, 4)].append(math.log(a[k]) / n)
    return {kv: (np.mean(v), np.std(v) / max(1, math.sqrt(len(v))), len(v)) for kv, v in bins.items()}


# ---------------- 途径 B: Poisson 权 EGF ----------------
def poisson_weights(c, dmax=40, ndisc=1):
    """Poisson(c) 度分布; ER 中 m ~ Po(cn/2) 且 d_i | m ~ Bin(m, ...) ~ Po(c)."""
    ps = np.array([math.exp(-c + d * math.log(c) - math.lgamma(d + 1)) if d > 0 else math.exp(-c)
                   for d in range(dmax + 1)])
    return ps


def Hq_EGF_ER(kappa, c, dmax=60, grid=4001):
    """途径 B: ER 版率函数.

    推导 (局部弱收敛 / 配置模型一阶矩, 见 R1051 推导):
      选 k 个顶点为 A. 每个 A 顶点期望度数 c, 但只保留 A 内部边.
      e(A) 的期望 = (c/2) * k^2/n * (1+o(1));  更精确用 stub 生成函数.
      令 u = k/n. A 内边数 ~ Bin/CGF 由 Poisson 化给出:
         E[z^{e(A)}] = exp( (c n/2) * ( (u^2*(z-1))... ) )
    难点在于 e(A) 与"选定 A"的耦合. 采用两层生成函数:
      外层: 对 k 个顶点求和 (指数型, 无标号): sum_k -> 用拉格朗日反演.
    本实现采用变分形式 (等价, 数值稳定):
      H_q(u) = sup_{t>=0} { u*log(1/t) + (1-u)*log(1/(1-t)) - (c*u/2)*( ... ) }
    """
    # 变分外层: 对偶参数 t = A 顶点在子图内的"平均归一化度"传递量
    # Hq = max_s [ -u log( ... ) ] 具体形式见 R1051 §推导; 此处用直接一阶矩表示:
    # E[N_k] = C(n,k) * P(A 诱导子图是伪森林)
    # P(伪森林) ≈ exp( - (c n/2) * (u^2 - 2u^2/(c) ...) )  -- 太粗糙, 改用 stub 计数.

    # 精确一阶矩 (配置模型, 度固定 d_i, 用 Poisson 混合):
    # 用积分表示: E[N_k] = C(n,k) * E[ 1{ e(A) <= k } ]  -> 用大偏差近似
    # A 诱导子图边数: e(A) ~ Bin(m, (k/n)^2) 近 Poisson(m (k/n)^2), m = cn/2
    m = c * grid / 0.0  # placeholder
    raise NotImplementedError


def check_degate():
    pass


# 采用直接可用、可验证的 ER 率函数 (Poisson 化 + 度涨落):
def Hq_ER_direct(kappa, c, dmax=80, tgrid=2001):
    """R1051 主式 (推导见文档 §2.6 R1051):

    一阶矩率函数 (配置模型 / Poisson 度):
      H_q(kappa) = sup_{t>0} [ kappa*log(1/t) + (1-kappa)*log(1/(1-t))
                               - (c*kappa/2)*t ]   ... (*)
    推导: A 顶点贡献 kappa*log(1/t) (选中概率), 非 A 顶点 (1-kappa)*log(1/(1-t));
          A 内边与 A-外部断开: 每条 A 内 stub 的配对要落入 A 内 (概率 kappa),
          A 顶点平均度 c -> A 内 stub 总数 c*kappa*n, 需 kappa 比例 -> (c*kappa*n/2)*kappa... 
    ---- 注: (*) 是待检验的 ansatz, 由退化门 (c=d 点质量) 对照正则版校准 ----
    """
    ts = np.linspace(1e-6, 1 - 1e-6, tgrid)
    # 端点处理
    ts = np.clip(ts, 1e-9, 1 - 1e-9)
    val = (kappa * np.log(1 / ts) + (1 - kappa) * np.log(1 / (1 - ts))
           - (c * kappa / 2) * ts)
    i = int(np.argmax(val))
    return val[i], ts[i]


def main():
    print("R1051: F26 解析面 (ER 伪森林一阶矩率函数)", flush=True)
    print("step 1: 数据驱动 H_q^data (从落盘精确谱)", flush=True)
    for c in (3.0, 4.0):
        recs = load_spectra(c)
        R = data_rate(recs, "Npf")
        kq = recs[0]["kappa_q"] if recs else float("nan")
        print(f"\n c={c} kappa_q={kq:.4f} #bins={len(R)}", flush=True)
        ks = sorted(R)
        for kv in ks:
            if abs(kv - round(kv * 10) / 10) < 1e-9 or kv in (0.6, 0.7, 0.8):
                pass
        # 打印 kappa in [kq-0.15, kq+0.15]
        sel = [kv for kv in ks if abs(kv - kq) < 0.13]
        for kv in sel:
            mu, se, cnt = R[kv]
            print(f"   kappa={kv:.4f}  H_q^data={mu:.4f} ± {se:.4f}  (S={cnt})", flush=True)
    print("\nstep 2: 途径 B Poisson 权 EGF ansatz 校准 (待 R1052 完成退化门)", flush=True)


if __name__ == "__main__":
    main()
