# -*- coding: utf-8 -*-
"""R617: census 算子 T~ 的块分解谱 + 本征函数变号结构（oscillatory 检验）。

目标（两个决定性实验）:
  1. 块分解: T~ = TA - TBabs，TA=分支A(argmax 选择, J>0), TBabs=分支B(非max正子计数, |J|)。
     分别算 rho(TA), rho(TBabs), rho(TA-TBabs)=rho(T~), rho(TA+TBabs)=rho(T~_abs)，
     理解"符号翻转"如何把谱从 rho(T~_abs) 压到 rho(T~)。
  2. 本征函数变号结构: T~ 前若干本征向量的变号数(相邻异号计数)，检验是否满足
     Gantmacher–Krein oscillatory 排序（第 k 本征值模递减 <=> 变号数递增）。
     若顶本征向量定号 => Collatz–Wielandt 定号界可直接给 rho<1（R555 的"全负+窄正带"
     或系幂迭代混入次分量的伪象）；若顶本征向量变号=>顶值非定号, GK 排序反常规, 需深挖。

用法: python research/finiten/census_blockdecomp.py [c] [M] [N] [iters]
"""
import sys, json
import numpy as np
sys.path.insert(0, r"D:/Users/15272/Desktop/AI4MATH")
from decycling.paths import out as out_path
from research.finiten.delta_popdyn_lyapunov import draw_inputs, delta_step
from research.finiten.census_j_convention import census_j


def build_blocks(rng, c, M, N, iters):
    d = rng.uniform(-1.0, 1.0, N)
    for _ in range(300):
        flat, starts, K = draw_inputs(rng, N, c)
        d = delta_step(d, flat, starts, K, N)
    order = np.argsort(d, kind='stable')
    box_of = np.empty(N, dtype=np.int64)
    box_of[order] = np.arange(N) * M // N
    edges = np.linspace(0, N, M + 1).astype(np.int64)
    edge_vals = np.array([d[order[min(edges[b], N - 1)]] for b in range(M + 1)])

    TA = np.zeros((M, M))     # 分支 A: J_k > 0（argmax 选择）
    TBneg = np.zeros((M, M))  # 分支 B: J_k < 0（非 max 正子, 负和）
    cnt = np.zeros(M)
    for _ in range(iters):
        flat, starts, K = draw_inputs(rng, N, c)
        J = census_j(d, flat, starts, K, N, 'C1')
        dnew = delta_step(d, flat, starts, K, N)
        bout = np.clip(np.searchsorted(edge_vals, dnew, side='right') - 1, 0, M - 1)
        bout_rep = np.repeat(bout, K)
        boxchild = box_of[flat]
        pos = J > 0
        neg = J < 0
        np.add.at(TA, (bout_rep[pos], boxchild[pos]), J[pos])
        np.add.at(TBneg, (bout_rep[neg], boxchild[neg]), J[neg])
        np.add.at(cnt, bout, 1.0)
    TA = TA / np.maximum(cnt[:, None], 1.0)
    TBneg = TBneg / np.maximum(cnt[:, None], 1.0)
    return TA, TBneg, edge_vals


def sign_changes(v):
    """相邻条目变号计数（跳过零条目）。"""
    s = 0
    prev = None
    for x in v:
        if abs(x) < 1e-12:
            continue
        cur = 1 if x > 0 else -1
        if prev is not None and cur != prev:
            s += 1
        prev = cur
    return s


def main():
    c = float(sys.argv[1]) if len(sys.argv) > 1 else 3.0
    M = int(sys.argv[2]) if len(sys.argv) > 2 else 300
    N = int(sys.argv[3]) if len(sys.argv) > 3 else (1 << 16)
    iters = int(sys.argv[4]) if len(sys.argv) > 4 else 120

    rng = np.random.default_rng(0)
    print(f"building blocks c={c} M={M} N={N} iters={iters} ...")
    TA, TBneg, edge_vals = build_blocks(rng, c, M, N, iters)
    TBabs = -TBneg                    # 非负核（|J|）
    T = TA - TBabs                    # T~ = TA + TBneg
    Tabs = TA + TBabs                 # T~_abs

    def rho(A):
        ev = np.linalg.eigvals(A)
        return max(abs(z) for z in ev)

    rho_TA = rho(TA)
    rho_TB = rho(TBabs)
    rho_T = rho(T)
    rho_Tabs = rho(Tabs)
    print(f"\n=== 块分解谱 ===")
    print(f"rho(TA 分支A选择核)  = {rho_TA:.4f}")
    print(f"rho(TBabs 分支B绝对核)= {rho_TB:.4f}")
    print(f"rho(T~ = TA - TBabs)  = {rho_T:.4f}")
    print(f"rho(T~_abs = TA+TBabs)= {rho_Tabs:.4f}")
    print(f"符号翻转增益 = {rho_Tabs - rho_T:.4f}")

    # 完整本征分解
    evals, evecs = np.linalg.eig(T)
    idx = np.argsort(-np.abs(evals))
    evals_s = evals[idx]
    evecs_s = evecs[:, idx]
    print(f"\n=== T~ 前 8 本征值 ===")
    for k in range(min(8, M)):
        z = evals_s[k]
        print(f"  λ{k+1} = {z.real:+.4f}{z.imag:+.4f}i  |λ|={abs(z):.4f}")

    print(f"\n=== T~ 前 5 本征向量变号结构 ===")
    info = []
    for k in range(min(5, M)):
        v = np.real(evecs_s[:, k])
        sc = sign_changes(v)
        frac_pos = float((v > 1e-12).mean())
        frac_neg = float((v < -1e-12).mean())
        # 本征向量加权平均 δ（物理位置）
        mid = 0.5 * (edge_vals[:-1] + edge_vals[1:])
        wavg = float(np.sum(np.abs(v) * mid) / max(np.sum(np.abs(v)), 1e-300))
        print(f"  v{k+1}: 变号数={sc:2d} 正占比={frac_pos:.3f} 负占比={frac_neg:.3f} |v|加权δ={wavg:.3f}")
        info.append({"k": k + 1, "lambda": complex(evals_s[k]).real,
                     "sign_changes": sc, "frac_pos": frac_pos, "frac_neg": frac_neg,
                     "wavg_delta": wavg})

    # 定号判定
    v0 = np.real(evecs_s[:, 0])
    is_definite = (v0 >= -1e-10).all() or (v0 <= 1e-10).all()
    print(f"\n顶本征向量定号? {is_definite}  (变号数={sign_changes(v0)})")

    res = {"c": c, "M": M, "N": N, "iters": iters,
           "rho_TA": rho_TA, "rho_TBabs": rho_TB, "rho_T": rho_T, "rho_Tabs": rho_Tabs,
           "cancel_gain": rho_Tabs - rho_T,
           "top_evals": [complex(evals_s[k]).real for k in range(min(8, M))],
           "eigfunc_info": info,
           "top_definite": is_definite}
    p = out_path("finiten", "census_blockdecomp.json")
    with open(p, "w", encoding="utf-8") as f:
        json.dump(res, f, indent=1)
    print("->", p)


if __name__ == "__main__":
    main()
