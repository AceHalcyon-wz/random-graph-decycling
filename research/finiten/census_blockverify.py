# -*- coding: utf-8 -*-
"""R672 census 算子的分块结构验证：T~ 是否为块上三角 [[0, B_np],[0, A_pp]]。

核心命题（本轮新结构）：
  零温形状递归 δ' = min(M, 1-N)（M=max 正子、N=非 max 正子之和）只经 **正子** 依赖输入
  （J_k = 0 于 δ_k <= 0，C1 口径），故 census 算子 T~ 在 [负区, 正区] 分块下为
  **块上三角** T~ = [[0, B_np],[0, A_pp]]，谱 σ(T~) = σ(A_pp) ∪ {0}，ρ(T~) = ρ(A_pp)。
  负区是正区的"影子"（g|neg = (1/λ)B_np g|pos），不回馈正区。

验证：(1) T[neg,neg]≈0、T[pos,neg]≈0（块上三角）；(2) ρ(A_pp)=ρ(T~)。
用法: python research/finiten/census_blockverify.py [c] [M] [N]
"""
import sys, json
import numpy as np
sys.path.insert(0, r"D:/Users/15272/Desktop/AI4MATH")
from decycling.paths import out as out_path
from research.finiten.delta_popdyn_lyapunov import draw_inputs, delta_step, seg_max, seg_sum
from research.finiten.census_j_convention import census_j

def main():
    c = float(sys.argv[1]) if len(sys.argv)>1 else 3.0
    M = int(sys.argv[2]) if len(sys.argv)>2 else 300
    N = int(sys.argv[3]) if len(sys.argv)>3 else (1<<17)
    rng = np.random.default_rng(0)
    d = rng.uniform(-1.0,1.0,N)
    for _ in range(300):
        flat,starts,K = draw_inputs(rng,N,c); d = delta_step(d,flat,starts,K,N)
    order = np.argsort(d, kind='stable')
    box_of = np.empty(N,dtype=np.int64); box_of[order]=np.arange(N)*M//N
    edges = np.linspace(0,N,M+1).astype(np.int64)
    edge_vals = np.array([d[order[min(edges[b],N-1)]] for b in range(M+1)])
    # 箱中心 = 该箱内值的均值（代表该箱的 δ 符号）
    box_center = np.empty(M)
    for b in range(M):
        lo,hi = edges[b], edges[b+1]
        box_center[b] = d[order[lo:hi]].mean()
    T = np.zeros((M,M)); cnt = np.zeros(M)
    for t in range(120):
        flat,starts,K = draw_inputs(rng,N,c)
        J = census_j(d,flat,starts,K,N,'C1')
        dnew = delta_step(d,flat,starts,K,N)
        bout = np.clip(np.searchsorted(edge_vals,dnew,side='right')-1,0,M-1)
        for i in range(N):
            bi = bout[i]; s,e = starts[i], starts[i]+K[i]
            if e>s:
                for kk in range(s,e):
                    T[bi, box_of[flat[kk]]] += J[kk]
            cnt[bi] += 1.0
    T = T / np.maximum(cnt[:,None], 1.0)

    pos = box_center > 0.0
    neg = ~pos
    npos, nneg = int(pos.sum()), int(neg.sum())
    # 块上三角检验：T[pos,neg]（正区输出←负区输入）应≈0；T[neg,neg] 应≈0
    T_pn = T[np.ix_(pos, neg)]   # pos 输出, neg 输入
    T_nn = T[np.ix_(neg, neg)]   # neg 输出, neg 输入
    T_np = T[np.ix_(neg, pos)]   # neg 输出, pos 输入 (B_np)
    A_pp = T[np.ix_(pos, pos)]   # pos 输出, pos 输入
    rho_full = max(abs(z) for z in np.linalg.eigvals(T))
    rho_App = max(abs(z) for z in np.linalg.eigvals(A_pp)) if npos>0 else float('nan')
    print(f"c={c} M={M} N={N}: npos={npos} nneg={nneg}")
    print(f"  |T[pos,neg]| max = {np.abs(T_pn).max():.3e}   (应为 ~0 = 正区不回读负区)")
    print(f"  |T[neg,neg]| max = {np.abs(T_nn).max():.3e}   (应为 ~0 = 负区不读负区)")
    print(f"  |T[neg,pos]| max = {np.abs(T_np).max():.3e}   (B_np: 负区读正区, 非零)")
    print(f"  |A_pp| max (offdiag sign check) = {A_pp.max():.3f}")
    print(f"  rho(T~)   = {rho_full:.4f}")
    print(f"  rho(A_pp) = {rho_App:.4f}")
    print(f"  rho diff  = {abs(rho_full-rho_App):.4f}")
    # A_pp 的 Z-矩阵性：对角 = p_A，非对角 <= 0
    offdiag = A_pp.copy(); np.fill_diagonal(offdiag, 0.0)
    print(f"  A_pp 非对角 max = {offdiag.max():.3e} (Z-矩阵要求 <=0)")
    print(f"  A_pp 非对角 min = {offdiag.min():.3e}")
    print(f"  A_pp 对角 (p_A) range = [{np.diag(A_pp).min():.3f}, {np.diag(A_pp).max():.3f}]")
    res = {"c":c,"M":M,"N":N,"npos":npos,"nneg":nneg,
           "rho_full":rho_full,"rho_App":rho_App,
           "max_T_pn":float(np.abs(T_pn).max()),"max_T_nn":float(np.abs(T_nn).max()),
           "max_T_np":float(np.abs(T_np).max()),
           "A_pp_offdiag_max":float(offdiag.max()),
           "pA_range":[float(np.diag(A_pp).min()),float(np.diag(A_pp).max())]}
    p = out_path("finiten","census_blockverify.json")
    with open(p,"w") as f: json.dump(res,f,indent=1)
    print("->",p)

if __name__ == "__main__":
    main()
