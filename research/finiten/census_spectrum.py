# -*- coding: utf-8 -*-
"""R574 census 算子 T~ 的完整谱（离散化 M×M 矩阵对角化）。

构建 census 算子的显式离散化矩阵（Monte Carlo 估计 E[ΣJ_k 1[δ_k∈box_j] | δ'∈box_i]），
对角化得完整谱——检验顶本征值是否孤立、次本征值与谱隙结构、本征函数形态。
用法: python research/finiten/census_spectrum.py [c] [M] [N]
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
    # 矩阵估计: T[i,j] = E[Σ_k J_k 1[δ_k∈box_j] | δ'∈box_i]
    # 用多次采样: 对每个输入样本, 贡献 T[bout, box_of[flat]] += J
    T = np.zeros((M,M))
    cnt = np.zeros(M)
    for t in range(120):
        flat,starts,K = draw_inputs(rng,N,c)
        J = census_j(d,flat,starts,K,N,'C1')
        dnew = delta_step(d,flat,starts,K,N)
        bout = np.clip(np.searchsorted(edge_vals,dnew,side='right')-1,0,M-1)
        # 累计: T[bout_i, box_of[flat_k]] += J_k
        for i in range(N):
            bi = bout[i]
            s,e = starts[i], starts[i]+K[i]
            if e>s:
                for kk in range(s,e):
                    T[bi, box_of[flat[kk]]] += J[kk]
            cnt[bi] += 1.0
    T = T / np.maximum(cnt[:,None], 1.0)
    evals = np.linalg.eigvals(T)
    evals = sorted(evals, key=lambda z: abs(z), reverse=True)
    print(f"c={c} M={M} N={N}:")
    print(f"  top |eig|: {[f'{abs(z):.4f}' for z in evals[:6]]}")
    print(f"  top eig (signed): {[f'{z:.4f}' for z in evals[:6]]}")
    # 谱半径 = max|eig|
    rho = max(abs(z) for z in evals)
    print(f"  rho(T~) = {rho:.4f}")
    # 谱隙
    print(f"  gap to 2nd = {rho - abs(evals[1]):.4f}")
    res = {"c":c,"M":M,"N":N,"rho":float(rho),
           "top_evals":[complex(z).real for z in evals[:6]]}
    p = out_path("finiten","census_spectrum.json")
    with open(p,"w") as f: json.dump(res,f,indent=1)
    print("->",p)

if __name__ == "__main__":
    main()
