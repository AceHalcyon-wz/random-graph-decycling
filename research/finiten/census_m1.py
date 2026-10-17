# -*- coding: utf-8 -*-
"""R715 正算子 M_1 = (1-p_A)^{-1} N_pos 的谱结构。

核心命题：λ=1 是 A_pp = D_pos - N_pos 的本征值 ⟺ -1 ∈ σ(M_1)，M_1 := (1-D_pos)^{-1} N_pos >= 0。
ρ(A_pp)<1 ⟺ sup p_A<1 且 -1 ∉ σ(M_1)。本脚本测：
  (1) ρ(M_1)（Perron 根）；(2) M_1 的最小实本征值（是否逼近 -1）；
  (3) M_1 的谱是否"谱负侧有界"（远离 -1）；(4) M_1 的 primitivity（某次幂是否严格正）。
用法: python research/finiten/census_m1.py [c] [M] [N]
"""
import sys, json
import numpy as np
sys.path.insert(0, r"D:/Users/15272/Desktop/AI4MATH")
from decycling.paths import out as out_path
from research.finiten.delta_popdyn_lyapunov import draw_inputs, delta_step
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
    box_center = np.empty(M)
    for b in range(M):
        lo,hi = edges[b], edges[b+1]; box_center[b] = d[order[lo:hi]].mean()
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
    A = T[np.ix_(pos,pos)]
    D = np.diag(A).copy()
    Np = D - A                      # N_pos >= 0 (off-diag), diag = D - D = 0
    np.fill_diagonal(Np, 0.0)       # 保证 N_pos 非对角
    # M_1 = diag(1/(1-p_A)) N_pos
    inv = 1.0 / np.maximum(1.0 - D, 1e-6)
    M1 = Np * inv[:, None]
    ev = np.linalg.eigvals(M1)
    ev_real = ev.real
    rho_M1 = max(abs(z) for z in ev)
    lam_min = ev_real.min()
    lam_max = ev_real.max()
    # 谱负侧离 -1 的距离
    dist_to_minus1 = min(abs(z - (-1.0)) for z in ev)
    # primitivity: 逐次幂的最小条目（符号，看是否严格正）
    P = M1.copy(); P = P / (np.abs(P).max()+1e-12)
    min_entry = [float(P.min())]
    for _ in range(3):
        P = P @ P
        min_entry.append(float(P.min()))
    print(f"c={c} M={M} N={N}: npos={int(pos.sum())}")
    print(f"  rho(M1)          = {rho_M1:.4f}")
    print(f"  max real eig(M1) = {lam_max:.4f}")
    print(f"  min real eig(M1) = {lam_min:.4f}")
    print(f"  dist(spec(M1), -1)= {dist_to_minus1:.4f}   (若 >0 则 -1 ∉ σ(M1))")
    print(f"  M1^k min entry   = {['%.2e'%v for v in min_entry]}  (primitivity 探针)")
    print(f"  sup p_A          = {D.max():.4f}")
    res = {"c":c,"M":M,"N":N,"npos":int(pos.sum()),"rho_M1":float(rho_M1),
           "lam_max":float(lam_max),"lam_min":float(lam_min),
           "dist_to_minus1":float(dist_to_minus1),"min_entries":min_entry,
           "sup_pA":float(D.max())}
    p = out_path("finiten","census_m1.json")
    with open(p,"w") as f: json.dump(res,f,indent=1)
    print("->",p)

if __name__ == "__main__":
    main()
