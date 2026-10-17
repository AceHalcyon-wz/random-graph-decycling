# -*- coding: utf-8 -*-
"""R559 census 算子 T~ 与 T~^2 的谱/本征函数对照（检验 T~^2 正性）。

假设：T~ 符号不定（两分支 A=选择+恒等 / B=纯负和），T~^2 的 B->B 路径给正和，
若 T~^2 为正算子（PF），则 rho(T~)=sqrt(rho(T~^2)) 且 T~^2 本征函数符号定。
用法: python research/finiten/census_t2.py [c...]
"""
import sys, json
import numpy as np
sys.path.insert(0, r"D:/Users/15272/Desktop/AI4MATH")
from decycling.paths import out as out_path
from research.finiten.delta_popdyn_lyapunov import draw_inputs, delta_step, seg_max, seg_sum
from research.finiten.census_j_convention import census_j

def census_apply(d, g, box_of, M, edge_vals, rng, c, conv='C1', N=1<<16):
    flat, starts, K = draw_inputs(rng, N, c)
    J = census_j(d, flat, starts, K, N, conv)
    gchild = g[box_of[flat]]
    sumJ = np.where(K==0,0.0,seg_sum(gchild*J,K,starts,N))
    dnew = delta_step(d, flat, starts, K, N)
    bout = np.clip(np.searchsorted(edge_vals, dnew, side='right')-1, 0, M-1)
    acc=np.zeros(M); cnt=np.zeros(M)
    np.add.at(acc,bout,sumJ); np.add.at(cnt,bout,1.0)
    g2 = acc/np.maximum(cnt,1.0)
    nrm=np.linalg.norm(g2)
    return (g2/nrm if nrm>0 else g2), nrm

def run(c, sq=False, N=1<<16, M=400, iters=200, burn=150, seed=0):
    rng = np.random.default_rng(seed)
    d = rng.uniform(-1.0,1.0,N)
    for _ in range(burn):
        flat,starts,K = draw_inputs(rng,N,c); d = delta_step(d,flat,starts,K,N)
    order = np.argsort(d, kind='stable')
    box_of = np.empty(N,dtype=np.int64); box_of[order]=np.arange(N)*M//N
    edges = np.linspace(0,N,M+1).astype(np.int64)
    edge_vals = np.array([d[order[min(edges[b],N-1)]] for b in range(M+1)])
    g = rng.normal(0,1,M); g/=np.linalg.norm(g)
    logs=[]
    for t in range(iters):
        if sq:
            g,n1 = census_apply(d,g,box_of,M,edge_vals,rng,c); logs.append(np.log(max(n1,1e-300)))
            g,n2 = census_apply(d,g,box_of,M,edge_vals,rng,c); logs.append(np.log(max(n2,1e-300)))
        else:
            g,n1 = census_apply(d,g,box_of,M,edge_vals,rng,c); logs.append(np.log(max(n1,1e-300)))
    lam = np.mean(logs[-100:])
    box_mid = np.array([0.5*(edge_vals[b]+edge_vals[b+1]) for b in range(M)])
    return box_mid, g, np.exp(lam)

for c in (1.5,2.0,3.0,4.0):
    mid,g,rho = run(c, sq=False)
    mid2,g2,rho2 = run(c, sq=True)
    # sign-definiteness: fraction of mass same sign as median
    sgn = np.sign(np.median(g2))
    frac = np.mean(g2*sgn > 0) if sgn!=0 else 0.0
    print(f"c={c}: rho(T~)={rho:.4f}  rho(T~^2)^(1/2)={np.sqrt(rho2):.4f}  "
          f"sqrt(rho(T~)^2)={rho:.4f}  T~^2 eigfunc sign-definite frac={frac:.3f}")
