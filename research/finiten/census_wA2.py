# -*- coding: utf-8 -*-
"""R575b census 谱的乘法部支配检验（限制连续部 δ'<0.5）。

验证 ρ(T~)=0.9126 是否 ≈ sup_cont_wA(x)=P(S<=1|δ'=x)。若成立，
则 census ρ<1 猜想归约为"连续部上 sup P(S<=1|δ'=x) < 1"这一干净概率陈述。
"""
import sys, json
import numpy as np
sys.path.insert(0, r"D:/Users/15272/Desktop/AI4MATH")
from decycling.paths import out as out_path
from research.finiten.delta_popdyn_lyapunov import draw_inputs, delta_step, seg_max, seg_sum

def wA_profile(c, N=1<<17, nbins=200):
    rng = np.random.default_rng(0)
    d = rng.uniform(-1.0,1.0,N)
    for _ in range(300):
        flat,starts,K = draw_inputs(rng,N,c); d = delta_step(d,flat,starts,K,N)
    xs=[]; wA=[]
    for t in range(80):
        flat,starts,K = draw_inputs(rng,N,c)
        dp = np.maximum(d[flat],0.0)
        S = seg_sum(dp,K,starts,N)
        dnew = delta_step(d,flat,starts,K,N)
        xs.append(dnew); wA.append((S<=1.0).astype(float))
    xs=np.concatenate(xs); wA=np.concatenate(wA)
    # 连续部 = δ' < 0.5 - tol（排除帽原子）
    tol = 1e-6
    cont = xs < 0.5 - tol
    xs_c, wA_c = xs[cont], wA[cont]
    # 分箱 sup
    order = np.argsort(xs_c)
    xs_s, wA_s = xs_c[order], wA_c[order]
    n = len(xs_s)
    edges = np.linspace(0,n,nbins+1).astype(int)
    sup=0.0; argx=0.0; prof=[]
    for b in range(nbins):
        seg = wA_s[edges[b]:edges[b+1]]
        if len(seg)>3:
            m = seg.mean()
            prof.append((float(xs_s[(edges[b]+edges[b+1])//2]), float(m)))
            if m>sup: sup=m; argx=xs_s[(edges[b]+edges[b+1])//2]
    return sup, argx, prof, float(np.mean(cont)), float(np.mean(wA))

for c in (1.5,2.0,3.0,4.0):
    sup, argx, prof, frac_cont, mean_wA = wA_profile(c)
    print(f"c={c}: cont_frac={frac_cont:.3f}  均值w_A={mean_wA:.4f}  "
          f"sup_cont_wA={sup:.4f} @ δ'={argx:.3f}   [对照 census ρ: "
          f"{ {1.5:0.992,2.0:0.999,3.0:0.94,4.0:0.98}[c] }]")
