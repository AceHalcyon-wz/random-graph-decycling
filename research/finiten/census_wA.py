# -*- coding: utf-8 -*-
"""R575 census 算子分解检验: T~ = w_A·id + w_B·(负和), 谱半径是否由乘法部 w_A 支配。

假设: T~ 的对角部 = 乘法算子 w_A(x)=P(S<=1|δ'=x)（连续谱 = range(w_A)），
负和部为紧扰动 ⟹ ρ(T~) ≈ sup_x w_A(x)。验证: 数值测 w_A(x) 的 sup 并与 ρ=0.9126 对照。
用法: python research/finiten/census_wA.py [c]
"""
import sys, json
import numpy as np
sys.path.insert(0, r"D:/Users/15272/Desktop/AI4MATH")
from decycling.paths import out as out_path
from research.finiten.delta_popdyn_lyapunov import draw_inputs, delta_step, seg_max, seg_sum

def main():
    c = float(sys.argv[1]) if len(sys.argv)>1 else 3.0
    N = 1<<17
    rng = np.random.default_rng(0)
    d = rng.uniform(-1.0,1.0,N)
    for _ in range(300):
        flat,starts,K = draw_inputs(rng,N,c); d = delta_step(d,flat,starts,K,N)
    # 收集 (δ'=dnew, S, w_A=1[S<=1]) 样本
    xs=[]; wA=[]
    for t in range(60):
        flat,starts,K = draw_inputs(rng,N,c)
        dp = np.maximum(d[flat],0.0)
        S = seg_sum(dp,K,starts,N)
        dnew = delta_step(d,flat,starts,K,N)
        xs.append(dnew); wA.append((S<=1.0).astype(float))
    xs = np.concatenate(xs); wA = np.concatenate(wA)
    # 按 δ' 分箱估计 w_A(x)=P(S<=1|δ'=x)
    order = np.argsort(xs)
    xs_s, wA_s = xs[order], wA[order]
    nb = 100
    edges = np.linspace(0,len(xs_s),nb+1).astype(int)
    sup_wA = 0.0; argmax_x = 0.0
    for b in range(nb):
        seg = wA_s[edges[b]:edges[b+1]]
        if len(seg)>0:
            m = seg.mean()
            if m > sup_wA:
                sup_wA = m; argmax_x = xs_s[(edges[b]+edges[b+1])//2]
    print(f"c={c}: sup_x w_A(x)=P(S<=1|δ'=x) ≈ {sup_wA:.4f} (at δ'≈{argmax_x:.3f})")
    print(f"  对照 census ρ(T~)=0.9126 —— 若 sup w_A ≈ 0.91 ⟹ 谱由乘法部支配")
    # 也看 w_A 的典型值
    print(f"  典型 w_A: mean={wA.mean():.4f}  (S<=1 概率)")
    res={"c":c,"sup_wA":float(sup_wA),"argmax_x":float(argmax_x),"mean_wA":float(wA.mean())}
    p=out_path("finiten","census_wA.json")
    with open(p,"w") as f: json.dump(res,f,indent=1)
    print("->",p)

if __name__=="__main__":
    main()
