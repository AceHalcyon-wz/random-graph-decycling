# -*- coding: utf-8 -*-
"""R719 平稳分布 μ 的密度正性核验：f 在 (0, θ_max) 是否全正、有无空隙。

minorization（密度正性）的第一半支数值检验：递归 δ'=min(M,1-N) 的平稳分布 μ
在正区 (0, ceiling) 是否有正密度（无原子、无空隙）。若无空隙 ⟹ 卷积抹平+拷贝传播
的 minorization 论证可行 ⟹ sup_ess p_A<1 自动、区间认证前置闭合。
用法: python research/finiten/census_density.py [c] [N]
"""
import sys, json
import numpy as np
sys.path.insert(0, r"D:/Users/15272/Desktop/AI4MATH")
from decycling.paths import out as out_path
from research.finiten.delta_popdyn_lyapunov import draw_inputs, delta_step

def main():
    c = float(sys.argv[1]) if len(sys.argv)>1 else 3.0
    N = int(sys.argv[2]) if len(sys.argv)>2 else (1<<17)
    rng = np.random.default_rng(0)
    d = rng.uniform(-1.0,1.0,N)
    for _ in range(2000):
        flat,starts,K = draw_inputs(rng,N,c); d = delta_step(d,flat,starts,K,N)
    d = np.clip(d, -5.0, 0.5)   # clip 到天花板，消浮点上溢
    # 正区 (0, 0.5] 的直方图，查空隙
    pos = d[d > 0.0]
    npos = len(pos)
    ceiling = pos.max()
    # 50 箱
    B = 50
    hist, edges = np.histogram(pos, bins=B, range=(0.0, ceiling))
    zeros = int((hist == 0).sum())
    min_frac = float(hist.min()) / npos if npos > 0 else 0.0
    # 负区占比
    frac_neg = float((d <= 0.0).mean())
    print(f"c={c} N={N}: npos={npos} ceiling={ceiling:.4f} frac_neg={frac_neg:.3f}")
    print(f"  hist({B} bins): 零箱数={zeros}/{B}, 最小箱占比={min_frac:.2e}")
    print(f"  判定: {'有空隙' if zeros>0 else '连续(无空隙)'}")
    res = {"c":c,"N":N,"ceiling":float(ceiling),"frac_neg":frac_neg,
           "zero_bins":zeros,"nbins":B,"min_bin_frac":min_frac}
    p = out_path("finiten","census_density.json")
    with open(p,"w") as f: json.dump(res,f,indent=1)
    print("->",p)

if __name__ == "__main__":
    main()
