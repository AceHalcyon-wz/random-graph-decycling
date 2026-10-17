# -*- coding: utf-8 -*-
"""R579 census 重构阈值 c*：C1 谱半径 ρ(T~) 穿越 1 的精确定位。

R578 已确认 ρ(T~)=0.9126<1 于 c=3 且全部标准范数（sup/L1/L2/abs）>1。本脚本扫描
大 c 的 ρ(C1) 曲线，定位零温形状 census 的**重构阈值 c***（ρ=1 处，RS→1RSB 失稳边界）。
权威文档（§5）此前只记录"C1 全程亚临界至 c≈4"，大 c 穿越点未钉。与有限 β 的
β_l<β* 失稳（c=8: β_l∈(6,13]<β*=16.5、c=10: β_l<β*）对照。
用法: python research/finiten/census_threshold.py [M] [N] [iters] [seeds]
"""
import sys, json
import numpy as np
sys.path.insert(0, r"D:\Users\15272\Desktop\AI4MATH")
from decycling.paths import out as out_path
from research.finiten.census_absrho import build_matrix


def main():
    M = int(sys.argv[1]) if len(sys.argv) > 1 else 300
    N = int(sys.argv[2]) if len(sys.argv) > 2 else (1 << 16)
    iters = int(sys.argv[3]) if len(sys.argv) > 3 else 120
    nseed = int(sys.argv[4]) if len(sys.argv) > 4 else 3
    cs = [5.0, 6.0, 6.5, 7.0, 7.1, 7.2, 7.3, 7.4, 7.5, 8.0]
    res = {}
    for c in cs:
        vals = []
        for s in range(nseed):
            rng = np.random.default_rng(s)
            T = build_matrix(rng, c, M, N, iters, absflag=False)
            rho = max(abs(z) for z in np.linalg.eigvals(T))
            vals.append(rho)
        res[str(c)] = {"mean": float(np.mean(vals)), "vals": [float(v) for v in vals]}
        print(f"c={c}: rho = {np.mean(vals):.4f}  (seeds {[f'{v:.4f}' for v in vals]})")
    p = out_path("finiten", "census_threshold.json")
    with open(p, "w", encoding="utf-8") as f:
        json.dump(res, f, indent=1)
    print("->", p)


if __name__ == "__main__":
    main()
