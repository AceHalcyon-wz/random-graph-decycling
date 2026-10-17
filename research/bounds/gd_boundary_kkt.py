# -*- coding: utf-8 -*-
"""第二十轮 · R20-B: g_d 边界 KKT 数值认证（活跃集 + 可行方向一阶检验）.

**薄封装 (第 21 轮起)**: 认证机器已下沉核心库
`decycling.combinatorics.degcond.boundary_kkt_certify` (单一实现源),
并由 R21 升级为**解析**边界 KKT 认证 (闭式梯度 g_d_grad + 乘子符号
检验 + R20-B 数值探针 + 全局多起点三条独立路径); 候选点默认取
g_d_sup (grid/族S/FOC 一致族/精修四源 max).

## 背景（第 15 轮遗留的诚实边界, 第 21 轮已裁决）
gd_sup_robust 的两族取 max 中，c=3（α=0.87/0.8）与 c=4（α=0.79）的 sup
由族 G（结构化网格 + SLSQP）取得，而内点 KKT 族 S 不可行（kkt 值 −∞）
——最优解落在可行域边界（箱 γ+d≤π 饱和 / 尘埃容量界 2b'E_d=δ_d² 饱和
/ 下界饱和），内点 KKT 条件不适用。g_d 低估 ⟹ α_d 高估 ⟹ 下界 1−α_d
高估 = 不安全侧，故必须穷尽改进方向。
**第 21 轮裁决**: 该"边界 sup"是 SLSQP 前向差分在 r_q=0 熵墙失明的
数值伪影 —— 真 sup 在支撑集上全内点 (交换实验 + FOC 一致族), 见
`gd_foc_sup.py` 与权威文档第 9 节.

## 原方法（R20-B, 已并入核心库为路径 B）
对族 G 最优解 x* = (γ, d, b')：活跃集识别; 可行方向生成; 一阶改进
检验; SLSQP 热启动重精修。判定：最大相对一阶改进 < 1e-6 ⟹ 认证 PASS。

用法: python research/bounds/gd_boundary_kkt.py [--c 3,4,6] [--quick]
      [--full]  (--full 加全局多起点)
"""
import json
import os
import sys
import time

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, ROOT)
from decycling.paths import out as _out  # noqa: E402

from decycling.combinatorics import degcond as DG  # noqa: E402

certify = DG.boundary_kkt_certify


def main():
    quick = "--quick" in sys.argv
    full = "--full" in sys.argv
    cs = [3.0, 4.0, 6.0]
    if "--c" in sys.argv:
        i = sys.argv.index("--c")
        cs = [float(x) for x in sys.argv[i + 1].split(",")]
    cases = {3.0: [0.87, 0.8], 4.0: [0.79], 6.0: [0.68], 8.0: [0.6],
             10.0: [0.53]}
    jobs = [(c, a) for c in cs for a in cases.get(c, [])]
    print("=" * 84)
    print("g_d 边界 KKT 认证（核心库 boundary_kkt_certify: 解析乘子 + 探针）")
    print("=" * 84)
    rows = []
    for c, a in jobs:
        t0 = time.time()
        r = certify(c=c, alpha=a, n_dir=60 if quick else 400,
                    global_starts=0 if not full else 30,
                    quick_grid=False)
        rows.append(r)
        act = r.get("active", {})
        print(f"c={c} α={a}: f={r.get('f', float('nan')):.6g} "
              f"src={r.get('src')} cap_active={act.get('cap_active')} "
              f"| gain={r.get('max_gain_numeric', 0):.2e} "
              f"glob={r.get('max_gain_global', 0):.2e} "
              f"pin={r.get('checks', {}).get('pinned', {}).get('loss_bound', 0):.1e} "
              f"→ {r['verdict']} ({time.time()-t0:.0f}s)", flush=True)
        if r.get("fail_notes"):
            print(f"   fail_notes={r['fail_notes'][:3]}", flush=True)
    out = _out("firstmoment", "boundary_kkt.json")
    with open(out, "w", encoding="utf-8") as f:
        json.dump(rows, f, indent=1, ensure_ascii=False, default=float)
    ok = all(r.get("verdict") == "PASS" for r in rows)
    print(f"\n总判定: {'PASS' if ok else 'FAIL'}")
    print(f"-> {out}")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
