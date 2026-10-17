# -*- coding: utf-8 -*-
"""R812: ER 大 c 能量型 1RSB（SP(y) y-扫描）——θ_1RSB(c) 是否 = θ_RS(c).

背景：大 c（c ≥ 6）有限 β 双副本判据 β_l < β*（R20）⟹ RS 支在熵危机前失稳，
θ_RS(c) 的"危机值"口径是否为真值未决（障碍② OPEN）。若 1RSB 的基态能量
= θ_RS（能量对 RSB 不敏感），E′-型下界的失效只关乎测度而非能量；若不同，
θ_RS(c≥6) 整表作废、须换 θ_1RSB。

协议：能量型 SP(y)（cavity.popdyn 同式重加权 e^{yγ'}，np_mul=16 抗退化），
y 网格 0.25→16，跟踪 (f, g, σ, ESS/N)；物理判据：σ(y) ≥ 0 支上 f(y) 的
平台/σ=0 穿越值 = θ_1RSB 候选。**非严格**（空腔口径，仅作机制判据）。

用法: python research/statphys/er_1rsb_energy.py --c 6 [--ys 0.5,1,2,4,8,16]
落盘: decycling_results/cavity/er_1rsb_energy_c{c}.json
"""
import argparse
import json
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))

from decycling.paths import out as _out  # noqa: E402
from research.statphys.onersb_spy import sp_y  # noqa: E402


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--c", type=float, required=True)
    ap.add_argument("--ys", default="0.5,1,2,4,8,16")
    ap.add_argument("--N", type=int, default=32768)
    ap.add_argument("--np_mul", type=int, default=16)
    args = ap.parse_args()
    c = args.c
    ys = [float(x) for x in args.ys.split(",")]
    rows = []
    init = None
    for y in ys:
        r = sp_y(("er", c), y, N=args.N, np_mul=args.np_mul, relax=400,
                 meas=80, seed=1, init=init)
        init = None  # 每个 y 独立热启动（避免 y 间偏置传染）
        rows.append({k: (float(v) if hasattr(v, "__float__") else v)
                     for k, v in r.items()
                     if not isinstance(v, (list, dict, np.ndarray))})
        print(f"c={c} y={y:5.2f}: f={r['f']:+.5f} g={r['g']:+.5f} "
              f"σ={r['sigma']:+.5f} ESS/N={float(r.get('ess_mean', 0))/args.N:.3f}",
              flush=True)
    out = {"c": c, "N": args.N, "np_mul": args.np_mul, "rows": rows,
           "theta_rs": {6: 0.33452, 8: 0.41882, 10: 0.48370}.get(c)}
    p = _out("cavity", f"er_1rsb_energy_c{c}.json")
    Path(p).write_text(json.dumps(out, indent=1, ensure_ascii=False,
                                  default=float), encoding="utf-8")
    print("->", p)


if __name__ == "__main__":
    main()
