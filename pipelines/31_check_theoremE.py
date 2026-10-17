# -*- coding: utf-8 -*-
"""阶段 2b · 定理 E（伪森林松弛的渐近等价性）的数值验证。

薄封装: 实现在核心库 `decycling.theoremE`（自 research/bounds/firstmoment_pseudoforest_egf.py
下沉，逐位一致见 logs/merge_verify_theoremE_20260831.json）。

验证内容（全部为**精确**递推，无采样）:
  V1  k ≤ 5 全体边子集的暴力枚举 ↔ 伪森林 EGF 递推（机器精度）
  V2  s_pseudo(n) - s_forest(n) 是否按 O(ln k / n) 衰减到 0
  V3  两者是否同趋于 g(α)（从下方）
  V4  s_pseudo ≥ s_forest 处处成立

默认 nmax=2000（约 1 秒）以适配快速复现档；`--full` 时由 run_all 传 nmax=16000。

用法: python pipelines/verify_pseudoforest.py [nmax=2000] [nmin=0] [cs=...] [das=...]
"""
# --- 项目根路径引导 (本脚本位于 pipelines/, 需把项目根加入 sys.path) ---
import os as _os
import sys as _sys

_sys.path.insert(0, _os.path.dirname(_os.path.dirname(_os.path.abspath(__file__))))

import json as _json                                            # noqa: E402

from decycling import paths as _paths                           # noqa: E402
from decycling import theoremE as _te                           # noqa: E402


def main():
    args = dict(a.split("=") for a in _sys.argv[1:] if "=" in a)
    nmax = int(float(args.get("nmax", 2000)))
    nmin = int(float(args.get("nmin", 0)))
    cs = tuple(float(x) for x in args.get("cs", "1.5,2,3,4,8").split(","))
    das = tuple(float(x) for x in args.get("das", "0,-0.01,0.01").split(","))
    ns = tuple(n for n in (500, 1000, 2000, 4000, 8000, 16000)
               if nmin <= n <= nmax)

    v1, rows, summary, checks = _te.run(cs=cs, ns=ns, das=das)
    out = _paths.out("firstmoment", "pseudoforest_first_moment.json")
    with open(out, "w", encoding="utf-8") as fh:
        _json.dump(dict(v1_ok=bool(v1), summary=summary, checks=checks,
                        rows=rows), fh, ensure_ascii=False, indent=1)
    print(f"\nsaved: {out}")
    return 0 if v1 and all(checks.values()) else 1


if __name__ == "__main__":
    _sys.exit(main())
