# -*- coding: utf-8 -*-
"""R807: 正则图诱导伪森林的二阶矩探针 + 塌缩引理 R807-A 的数值检验.

判据（P1a(M2) 归约链的最后一步，见 R806-A）：
  (1) 伪森林 X_pf 在临界 k* = α₁n 附近 E[X²]/E[X]² 是否 O(1)（自平均）；
  (2) 塌缩引理：ratio_pf ≈ ratio_forest（同图同 k 直接对照）——
      R807-A 预言两率函数相同（单环分量 fugacity 在鞍点只贡献 O(1)）。

伪森林判据 = 逐分量 e_i ≤ v_i（D-39：逐分量记账，非全局）。

用法: python research/finiten/regular_secondmoment_pf.py [n1,n2] [seeds] [d]
"""
import json
import sys
from itertools import combinations
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))

from decycling.paths import out as _out  # noqa: E402
from decycling import graphs as GR  # noqa: E402


def subset_counts(n, u, v, k):
    """组合枚举 |S|=k 子集，返回 (X_forest, X_pforest)（同批子集计数）."""
    adj = [[] for _ in range(n)]
    for a, b in zip(u.tolist(), v.tolist()):
        adj[a].append(b)
        adj[b].append(a)
    cf = 0
    cp = 0
    for S in combinations(range(n), k):
        inset = bytearray(n)
        for s in S:
            inset[s] = 1
        # 逐分量 DFS：comp_e = 内部有向邻接数/2（精确）
        seen = bytearray(n)
        is_forest = True
        is_pf = True
        for s in S:
            if seen[s]:
                continue
            comp_v = 0
            cnt = 0
            stack = [s]
            seen[s] = 1
            while stack:
                x = stack.pop()
                comp_v += 1
                for b in adj[x]:
                    if not inset[b]:
                        continue
                    cnt += 1
                    if not seen[b]:
                        seen[b] = 1
                        stack.append(b)
            comp_e = cnt // 2
            if comp_e != comp_v - 1:
                is_forest = False
            if comp_e > comp_v:
                is_pf = False
        if is_forest:
            cf += 1
        if is_pf:
            cp += 1
    return cf, cp


def main():
    ns = [int(x) for x in (sys.argv[1].split(',') if len(sys.argv) > 1
                           else [20, 22, 24])]
    seeds = int(sys.argv[2]) if len(sys.argv) > 2 else 6
    d = int(sys.argv[3]) if len(sys.argv) > 3 else 4
    b = {3: 0.24999, 4: 0.33333, 5: 0.37844}.get(d, 0.33333)
    kstar_frac = 1.0 - b
    out = {"d": d, "kstar_frac": kstar_frac, "rows": []}
    print(f"d={d} k*/n={kstar_frac:.4f}")
    for n in ns:
        k0 = int(round(kstar_frac * n))
        for k in (k0, k0 - 1, k0 + 1):
            fs, ps = [], []
            for sd in range(seeds):
                rng = np.random.default_rng(9100 + 100 * n + sd)
                u, v = GR.sample_regular_edges(n, d, rng)
                xf, xp = subset_counts(n, u, v, k)
                fs.append(xf)
                ps.append(xp)
            fs = np.array(fs, float)
            ps = np.array(ps, float)
            rf = float((fs ** 2).mean() / fs.mean() ** 2) if fs.mean() > 0 \
                else float('nan')
            rp = float((ps ** 2).mean() / ps.mean() ** 2) if ps.mean() > 0 \
                else float('nan')
            out["rows"].append(dict(n=n, k=k, kf=k / n,
                                    Xf_mean=float(fs.mean()),
                                    Xp_mean=float(ps.mean()),
                                    ratio_f=rf, ratio_pf=rp,
                                    seeds=seeds))
            print(f"  n={n} k={k} ({k/n:.3f}): E[Xf]={fs.mean():.3g} "
                  f"ratio_f={rf:.3f} | E[Xp]={ps.mean():.3g} "
                  f"ratio_pf={rp:.3f}", flush=True)
    p = _out("finiten", "regular_secondmoment_pf.json")
    Path(p).write_text(json.dumps(out, indent=1, ensure_ascii=False,
                                  default=float), encoding="utf-8")
    print("->", p)


if __name__ == "__main__":
    main()
