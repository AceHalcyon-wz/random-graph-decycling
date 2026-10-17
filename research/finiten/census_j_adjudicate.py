# -*- coding: utf-8 -*-
"""R781：census J 权重的**精确参考裁决**（K ≤ 4 穷举）

背景（R780）：同一值域网格口径下，两条实现给出不同的 census 谱——
  (a) 本项目的 `census_j(..., 'C1')`（`census_value_grid.py` 用）→ ρ = 0.9973
  (b) 我们显式写的 J_k = 1[k=argmax] − 1[S>1]（`census_vgrid_branch.py` 用）→ ρ = 0.4334
本脚本用**可穷举的小规模**（少数取值、K ≤ 4、单父节点）逐槽比较两实现的 J 值，
定位分歧的具体来源（tie 约定 / 1[S>1] 定义 / 槽作用域）。

用法: python research/finiten/census_j_adjudicate.py
落盘: decycling_results/finiten/census_j_adjudicate.json
"""
import sys, itertools, json
import numpy as np
sys.path.insert(0, r"D:/Users/15272/Desktop/AI4MATH")
from decycling.paths import out as out_path
from research.finiten.census_j_convention import census_j

VALUES = np.array([0.0, 0.1, 0.25, 0.4, 0.5, 0.05, 0.3, 0.45])
NPOP = len(VALUES)


def my_J(vals):
    """显式口径：J_k = 1[k = 第一个 argmax] − 1[S > 1]，S = Σ max(v,0)"""
    dp = np.maximum(np.asarray(vals, float), 0.0)
    k = len(dp)
    J = np.zeros(k)
    if k == 0:
        return J
    am = int(np.argmax(dp))
    S = dp.sum()
    J[am] += 1.0
    if S > 1.0:
        J -= 1.0
    return J


def build(tuples):
    """tuples: list of list-of-population-indices → (flat, starts, K, N)"""
    flat = []
    K = []
    for t in tuples:
        flat.extend(t); K.append(len(t))
    flat = np.array(flat, dtype=np.int64)
    K = np.array(K, dtype=np.int64)
    starts = np.zeros(len(K), dtype=np.int64)
    np.cumsum(K[:-1], out=starts[1:])
    return flat, starts, K, len(K)


def main():
    d = VALUES.copy()
    tuples = []
    for k in range(1, 5):
        for t in itertools.product(range(NPOP), repeat=k):
            tuples.append(list(t))
    flat, starts, K, N = build(tuples)
    Jproj = census_j(d, flat, starts, K, N, 'C1')
    mism = []
    for i, t in enumerate(tuples):
        s, e = starts[i], starts[i] + K[i]
        jp = Jproj[s:e]
        jm = my_J(VALUES[t])
        if not np.allclose(jp, jm, atol=1e-12):
            mism.append(dict(tuple=[round(float(VALUES[x]), 3) for x in t],
                             proj=[round(float(x), 3) for x in jp],
                             mine=[round(float(x), 3) for x in jm]))
    out = dict(n_tuples=len(tuples), n_mismatch=len(mism),
               examples=mism[:12],
               npop=NPOP, values=[round(float(v), 3) for v in VALUES])
    print(json.dumps(out, ensure_ascii=False)[:1500], flush=True)
    # 按 K 统计
    byk = {}
    for i, t in enumerate(tuples):
        k = len(t)
        s, e = starts[i], starts[i] + K[i]
        ok = np.allclose(Jproj[s:e], my_J(VALUES[t]), atol=1e-12)
        byk.setdefault(k, [0, 0])[0 if ok else 1] += 1
    out['by_k'] = byk
    print('by_k (agree, mismatch):', byk)
    p = out_path('finiten', 'census_j_adjudicate.json')
    with open(p, 'w') as f:
        json.dump(out, f, ensure_ascii=False, indent=1)
    print('saved', p)


if __name__ == '__main__':
    main()
