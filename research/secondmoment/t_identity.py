# -*- coding: utf-8 -*-
"""第 11 轮 R11-D · 精确恒等式 Sum_{s in S'} (d_C(s)-1) = r_C + t + e(S')
的数值测量：新下界机器的可行性检验。

恒等式（本轮推导，对任意图、任意去环集 S' 的核部分成立）：
  核 C 去掉 S' 碎成 t 个树分量，e(S') 为 S' 内部边数，则
  Sum_{s in S'} (d_C(s)-1) = r_C + t + e(S')，r_C = m_C - n_C。
定理 A 只用了 >= r_C + 1。若每个廉价 FVS 的 t (乃至 e) 都是 Theta(n)，
则 Psi 下界可抬升。

测量：流体型证书（run_multiround_peel）在有限 n 实例上的 t, e(S')，
并验证恒等式逐项成立；另测一个"保连通对抗删除"策略（尽量维持 core-S'
连通，压 t）作对照——该策略检验"对手能否把 t 压到 o(n)"。
"""
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
from decycling.paths import out as _out  # noqa: E402
from decycling import graphs as G          # noqa: E402

OUT = _out("secondmoment", "t_identity.json")


def measure(n, c, seed):
    rng = np.random.default_rng(seed)
    u, v = G.gen_er(n, c, rng)
    start, nbr = G.build_csr(n, u, v)
    # 初始 2-核
    alive0 = np.ones(n, dtype=bool)
    core0, cdeg0 = G.peel_core(start, nbr, alive0)
    nC = int(core0.sum())
    mC = int((core0[u] & core0[v]).sum())
    rC = mC - nC
    # 流体证书
    ndel, ok, steps, deleted = G.run_multiround_peel(u, v, n, start, nbr)
    assert ok
    Sp = deleted & core0
    core_minus = core0 & ~deleted
    ne, nv, t = G.count_edges_components(u, v, core_minus)
    eSS = int((Sp[u] & Sp[v]).sum())
    lhs = int((cdeg0[Sp] - 1).sum())
    # 恒等式核验
    ident_ok = (lhs == rC + t + eSS)
    # 反事实界：若所有 FVS 都有此 t,e，排序超额累计到 rC+t+e 所需的顶点数。
    # sorted_excess_bound(deg_core, n_core, m_core, n_total) 的第三参是 m_core，
    # 目标超额 = m_core - n_core + 1；反事实目标 rC + t + e 对应 m' = nC + rC+t+e-1。
    from decycling.graphs import sorted_excess_bound
    degc = cdeg0[core0].astype(float)
    psi_std = sorted_excess_bound(degc, nC, nC + rC, n)
    psi_t = sorted_excess_bound(degc, nC, nC + rC + t + eSS - 1, n)
    return dict(c=c, n=n, seed=seed, nC=nC, mC=mC, rC=rC, del_n=ndel,
                del_frac=ndel / n, t=t, t_over_n=t / n, eSS=eSS,
                eSS_over_n=eSS / n, lhs=lhs, rhs=rC + t + eSS,
                identity_ok=ident_ok,
                psi_standard=float(psi_std), psi_with_t=float(psi_t))


def main():
    import json
    rows = []
    for c in (1.5, 2.0, 3.0, 6.0):
        for seed in (101, 202, 303, 404):
            r = measure(20000, c, seed)
            rows.append(r)
            print(f"c={c} seed={seed}: |S|/n={r['del_frac']:.4f}  "
                  f"t/n={r['t_over_n']:.5f}  e/n={r['eSS_over_n']:.5f}  "
                  f"rC/n={r['rC'] / r['n']:.4f}  "
                  f"恒等式 {'OK' if r['identity_ok'] else 'FAIL'}  "
                  f"psi_std={r['psi_standard']:.4f} -> psi_t={r['psi_with_t']:.4f}")
    with open(OUT, "w", encoding="utf-8") as f:
        json.dump(rows, f, indent=1)
    print("written:", OUT)


if __name__ == "__main__":
    main()
