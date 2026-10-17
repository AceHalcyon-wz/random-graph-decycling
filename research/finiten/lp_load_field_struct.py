"""R1044-C：LP 最优负荷场的**信息粗粒化剖面** —— 证书需要多少局部信息？

问题（(U) 的构造侧核心）：
  (U) 需要一个"显式、可逐点验算"的负荷场 s。若 s 只需依赖 (d_u,d_v)（度对），则可解析写出；
  若必须依赖更细的局部型，则证书 = 局部弱极限上的变分问题（与 RS/BP 同源）。
本脚本把 LP 最优解 s* 逐级粗粒化，测每级的 cost 损失 ⟹ 定量给出"非度信息"的必要量。

粗粒化层级（逐级加入局部信息）：
  L0  s* 本身                                   cost = LP*
  L1  E[s* | d_u, d_v]                          （纯度对）
  L2  E[s* | d_u, d_v, δ_u, δ_v]                （δ = 去核后的核度，0 若不在核）
  L3  E[s* | d_u, d_v, δ_u, δ_v, κ_u, κ_v]      （κ = 端点在 kernel 的度）
  L4  E[s* | d_u, d_v, ker_u∧ker_v, m_u, m_v]   （m = 邻居最大度）
另有对照：s ≡ t 常数（最佳 t）。

落盘 decycling_results/finiten/lp_load_field_struct.json
用法：python research/finiten/lp_load_field_struct.py [c] [n] [seed]
"""
import sys, json, time
from pathlib import Path
import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from decycling.paths import out
from research.finiten.lp_load_field import sample_er, load_form_lp, cost_and_g

THETA = {1.5: 0.01339, 2.0: 0.04925, 3.0: 0.13480, 4.0: 0.21289,
         6.0: 0.33452, 8.0: 0.41882, 10.0: 0.48370}


def core_deg(n, u, v, deg):
    """2-核（剥叶）与核度；用数组化剥叶。"""
    from scipy.sparse import coo_matrix
    A = coo_matrix((np.ones(u.size), (u, v)), shape=(n, n)).tocsr()
    d = np.asarray(A.sum(1)).ravel().astype(int)
    alive = d > 0
    dd = d.copy()
    changed = True
    while changed:
        changed = False
        rem = alive & (dd <= 1)
        if rem.any():
            changed = True
            alive[rem] = False
            idx = np.where(rem)[0]
            for w in idx:
                nb = A.indices[A.indptr[w]:A.indptr[w + 1]]
                dd[nb] -= 1
    cd = np.zeros(n, int)
    core = alive
    if core.any():
        for w in np.where(core)[0]:
            nb = A.indices[A.indptr[w]:A.indptr[w + 1]]
            cd[w] = int(core[nb].sum())
    return core, cd


def group_mean(vals, keys_list):
    """按 key 元组分组取均值并广播回去。"""
    K = np.stack(keys_list, 1)
    uniq, inv = np.unique(K, axis=0, return_inverse=True)
    sums = np.zeros(len(uniq)); cnt = np.zeros(len(uniq))
    np.add.at(sums, inv, vals); np.add.at(cnt, inv, 1.0)
    return sums[inv] / np.maximum(1.0, cnt[inv]), uniq, cnt


def main():
    a = sys.argv[1:]
    c = float(a[0]) if a else 3.0
    n = int(a[1]) if len(a) > 1 else 1600
    sd = int(a[2]) if len(a) > 2 else 11
    th = THETA.get(c, float("nan"))
    t0 = time.time()
    u, v = sample_er(n, c, sd)
    lp, s = load_form_lp(n, u, v)
    deg = np.zeros(n, int); np.add.at(deg, u, 1); np.add.at(deg, v, 1)
    core, cd = core_deg(n, u, v, deg)
    ker = core & (cd >= 3)
    nbr_max = np.zeros(n, int)
    for e in range(u.size):
        nbr_max[u[e]] = max(nbr_max[u[e]], deg[v[e]])
        nbr_max[v[e]] = max(nbr_max[v[e]], deg[u[e]])
    du = deg[u]; dv = deg[v]
    cap = lambda x, K=20: np.minimum(x, K)
    keys = {
        "L0_raw": None,
        "L1_degpair": [cap(du), cap(dv)],
        "L2_deg_coredeg": [cap(du), cap(dv), np.minimum(cd[u], 12), np.minimum(cd[v], 12)],
        "L3_deg_core_kernel": [cap(du), cap(dv), np.minimum(cd[u], 12), np.minimum(cd[v], 12),
                               ker[u].astype(int), ker[v].astype(int)],
        "L4_deg_kernel_nbrmax": [cap(du), cap(dv), ker[u].astype(int), ker[v].astype(int),
                                 np.minimum(nbr_max[u], 18), np.minimum(nbr_max[v], 18)],
    }
    cst0, g0 = cost_and_g(n, u, v, s)
    rows = [dict(level="L0_raw", nparam=int(s.size), cost=cst0, cost_dens=cst0 / n,
                 gap_to_target=cst0 / n - (1 - th))]
    print(f"c={c} n={n} LP*={lp:.3f} LP*/n={lp/n:.5f} 1-theta={1-th:.5f}", flush=True)
    for lvl, kl in keys.items():
        if kl is None:
            continue
        sg, uniq, cnt = group_mean(s, kl)
        cst, gg = cost_and_g(n, u, v, sg)
        rows.append(dict(level=lvl, nparam=int(len(uniq)), cost=cst, cost_dens=cst / n,
                         gap_to_target=cst / n - (1 - th),
                         worst_group_size=int(cnt.max()) if len(cnt) else 0))
        print(f"  {lvl:24s} nparam={len(uniq):5d} cost/n={cst/n:.5f} "
              f"gap={cst/n-(1-th):+.5f} t={time.time()-t0:.1f}s", flush=True)
    # 常数场对照
    best = None
    for t in np.linspace(0.05, 1.2, 40):
        cc, _ = cost_and_g(n, u, v, np.full(u.size, t))
        if best is None or cc < best[1]:
            best = (t, cc)
    rows.append(dict(level="const", param=float(best[0]), cost=best[1],
                     cost_dens=best[1] / n, gap_to_target=best[1] / n - (1 - th)))
    print(f"  const best t={best[0]:.3f} cost/n={best[1]/n:.5f}", flush=True)
    res = dict(mode="struct", c=c, n=n, seed=sd, lp=lp, lp_dens=lp / n,
               one_minus_theta=1 - th, rows=rows, elapsed_s=time.time() - t0)
    fp = out("finiten", f"lp_load_field_struct_c{int(c*10)}.json")
    Path(fp).write_text(json.dumps(res, ensure_ascii=False, indent=1), encoding="utf-8")
    print("saved:", fp, flush=True)


if __name__ == "__main__":
    main()
