"""R1044 续：负荷场最优解的**结构提取** + 显式 ansatz 族的代价扫描。

目的（(U) 的构造侧）：
  (U) ⟺ 显式 s>=0 使 cost(s) = n + sum_v g_v(s) <= (1-theta_RS+o(1)) n，
  g_v = A_v/2 - min(1, A_v-M_v)。本脚本：
   T1  在中等 n 上解出 LP 最优 s*，输出 E[s*_e | d_u=i, d_v=j] 条件均值表 ⟹ 读出结构
   T2  在 n=2e5 上评估显式 ansatz 族 cost(s)/n（向量化精确），与
       (1-theta_RS) 及 R1044-A 地板对比
  T3  判定：是否**仅依赖度对**的 ansatz 能达标（若不能，量化非度信息的必要量）

落盘 decycling_results/finiten/loadfield_ansatz.json
用法：python research/finiten/loadfield_ansatz.py table [c] [n] [seed]
      python research/finiten/loadfield_ansatz.py scan [c] [n] [seeds]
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


def degrees(n, u, v):
    d = np.zeros(n, int)
    np.add.at(d, u, 1); np.add.at(d, v, 1)
    return d


# ---------------- T1：结构提取 ----------------
def table(c=3.0, n=1600, seed=7):
    u, v = sample_er(n, c, seed)
    lp, s = load_form_lp(n, u, v)
    d = degrees(n, u, v)
    du, dv = d[u], d[v]
    kmax = 9
    tab = np.full((kmax + 1, kmax + 1), np.nan)
    cnt = np.zeros((kmax + 1, kmax + 1), int)
    for i in range(1, kmax + 1):
        for j in range(1, kmax + 1):
            sel = (du == i) & (dv == j)
            if sel.any():
                tab[i, j] = s[sel].mean(); cnt[i, j] = int(sel.sum())
    # 按 (min,max) 聚合（无序对视角）
    lo = np.minimum(du, dv); hi = np.maximum(du, dv)
    tab2 = np.full((kmax + 1, kmax + 1), np.nan); cnt2 = np.zeros((kmax + 1, kmax + 1), int)
    for i in range(1, kmax + 1):
        for j in range(i, kmax + 1):
            sel = (lo == i) & (hi == j)
            if sel.any():
                tab2[i, j] = s[sel].mean(); cnt2[i, j] = int(sel.sum())
    A = np.zeros(n); M = np.zeros(n)
    np.add.at(A, u, s); np.add.at(A, v, s)
    np.maximum.at(M, u, s); np.maximum.at(M, v, s)
    eps = np.minimum(1.0, A - M)
    cst, sg = cost_and_g(n, u, v, s)
    res = dict(
        mode="table", c=c, n=n, seed=seed, lp=lp, lp_dens=lp / n,
        one_minus_theta=1 - THETA.get(c, np.nan),
        cost=cst, cost_dens=cst / n, g_sum=sg,
        tab_raw=tab.tolist(), cnt_raw=cnt.tolist(),
        tab_minmax=tab2.tolist(), cnt_minmax=cnt2.tolist(),
        frac_eps1=float((eps >= 1 - 1e-9).mean()),
        frac_eps0=float((eps <= 1e-9).mean()),
        eps_mean=float(eps.mean()),
        n_started=int((A > 0).sum()),
        n_s_zero=int((s <= 1e-12).sum()), m=int(u.size))
    # 与"对称理想" 1/(max-1) 的相关
    ideal = 1.0 / np.maximum(1, hi - 1)
    res["corr_s_ideal"] = float(np.corrcoef(s, ideal)[0, 1])
    res["corr_s_maxinv"] = float(np.corrcoef(s, 1.0 / np.maximum(1, hi))[0, 1])
    fp = out("finiten", "loadfield_ansatz_table.json")
    Path(fp).write_text(json.dumps(res, ensure_ascii=False, indent=1), encoding="utf-8")
    print(f"[table] c={c} n={n} LP*/n={lp/n:.5f} 1-th={1-THETA[c]:.5f} "
          f"cost/n={cst/n:.5f} frac(eps=1)={res['frac_eps1']:.3f} "
          f"frac(eps=0)={res['frac_eps0']:.3f} corr(s,1/(hi-1))={res['corr_s_ideal']:.3f}")
    print("E[s|min,max] 表（行 = min 度，列 = max 度）：")
    for i in range(1, kmax + 1):
        line = " ".join(("  --  " if np.isnan(tab2[i, j]) else f"{tab2[i, j]:6.3f}")
                        for j in range(1, kmax + 1))
        print(f" min={i}: {line}")
    print("saved:", fp, flush=True)
    return res


# ---------------- T2：ansatz 族扫描 ----------------
def _eval(n, u, v, s, meta):
    cst, sg = cost_and_g(n, u, v, s)
    return dict(**meta, cost=cst, cost_dens=cst / n, g_sum=sg,
                s_sum_dens=float(s.sum() / n))


def scan(c=3.0, n=200000, seeds=3):
    th = THETA.get(c, float("nan"))
    out_rows = []
    t0 = time.time()
    for sd in range(seeds):
        u, v = sample_er(n, c, 100 + sd)
        d = degrees(n, u, v)
        du = d[u].astype(float); dv = d[v].astype(float)
        hi = np.maximum(du, dv); lo = np.minimum(du, dv)
        m = u.size
        # A 族：s = a/(hi-1)  [hi>=2；hi==1 给 0]
        for a in [0.6, 0.7, 0.8, 0.9, 1.0, 1.1, 1.25, 1.5]:
            s = np.where(hi >= 2, a / np.maximum(1.0, hi - 1), 0.0)
            out_rows.append(_eval(n, u, v, s, dict(fam="a_over(hi-1)", param=a, seed=sd)))
        # B 族：s = a/(hi-1) 但对 hi<=2 单独给 b
        for a, b in [(0.8, 0.5), (0.9, 0.5), (1.0, 0.5), (0.8, 1.0), (1.0, 1.0), (0.9, 0.75)]:
            s = np.where(hi >= 3, a / (hi - 1),
                         np.where(hi == 2, b, 0.0))
            out_rows.append(_eval(n, u, v, s, dict(fam="two-zone(hi)", a=a, b=b, seed=sd)))
        # C 族：s = a/(lo-1)（低度侧负重；lo==1 用 b）
        for a, b in [(0.5, 0.25), (0.7, 0.35), (1.0, 0.5), (1.0, 0.25), (0.6, 0.3)]:
            s = np.where(lo >= 2, a / np.maximum(1.0, lo - 1),
                         np.where(lo == 1, b, 0.0))
            out_rows.append(_eval(n, u, v, s, dict(fam="a_over(lo-1)", a=a, b=b, seed=sd)))
        # D 族：s = a*(1/(du-1)+1/(dv-1))（对称和）
        for a in [0.25, 0.35, 0.5, 0.7]:
            s = a * (1.0 / np.maximum(1.0, du - 1) + 1.0 / np.maximum(1.0, dv - 1))
            out_rows.append(_eval(n, u, v, s, dict(fam="sum_inv", param=a, seed=sd)))
        # E 族：s = a/(du+dv-2)
        for a in [0.8, 1.0, 1.2, 1.4, 1.6]:
            s = a / np.maximum(1.0, du + dv - 2)
            out_rows.append(_eval(n, u, v, s, dict(fam="a_over(sumdeg-2)", param=a, seed=sd)))
        # F 族：阈值型（核负荷）：两端度>=3 给 a，否则 0
        for a in [0.2, 0.3, 0.4, 0.5, 0.6]:
            s = np.where((du >= 3) & (dv >= 3), a, 0.0)
            out_rows.append(_eval(n, u, v, s, dict(fam="kernel_thresh", param=a, seed=sd)))
        print(f"  seed={sd} done t={time.time()-t0:.1f}s", flush=True)
    # 汇总：每族最优
    fam = {}
    for r in out_rows:
        key = r["fam"]
        fam.setdefault(key, []).append(r)
    best = {}
    for k, rs in fam.items():
        rs = sorted(rs, key=lambda r: r["cost_dens"])
        best[k] = rs[0]
    res = dict(mode="scan", c=c, n=n, seeds=seeds, one_minus_theta=1 - th,
               theta=th, rows=out_rows, best=best, elapsed_s=time.time() - t0)
    fp = out("finiten", f"loadfield_ansatz_c{int(c*10)}.json")
    Path(fp).write_text(json.dumps(res, ensure_ascii=False, indent=1), encoding="utf-8")
    print(f"\n[scan] c={c} n={n} 目标 (1-theta)={1-th:.5f}")
    for k, r in sorted(best.items(), key=lambda kv: kv[1]["cost_dens"]):
        print(f"  {k:22s} best cost/n={r['cost_dens']:.5f}  gap_to_target="
              f"{r['cost_dens']-(1-th):+.5f}  params={ {kk:vv for kk,vv in r.items() if kk not in ('fam','seed','cost','cost_dens','g_sum','s_sum_dens')} }")
    print("saved:", fp, flush=True)


def main():
    a = sys.argv[1:]
    mode = a[0] if a else "table"
    if mode == "table":
        c = float(a[1]) if len(a) > 1 else 3.0
        n = int(a[2]) if len(a) > 2 else 1600
        sd = int(a[3]) if len(a) > 3 else 7
        table(c, n, sd)
    else:
        c = float(a[1]) if len(a) > 1 else 3.0
        n = int(a[2]) if len(a) > 2 else 200000
        sd = int(a[3]) if len(a) > 3 else 3
        scan(c, n, sd)


if __name__ == "__main__":
    main()
