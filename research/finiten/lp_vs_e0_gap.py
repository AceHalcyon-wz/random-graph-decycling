"""R1045：ownership-LP 的**加性间隙** LP* − (n − E0) 的标度判决 + 正则图对照。

问题：R1044-D 显示 LP*/n 在 n ≤ 1600 上贴着 (1 − theta_RS) 波动。若加性间隙
      g_n := LP* − (n − E0) 保持 O(1)，则 LP 路线给出 E0 >= n − LP* = theta_RS n − O(1)
      （**无 RS 稳定假设、无空腔、无条件**）⟹ 定理 E' 在 c <= 4 可无条件化。
若 g_n ~ c n（与 c>=6 的行为一致），则 LP 路线在该 c 上原理上不可达尖锐常数。

机器：ER c=3/4，n = 240/360/480，逐点 try/except（D-52/D-68），ILP 时限显式记录。
对照：随机 d-正则（d=3,4,5,6），LP* 应与 n·d/(2(d-1)) 逐位相等（L-U‴），
      并与 n − E0（ILP，n<=80）对照。

落盘 decycling_results/finiten/lp_vs_e0_gap.json
用法：python research/finiten/lp_vs_e0_gap.py [c列表] [n列表] [种子数] [ILP时限]
"""
import sys, json, time, traceback
from pathlib import Path
import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from decycling.paths import out
from research.finiten.lp_load_field import sample_er, load_form_lp
from research.finiten.pf_relax_gap import ilp_pf_decycling

THETA = {3.0: 0.13480, 4.0: 0.21289, 6.0: 0.33452}
REG_TRUE = {3: 0.25, 4: 1.0 / 3.0}


def reg_edges(n, d, seed):
    """随机 d-正则图（networkx 生成后转 tocsr）。"""
    import networkx as nx
    G = nx.random_regular_graph(d, n, seed=seed)
    u = np.array([e[0] for e in G.edges()], dtype=np.int64)
    v = np.array([e[1] for e in G.edges()], dtype=np.int64)
    return u, v


def run_er(cs, ns, seeds, tlim):
    res = dict(mode="er_gap", rows=[])
    t0 = time.time()
    for c in cs:
        for n in ns:
            for sd in range(seeds):
                row = dict(c=c, n=n, seed=sd, status="?")
                try:
                    u, v = sample_er(n, c, 4241 * n + 101 * sd + int(10 * c))
                    lp, s = load_form_lp(n, u, v)
                    row.update(m=int(u.size), LP_star=lp, lp_dens=lp / n)
                    if lp is None:
                        row["status"] = "lp_fail"
                    else:
                        try:
                            e0 = ilp_pf_decycling(n, list(zip(u.tolist(), v.tolist())),
                                                  time_limit=tlim)
                            row.update(E0=int(e0), n_minus_E0=n - int(e0),
                                       gap=lp - (n - int(e0)), status="ok",
                                       e0_dens=int(e0) / n,
                                       theta=THETA.get(c, np.nan),
                                       one_minus_theta=1 - THETA.get(c, np.nan))
                        except Exception as ex:
                            row.update(status="ilp_timeout", err=str(ex)[:120])
                except Exception as ex:
                    row.update(status="fail", err=str(ex)[:120])
                    traceback.print_exc()
                res["rows"].append(row)
                print(f"c={c} n={n} sd={sd} status={row['status']} "
                      f"LP*={row.get('LP_star')} E0={row.get('E0')} gap={row.get('gap')} "
                      f"t={time.time()-t0:.0f}s", flush=True)
    res["elapsed_s"] = time.time() - t0
    return res


def run_reg(ds, n=400, seeds=2, small_n=60):
    res = dict(mode="regular_control", rows=[])
    t0 = time.time()
    for d in ds:
        for sd in range(seeds):
            u, v = reg_edges(n, d, 900 + sd)
            lp, s = load_form_lp(n, u, v)
            pred = n * d / (2.0 * (d - 1))
            row = dict(d=d, n=n, seed=sd, LP_star=lp, pred_LU3=pred,
                       rel=abs(lp - pred) / pred, m=int(u.size))
            res["rows"].append(row)
            print(f"reg d={d} n={n} sd={sd} LP*={lp:.6f} pred={pred:.6f} "
                  f"rel={row['rel']:.2e}", flush=True)
        if d <= 4:
            u, v = reg_edges(small_n, d, 31)
            e0 = ilp_pf_decycling(small_n, list(zip(u.tolist(), v.tolist())), time_limit=600.0)
            lp, s = load_form_lp(small_n, u, v)
            res.setdefault("small", []).append(dict(
                d=d, n=small_n, LP_star=lp, E0=int(e0), gap=lp - (small_n - int(e0)),
                n_minus_E0=small_n - int(e0), true_dens=REG_TRUE[d]))
            print(f"reg d={d} n={small_n} LP*={lp:.4f} n-E0={small_n-int(e0)} gap="
                  f"{lp-(small_n-int(e0)):.4f} true={REG_TRUE[d]}", flush=True)
    res["elapsed_s"] = time.time() - t0
    return res


def main():
    a = sys.argv[1:]
    cs = [float(x) for x in (a[0].split(",") if a else ["3", "4"])]
    ns = [int(x) for x in (a[1].split(",") if len(a) > 1 else ["240", "360", "480"])]
    seeds = int(a[2]) if len(a) > 2 else 2
    tlim = float(a[3]) if len(a) > 3 else 600.0
    res = dict(config=dict(cs=cs, ns=ns, seeds=seeds, tlim=tlim))
    res["er"] = run_er(cs, ns, seeds, tlim)
    res["regular"] = run_reg([3, 4, 5, 6, 8])
    fp = out("finiten", "lp_vs_e0_gap.json")
    Path(fp).write_text(json.dumps(res, ensure_ascii=False, indent=1), encoding="utf-8")
    print("saved:", fp, flush=True)


if __name__ == "__main__":
    main()
