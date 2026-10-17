"""R1046：c=3 的 RS 零温极限 e(beta) 尾部重测 —— 二机互校（LP vs 空腔）。

事由：R1044-C 给出 lim LP*/n = 0.8667 +- 0.0002（c=3，n=1600/3200/6400，30 点，tax 无 1/n 尾），
      而 LP* >= n - E0 逐图成立 ⟹ E0/n >= 1 - 0.8667 = 0.1333；空腔 side 给 theta_RS(3) = 0.13480
      ⟹ 超出 +0.0015 +- 0.0002。该量恰好落在权威协议自报的容差（零温极限 vs min-sum 互校 2e-3）内
      ⟹ 本脚本把 e(beta) 的尾部推到 beta <= 90、三 seed、多模型外推，把 theta_RS(3) 的不确定度压到
      <=5e-4 量级，从而裁决 "(a) LP 不精确" vs "(b) 空腔外推偏高"。

判据（预注册）：
  若 e_inf(3) < 0.1338（即 <= LP 下界 + 5e-4）⟹ 支持 (b) 空腔偏高，LP 路线在 c=3 仍可能精确；
  若 e_inf(3) >= 0.1342 ⟹ LP 在 c=3 确实缺 1.5e-3，R1039-A 须按"c=3 残差未定"表述。

落盘 decycling_results/cavity/theta_rs_c3_tail.json
用法：python research/statphys/theta_rs_c3_tail.py [N] [seeds] [c]
"""
import json, os, sys, time
import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, ROOT)
from decycling.paths import out
from decycling import cavity as CV

BETAS = [12.0, 16.0, 20.0, 26.0, 34.0, 44.0, 56.0, 72.0, 90.0]


def run(c=3.0, N=131072, seeds=3, relax=400, meas=60):
    rows = []
    t0 = time.time()
    for beta in BETAS:
        for sd in range(seeds):
            try:
                r = CV.popdyn_rs(("er", c), beta, N=N, relax=relax, meas=meas, seed=1000 + sd)
            except Exception as ex:
                rows.append(dict(beta=beta, seed=sd, err=str(ex)[:120]))
                print(f"beta={beta} sd={sd} ERR {str(ex)[:80]}", flush=True)
                continue
            rows.append(dict(beta=beta, seed=sd, e=float(r["e"]), s=float(r["s"]),
                             phi=float(r["phi"]), spread=float(r.get("spread", np.nan)),
                             dkeep=float(r.get("dkeep", 0.0)),
                             ring_free=bool(r.get("ring_free", True)),
                             ring_amp=float(r.get("ring", {}).get("amp", np.nan))))
            print(f"beta={beta:5.1f} sd={sd} e={r['e']:.6f} s={r['s']:+.4f} "
                  f"ringfree={r.get('ring_free')} dkeep={r.get('dkeep')} "
                  f"spread={r.get('spread'):.4f} t={time.time()-t0:.0f}s", flush=True)
    return rows


def fit_tail(rows):
    """按 beta 聚合（均值）+ 多模型外推。"""
    import numpy as np
    from scipy.optimize import curve_fit
    by = {}
    for r in rows:
        if "e" in r:
            by.setdefault(r["beta"], []).append(r["e"])
    b = np.array(sorted(by))
    e = np.array([np.mean(by[x]) for x in b])
    sd = np.array([np.std(by[x], ddof=1) if len(by[x]) > 1 else np.nan for x in b])
    out = dict(beta=b.tolist(), e=e.tolist(), sd=sd.tolist())
    # 最简：最大 beta 直接读
    out["e_at_beta_max"] = float(e[-1])
    # 模型 1: e = a + b/beta
    for name, f, p0 in [
        ("a+b/beta", lambda x, a, bb: a + bb / x, [e[-1], 0.5]),
        ("a+b/beta^2", lambda x, a, bb: a + bb / x ** 2, [e[-1], 5.0]),
        ("a+b/beta+c/beta^2", lambda x, a, bb, cc: a + bb / x + cc / x ** 2, [e[-1], 0.5, 0.0]),
    ]:
        try:
            popt, pcov = curve_fit(f, b, e, p0=p0, maxfev=20000)
            perr = np.sqrt(np.diag(pcov))
            out[name] = dict(a=float(popt[0]), a_err=float(perr[0]),
                             params=[float(x) for x in popt[1:]])
        except Exception as ex:
            out[name] = dict(err=str(ex)[:80])
    # Richardson：取最大两点的 e 与 beta 做 e_inf = (b2 e1 - b1 e2)/(b2-b1)（1/beta 展开一阶消去）
    if len(b) >= 2:
        b1, b2 = b[-2], b[-1]
        e1, e2 = e[-2], e[-1]
        out["richardson_2pt"] = float((b2 * e1 - b1 * e2) / (b2 - b1))
    if len(b) >= 3:
        b1, b2, b3 = b[-3], b[-2], b[-1]
        e1, e2, e3 = e[-3], e[-2], e[-1]
        # 二阶 Richardson（1/beta 与 1/beta^2 同时消）
        M = np.array([[1, 1 / b1, 1 / b1 ** 2],
                      [1, 1 / b2, 1 / b2 ** 2],
                      [1, 1 / b3, 1 / b3 ** 2]])
        try:
            c = np.linalg.solve(M, np.array([e1, e2, e3]))
            out["richardson_3pt_a"] = float(c[0])
        except Exception as ex:
            out["richardson_3pt_a"] = str(ex)[:60]
    return out


def main():
    a = sys.argv[1:]
    N = int(a[0]) if a else 131072
    seeds = int(a[1]) if len(a) > 1 else 3
    c = float(a[2]) if len(a) > 2 else 3.0
    rows = run(c=c, N=N, seeds=seeds)
    f = fit_tail(rows)
    res = dict(c=c, N=N, seeds=seeds, rows=rows, fits=f,
               LP_implied_lower_bound=1 - 0.8667, theta_RS_locked=0.13480)
    fp = out("cavity", f"theta_rs_c{c:g}_tail.json")
    with open(fp, "w", encoding="utf-8") as fh:
        json.dump(res, fh, ensure_ascii=False, indent=1)
    print("=== FITS ===")
    for k, v in f.items():
        if k not in ("beta", "e", "sd"):
            print(f"  {k}: {v}")
    print("saved:", fp, flush=True)


if __name__ == "__main__":
    main()
