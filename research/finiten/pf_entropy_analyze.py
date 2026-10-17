"""R1049：从**精确计数**（R1048 机器）回归出渐近常数 κ_q，并统计接触/小 gap 结构。

三件独立于空腔、独立于 ILP 的测量：
  M1  **κ_q 的精确计数估计**：**E0 = θ_RS n + β·(m − cn/2) + O(1)** 的二维回归
      （D-28：E0 涨落几乎全由泊松边数 m 贡献）⟹ 截距斜率 a_E 即 θ_RS 的独立读数。
  M2  **conj:pfsmallgap**：gap = φ − E0 = k_max^pf − k_max^f 的**精确**分布（非 ILP）。
  M3  **接触统计**：N_{k_max}、N_{k_max-1}、N_{k_max-2} 随 n 的增长——若次指数则支持
      规范形态的 H_q(κ_q-ε) = 0（计数路线不可能给出 (L)）。

落盘 decycling_results/finiten/pf_entropy_analysis.json
用法：python research/finiten/pf_entropy_analyze.py
"""
import json, glob, sys
from pathlib import Path
import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from decycling.paths import out

TH = {3.0: 0.13480, 4.0: 0.21289}


def load():
    rows = []
    for f in glob.glob(str(ROOT / "decycling_results/finiten/pf_entropy_exact_n*_c*.json")):
        d = json.load(open(f, encoding="utf-8"))
        Npf = np.array(d["Npf"]); Nf = np.array(d["Nf"])
        n = d["n"]
        kmax_pf = int(np.max(np.where(Npf > 0)[0]))
        kmax_f = int(np.max(np.where(Nf > 0)[0]))
        rows.append(dict(c=d["c"], n=n, seed=d["seed"], m=d["m"],
                         E0=n - kmax_pf, phi=n - kmax_f,
                         gap=(n - kmax_f) - (n - kmax_pf),
                         Ntop=[int(Npf[kmax_pf - j]) if kmax_pf - j >= 0 else 0 for j in range(3)],
                         Ntop_f=[int(Nf[kmax_f - j]) if kmax_f - j >= 0 else 0 for j in range(3)]))
    return rows


def regress(rows, c):
    rs = [r for r in rows if abs(r["c"] - c) < 1e-9]
    n = np.array([r["n"] for r in rs], float)
    m = np.array([r["m"] for r in rs], float)
    E0 = np.array([r["E0"] for r in rs], float)
    phi = np.array([r["phi"] for r in rs], float)
    X = np.stack([n, m - 1.5 * n, np.ones_like(n)], 1)
    out = dict(c=c, k=len(rs), theta_locked=TH.get(c))
    for name, y in (("E0", E0), ("phi", phi)):
        beta, *_ = np.linalg.lstsq(X, y, rcond=None)
        resid = y - X @ beta
        dof = max(1, len(y) - 3)
        s2 = float(resid @ resid) / dof
        cov = s2 * np.linalg.inv(X.T @ X)
        se = np.sqrt(np.diag(cov))
        out[name] = dict(a=float(beta[0]), a_se=float(se[0]),
                         b_m=float(beta[1]), c0=float(beta[2]),
                         resid_std=float(np.sqrt(s2)))
    return out, rs


def main():
    rows = load()
    res = dict(rows=rows, fits={}, contact={}, smallgap={})
    for c in sorted({r["c"] for r in rows}):
        fit, rs = regress(rows, c)
        res["fits"][str(c)] = fit
        print(f"=== c={c}  k={len(rs)}  (locked theta={TH.get(c)}) ===")
        for k in ("E0", "phi"):
            f = fit[k]
            print(f"  {k}/n = {f['a']:.5f} +- {f['a_se']:.5f}   "
                  f"coef(m-1.5n) = {f['b_m']:.4f}   const = {f['c0']:.3f}   "
                  f"resid_sd = {f['resid_std']:.3f}")
        g = np.array([r["gap"] for r in rs])
        res["smallgap"][str(c)] = dict(mean=float(g.mean()), max=int(g.max()),
                                      frac0=float((g == 0).mean()), hist=np.bincount(g).tolist())
        print(f"  conj:pfsmallgap: gap = phi-E0 in [0,{int(g.max())}], mean {g.mean():.3f}, "
              f"P(gap=0) = {(g==0).mean():.3f}, hist {np.bincount(g).tolist()}")
        for j in range(3):
            v = np.array([r["Ntop"][j] for r in rs], float)
            vf = np.array([r["Ntop_f"][j] for r in rs], float)
            res["contact"][f"{c}_{j}"] = dict(mean=float(v.mean()), max=float(v.max()),
                                              logmax=float(np.log(max(1.0, v.max()))))
            print(f"  N_(kmax-{j}): mean {v.mean():9.1f}  max {int(v.max()):8d}   "
                  f"[forest] mean {vf.mean():7.1f} max {int(vf.max()):6d}")
    fp = out("finiten", "pf_entropy_analysis.json")
    Path(fp).write_text(json.dumps(res, ensure_ascii=False, indent=1), encoding="utf-8")
    print("saved:", fp, flush=True)


if __name__ == "__main__":
    main()
