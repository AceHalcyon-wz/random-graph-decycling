# -*- coding: utf-8 -*-
"""
图形输出: 汇总图 (严格界 vs SA 基态) 与缝隙图 (新旧双侧界窗口).

两张图的数据点优先从 decycling_results/ 下的既有 JSON 读取 (避免硬编码
常数与结果文件脱节); 文件缺失时相应数据系列自动省略.
"""
import json
import os

import numpy as np

from ..graphthy import mathcore as mc
from ..paths import out as _out


def _load(category, name):
    path = _out(category, name)
    if not os.path.exists(path):
        return None
    with open(path) as fh:
        return json.load(fh)


def _series_from_results(results, model):
    """results.json -> (params, sa_densities), 每个参数只取第一个种子."""
    if results is None:
        return [], []
    seen, xs, ys = set(), [], []
    for r in results.get("sa", []):
        if r["model"] != model or r["param"] in seen:
            continue
        seen.add(r["param"])
        xs.append(r["param"])
        ys.append(r["sa"])
    return xs, ys


def summary_figure(results, path=None):
    """定理 A/B/C 三条曲线 + SA 基态点 + d=3 精确值参考线."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    path = path or _out("figures", "summary.png")
    an = {r["c"]: r for r in results["analytic"]}
    cs = sorted(an)
    fig, ax = plt.subplots(figsize=(7, 5))
    ax.plot(cs, [an[c]["psi"] for c in cs], "b-",
            label=r"Theorem A: $\Psi(c)$ (2-core excess, lower)")
    ax.plot(cs, [an[c]["fm"] for c in cs], "g--",
            label=r"Theorem B: $1-\alpha^*(c)$ (first moment, lower)")
    ax.plot(cs, [an[c]["upper"] for c in cs], "r-",
            label=r"Prop. C: $r(c)=(c-2)/2+q(c)$ (upper)")
    for model, mk, lab in (("ER", "ko", "SA $\\phi/n$, $G(n,c/n)$"),
                           ("REG", "k^", "SA $\\phi/n$, $G_{n,d}$")):
        xs, ys = _series_from_results(results, model)
        if xs:
            ax.plot(xs, ys, mk, ms=6, label=lab)
    ax.axhline(0.25, color="gray", ls=":", lw=1)
    ax.text(1.3, 0.253, "$d=3$ exact $=1/4$", fontsize=8, color="gray")
    ax.set_xlabel("$c$ (or $d$)")
    ax.set_ylabel(r"$\phi(G)/n$")
    ax.set_xlim(1, 8.3)
    ax.set_ylim(0, 0.85)
    ax.legend(fontsize=8)
    ax.set_title("Decycling density on sparse random graphs: rigorous bounds vs SA")
    fig.tight_layout()
    fig.savefig(path, dpi=150)
    plt.close(fig)
    return path


def gap_figure(path=None, cs=None):
    """新旧双侧界对照 (左) 与窗口相对宽度 u/ell (右)."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    path = path or _out("figures", "gap.png")
    cs = np.array(cs if cs is not None else
                  [1.25, 1.5, 2.0, 2.5, 3.0, 3.5, 4.0, 5.0, 6.0, 7.0, 8.0])
    psi = np.array([mc.psi_const(c) for c in cs])
    one_m_a = np.array([1 - mc.alpha_star(c) for c in cs])
    rc = np.array([mc.r_const(c) for c in cs])
    u1 = np.array([mc.u_oneshot_G(c)[0] for c in cs])
    us = np.array([mc.multi_round(c)[0] for c in cs])
    ell = np.maximum(psi, one_m_a)
    u_new = np.minimum(np.minimum(np.minimum(rc, u1), us), 1.0)
    u_old = np.minimum(rc, 1.0)

    sa, mr = {}, {}
    res = _load("groundstate", "results.json")
    for p, v in zip(*_series_from_results(res, "ER")):
        sa[round(p, 4)] = v
    vub = _load("finiten", "verify_upper_bound.json")
    if vub:
        for r in vub:
            if r["seed"] == 1:
                mr[round(r["c"], 4)] = r["multiround"]["deleted_frac"]

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.2, 4.6))
    ax1.plot(cs, psi, "o-", color="#1f5fbf", label=r"$\Psi(c)$  (Thm. A, lower)")
    ax1.plot(cs, one_m_a, "s--", color="#2a9d5c",
             label=r"$1-\alpha^*(c)$  (Thm. B, lower)")
    ax1.plot(cs, u_old, "v:", color="#b03030", label=r"$\min\{r(c),1\}$  (old upper)")
    ax1.plot(cs, u1, "^-", color="#e08b00", label=r"$u_1(c)$  (Thm. D)")
    ax1.plot(cs, us, "D-", color="#7a3fbf", label=r"$u_*(c)$  (Thm. D$^*$)")
    ax1.fill_between(cs, ell, u_new, color="#7a3fbf", alpha=0.13,
                     label="new two-sided region")
    ax1.fill_between(cs, ell, u_old, color="#b03030", alpha=0.07,
                     label="old two-sided region")
    for key, d in ((sorted(sa), sa), (sorted(mr), mr)):
        if not key:
            continue
        is_sa = d is sa
        ax1.plot(key, [d[x] for x in key], "*" if is_sa else "x",
                 color="#111111" if is_sa else "#555555", ms=13 if is_sa else 9,
                 label=("SA certificate (upper)" if is_sa
                        else "iterated algorithm, $n=6\\times10^4$"))
    ax1.set_xlabel("$c$")
    ax1.set_ylabel("density")
    ax1.set_title("Two-sided bounds on $\\phi(G)/n$")
    ax1.legend(fontsize=7.5, loc="upper left")
    ax1.grid(alpha=.3)
    ax1.set_xlim(1, 8.4)
    ax1.set_ylim(0, 1.02)

    ax2.plot(cs, u_old / ell, "v:", color="#b03030", label="old  $u/\\ell$")
    ax2.plot(cs, u_new / ell, "D-", color="#7a3fbf", label="new  $u/\\ell$")
    ax2.axhline(1.0, color="k", lw=.8)
    ax2.set_xlabel("$c$")
    ax2.set_ylabel("$u(c)/\\ell(c)$")
    ax2.set_title("Width of the two-sided bound")
    ax2.legend(fontsize=9)
    ax2.grid(alpha=.3)
    ax2.set_xlim(1, 8.4)
    ax2.set_ylim(0.9, 5.2)

    fig.tight_layout()
    fig.savefig(path, dpi=200)
    plt.close(fig)
    return path
