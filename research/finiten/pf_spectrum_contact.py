"""R1050: 精确谱接触结构统计 (从落盘 JSON 读, 不据日志猜测).

目标:
  (1) 对 c=3, c=4 分别汇总 N_pf 全谱 -> 速率 H_q(k) = (1/n) log N_pf(k);
  (2) 检验规范形态接触条件: kappa_q 处 H_q 的形态 (单点接触 vs 平台);
  (3) 定量刻画 N_{k_max} 与 N_{k_max-1} 的在种子间波动 -> 判定"无增长"是否稳健;
  (4) 输出可复用 JSON.

用法:  python pf_spectrum_contact.py c=3 [maxn=26]
"""
import json
import glob
import os
import sys
import math
from collections import defaultdict

import numpy as np


def load(c):
    pat = f"decycling_results/finiten/pf_entropy_exact_n*_c{int(c*10)}_*.json"
    out = []
    for f in sorted(glob.glob(pat)):
        try:
            d = json.load(open(f, encoding="utf-8"))
        except Exception:
            continue
        if abs(d.get("c", -1) - c) > 1e-9:
            continue
        out.append(d)
    return out


def agg(recs, key):
    """按 n 汇总 rate = log N / n 的每 k 均值/最大/最小."""
    by = defaultdict(list)
    for d in recs:
        n = d["n"]
        arr = d[key]
        by[n].append((n, np.asarray(arr, dtype=float)))
    res = {}
    for n, lst in by.items():
        L = min(len(a) for _, a in lst)
        M = np.vstack([a[:L] for _, a in lst])
        with np.errstate(divide="ignore"):
            R = np.where(M > 0, np.log(M) / n, np.nan)
        res[n] = dict(
            S=len(lst), L=L,
            k=list(range(L)),
            rate_mean=np.nanmean(R, axis=0),
            rate_max=np.nanmax(R, axis=0),
            rate_min=np.nanmin(np.where(np.isnan(R), np.inf, R), axis=0),
            N_mean=np.mean(M, axis=0),
            kmax_mean=float(np.mean([np.max(np.nonzero(a)[0]) if np.any(a > 0) else -1 for _, a in lst])),
            kq_mean=float(np.mean([d["kappa_q"] for d in recs if d["n"] == n])),
        )
    return res


def contact_structure(recs, key="Npf"):
    """检验接触: 每个种子的 k_max, 以及 N[k_max] 与 N[k_max-1] 关系."""
    rows = []
    for d in recs:
        arr = np.asarray(d[key], dtype=float)
        nz = np.nonzero(arr > 0)[0]
        if len(nz) == 0:
            continue
        km = int(nz[-1])
        kq = d["kappa_q"]
        # 接触点: kappa_q 最近的整数 k
        rows.append(dict(
            n=d["n"], seed=d["seed"], kmax=km,
            Ntop=float(arr[km]),
            Ntop1=float(arr[km - 1]) if km >= 1 else 0.0,
            ratio=(float(arr[km]) / float(arr[km - 1])) if km >= 1 and arr[km - 1] > 0 else float("nan"),
            kq=kq, rate_top=math.log(arr[km]) / d["n"] if arr[km] > 0 else -np.inf,
        ))
    return rows


def main():
    c = float(sys.argv[1].split("=")[1]) if len(sys.argv) > 1 and "=" in sys.argv[1] else 3.0
    maxn = int(sys.argv[2].split("=")[1]) if len(sys.argv) > 2 and "=" in sys.argv[2] else 999
    recs = [d for d in load(c) if d["n"] <= maxn]
    byn = defaultdict(list)
    for d in recs:
        byn[d["n"]].append(d)
    print(f"c={c} seeds total={len(recs)} n-grid={sorted(byn.keys())}", flush=True)

    print("\n[n]  S  kmax(mode)  kq      rate@kq   rate@kq-1  Ntop/Ntop-1", flush=True)
    for n in sorted(byn):
        lst = byn[n]
        km = [int(np.max(np.nonzero(np.asarray(d['Npf'], dtype=float))[0])) for d in lst]
        kq = float(np.mean([d['kappa_q'] for d in lst]))
        R = np.vstack([np.where(np.asarray(d['Npf'], dtype=float) > 0,
                                np.log(np.maximum(np.asarray(d['Npf'], dtype=float), 1)) / n, np.nan) for d in lst])
        k = int(round(kq * n))
        rr = np.nanmean(R[:, k]) if k < R.shape[1] else np.nan
        rr1 = np.nanmean(R[:, k - 1]) if 1 <= k < R.shape[1] + 1 and k - 1 >= 0 else np.nan
        ratio = np.mean([(lambda a: a[km[i]] / a[km[i] - 1] if km[i] >= 1 and a[km[i] - 1] > 0 else np.nan)(
            np.asarray(lst[i]['Npf'], dtype=float)) for i in range(len(lst))])
        print(f"{n:>3} {len(lst):>3}  {int(np.median(km)):>2}          {kq:.4f}  {rr:>8.4f}  {rr1:>8.4f}   {ratio:.4f}", flush=True)

    # 跨 n 的 rate@kq 收敛性
    print("\n--- rate@kappa_q 随 n 收敛 (c=%.1f) ---" % c, flush=True)
    A = agg(recs, "Npf")
    for n in sorted(A):
        if n < 8:
            continue
        a = A[n]
        k = int(round(a["kq_mean"] * n))
        rr = a["rate_mean"][k] if k < len(a["rate_mean"]) else np.nan
        print(f"n={n:>3} S={a['S']:>2} kq={a['kq_mean']:.4f} k={k:>2} rate={rr:.4f}", flush=True)

    # 接触: N 在 kq 右侧的行为
    print("\n--- 接触右侧 (k>=round(kq*n)): 各 n 的最大非零 k 及 rate ---", flush=True)
    cs = contact_structure(recs, "Npf")
    for n in sorted(set(r['n'] for r in cs)):
        sub = [r for r in cs if r['n'] == n]
        km = np.array([r['kmax'] for r in sub])
        rt = np.array([r['rate_top'] for r in sub if np.isfinite(r['rate_top'])])
        kq = sub[0]['kq']
        print(f"n={n:>3} S={len(sub)} kq={kq:.4f} kq*n={kq*n:6.2f} kmax: mean={km.mean():.2f} mode={np.bincount(km - km.min()).argmax() + km.min()} range[{km.min()},{km.max()}] rate_top_mean={rt.mean():.4f}", flush=True)

    # 落盘
    out = dict(c=c, n_grid=sorted(byn.keys()), n_seeds={int(n): len(v) for n, v in sorted(byn.items())})
    os.makedirs("decycling_results/finiten", exist_ok=True)
    op = f"decycling_results/finiten/pf_spectrum_contact_c{int(c*10)}.json"
    json.dump(out, open(op, "w", encoding="utf-8"), ensure_ascii=False, indent=1)
    print("\nsaved", op, flush=True)


if __name__ == "__main__":
    main()
