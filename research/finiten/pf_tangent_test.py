"""R1056: 规范形态不等式的首次直接检验 (F26 登记规格的核心判据).

目标 (F26 规格原文):
  直接检验  H_q(kappa) <= beta^* (kappa_q - kappa)  forall kappa,
  以及      H_q(kappa_q) = 0.

输入:
  H_q(kappa): 精确谱 H_q^{(n)}(k/n) = (1/n) log N_k, 落盘 JSON (c=3 n<=26, c=4 n<=24).
  kappa_q: 用恒等式 kappa_q = 1 - theta_RS(c)  (R1056-A 新恒等式候选)
           与数据拟合值双侧对照.
  beta^*(c): 从 decycling_results/cavity/theta_rs.json 读 (仅危机点有值).

判据:
  R1: |kappa_q^{ident} - kappa_q^{fit}| = O(1/n) ?  (恒等式检验)
  R2: max_kappa [ H_q(kappa) - beta^*(kappa_q - kappa) ] <= 0 ?  (切线不等式)
  R3: H_q(kappa_q) 在有限 n 下的取值与 n-标度 (是否 -> 0)
  R4: 残差 g(kappa_q) = H_q(kappa_q) 的 n 依赖 = (L) 的缺口读数

注意 (D-75 纪律): 跨 n 比较必须等种子数; 此处逐 n 独立报告.
"""
import json
import glob
import math
import numpy as np
from collections import defaultdict

CAV = "decycling_results/cavity/theta_rs.json"


def load_spectra(c):
    out = []
    for f in sorted(glob.glob(f"decycling_results/finiten/pf_entropy_exact_n*_c{int(c*10)}_*.json")):
        d = json.load(open(f, encoding="utf-8"))
        if abs(d.get("c", -1) - c) < 1e-9:
            out.append(d)
    return out


def theta_table():
    d = json.load(open(CAV, encoding="utf-8"))
    t = {}
    for row in d["theta"]:
        t[row["c"]] = dict(theta=row.get("theta_rs"), beta_star=row.get("beta_star"),
                           crisis=row.get("crisis"))
    return t


def main():
    T = theta_table()
    print("R1056: 规范形态不等式的直接检验", flush=True)
    print("\n[表] c | theta_RS | kappa_q^{ident}=1-theta | beta^* | crisis", flush=True)
    for c in sorted(T):
        r = T[c]
        print(f"  {c:>4} | {r['theta']:.6f} | {1-r['theta']:.6f} | "
              f"{('%.3f' % r['beta_star']) if r['beta_star'] else 'None':>8} | {r['crisis']}", flush=True)

    # R1: 恒等式检验
    print("\n--- R1: kappa_q^{ident} = 1 - theta_RS  vs  数据拟合 kappa_q (逐 n) ---", flush=True)
    for c in (3.0, 4.0):
        recs = load_spectra(c)
        if not recs:
            continue
        kq_id = 1 - T[c]["theta"]
        byn = defaultdict(list)
        for d in recs:
            byn[d["n"]].append(d)
        print(f" c={c}: kappa_q^ident={kq_id:.6f}", flush=True)
        for n in sorted(byn):
            kqf = np.mean([d["kappa_q"] for d in byn[n]])
            print(f"    n={n:>3} S={len(byn[n]):>2} kappa_q^fit={kqf:.6f} diff={(kqf-kq_id):+.6f} "
                  f"n*diff={(kqf-kq_id)*n:+.4f}", flush=True)

    # R2/R3/R4: 切线不等式
    print("\n--- R2/R3/R4: H_q(kappa) <= beta^*(kappa_q - kappa) 与 H_q(kappa_q) ---", flush=True)
    for c in (4.0,):
        r = T.get(c)
        if not r or r["beta_star"] is None:
            print(f" c={c}: 无危机点或无 beta^*, 跳过 R2", flush=True)
            continue
        bs = r["beta_star"]
        kq = 1 - r["theta"]
        recs = load_spectra(c)
        byn = defaultdict(list)
        for d in recs:
            byn[d["n"]].append(d)
        print(f" c={c}: beta^*={bs:.4f} kappa_q={kq:.6f}", flush=True)
        print(f"    n | k/n     H_q       rhs=beta*(kq-k/n)   slack=rhs-Hq    H_q(kq*n)", flush=True)
        for n in sorted(byn):
            L = min(len(d["Npf"]) for d in byn[n])
            M = np.mean([np.asarray(d["Npf"], dtype=float)[:L] for d in byn[n]], axis=0)
            kqk = int(round(kq * n))
            # 逐 k 检验
            worst = None
            for k in range(1, min(L, n + 1)):
                if M[k] <= 0:
                    continue
                kap = k / n
                H = math.log(M[k]) / n
                rhs = bs * (kq - kap)
                sl = rhs - H
                if worst is None or sl < worst[0]:
                    worst = (sl, k, kap, H, rhs)
            # kappa_q 处的值
            Hq_at = math.log(M[kqk]) / n if kqk < L and M[kqk] > 0 else float("nan")
            print(f"    {n:>3} | worst slack={worst[0]:+.4f} at k={worst[1]} (k/n={worst[2]:.4f}, "
                  f"H={worst[3]:.4f}, rhs={worst[4]:.4f})   H_q(kq*n)={Hq_at:.4f} "
                  f"[N={M[kqk]:.1f}]", flush=True)

    # R3 补充: H_q(kappa_q) 的 n 标度 (c=3, 无危机但同样测接触)
    print("\n--- R3 补充: c=3 的 H_q(kappa_q*n) 与 N_{kq*n} 的 n 标度 ---", flush=True)
    recs = load_spectra(3.0)
    kq = 1 - T[3.0]["theta"]
    byn = defaultdict(list)
    for d in recs:
        byn[d["n"]].append(d)
    print(f" kappa_q={kq:.6f}", flush=True)
    for n in sorted(byn):
        if len(byn[n]) < 5:
            continue
        L = min(len(d["Npf"]) for d in byn[n])
        M = np.mean([np.asarray(d["Npf"], dtype=float)[:L] for d in byn[n]], axis=0)
        for off in (-1, 0, 1):
            k = int(round(kq * n)) + off
            if 0 <= k < L:
                v = M[k]
                print(f"    n={n:>3} k={k:>3} (k/n={k/n:.4f}) N={v:12.2f} (1/n)logN={math.log(v)/n if v>0 else float('nan'):.4f}", flush=True)


if __name__ == "__main__":
    main()
