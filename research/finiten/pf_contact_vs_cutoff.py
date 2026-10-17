"""R1052: 判别 "H_q(kappa_q)=0 接触" vs "基数截断" 的决定性检验.

两个竞争假设:
  H_contact: 存在 kappa_q 使 H_q(kappa_q) = 0 (最大密度处多重性次指数),
             即 N_k 的率函数在 k = kappa_q n 处归零, 且 kappa_q 与 m 无关.
  H_cutoff : N_k 的截断由 log N_k < log C(n,k) 的阈值决定 (纯熵交叉),
             即 k_max/n = z(c) 由 H_q(kappa) = log(1/kappa) 类型的方程定,
             与 kappa_q 数值接近只是巧合.

判别量:
  (a) kappa_max(n) := k_max/n 的 n -> inf 极限, 与 kappa_q 比较.
      若 kappa_max(inf) != kappa_q 且与 m/n 无关 -> H_cutoff.
  (b) N_{k_max} 的 n-标度: 若 H_contact 成立且 k_max = kappa_q n, 则
      (1/n) log N_{k_max} -> 0, 即 log N_{k_max} = o(n) 但可能 = O(n^alpha), alpha<1.
      若 k_max 由截断定, 则 log N_{k_max} = log C(n,k_max) - n*I(k_max/n),
      后者在零点附近 ~ n^(1/2) 级 -> (1/n) log N_{k_max} -> 0 但同时 k_max 漂移.
  (c) 关键: 定义 zeta(n) = k_max(n)/n. 若 zeta 稳定而 kappa_q 固定 -> 接触;
      若 zeta 随 c 变化且 != kappa_q -> 截断.

数据: 直接用落盘 JSON, 等种子数.
"""
import json
import glob
import math
import numpy as np
from collections import defaultdict


def load(c, nmin=10):
    out = []
    for f in sorted(glob.glob(f"decycling_results/finiten/pf_entropy_exact_n*_c{int(c*10)}_*.json")):
        d = json.load(open(f, encoding="utf-8"))
        if abs(d.get("c", -1) - c) < 1e-9 and d["n"] >= nmin:
            out.append(d)
    return out


def main():
    print("判别检验 (a): kappa_max(n) = k_max/n 的 n 依赖, 与 kappa_q 比较.", flush=True)
    print(f"{'c':>4} {'n':>4} {'S':>3} {'kappa_q':>8} {'kmax/n':>8} {'SD':>6} {'m/n':>7} {'logN_kmax':>10}", flush=True)
    res = {}
    for c in (3.0, 4.0):
        recs = load(c)
        byn = defaultdict(list)
        for d in recs:
            byn[d["n"]].append(d)
        for n in sorted(byn):
            lst = byn[n]
            kms, lgs = [], []
            for d in lst:
                a = np.asarray(d["Npf"], dtype=float)
                nz = np.nonzero(a > 0)[0]
                if len(nz) == 0:
                    continue
                km = int(nz[-1])
                kms.append(km / n)
                lgs.append(math.log(max(a[km], 1)))
            if not kms:
                continue
            print(f"{c:>4.0f} {n:>4} {len(kms):>3} {lst[0]['kappa_q']:>8.4f} {np.mean(kms):>8.4f} "
                  f"{np.std(kms):>6.4f} {np.mean([d['m'] for d in lst])/n:>7.4f} {np.mean(lgs):>10.3f}", flush=True)
            res[(c, n)] = (np.mean(kms), np.mean(lgs), len(kms))

    print("\n判别检验 (b): log N_kmax 相对 n 的标度 (判 alpha: logN ~ n^alpha)", flush=True)
    for c in (3.0, 4.0):
        ns = sorted(n for (cc, n) in res if cc == c and res[(cc, n)][2] >= 5)
        if len(ns) < 3:
            continue
        lg = np.array([res[(c, n)][1] for n in ns], float)
        nn = np.array(ns, float)
        # 拟合 alpha: log(lg) = alpha*log(n) + b
        A = np.vstack([np.log(nn), np.ones_like(nn)]).T
        coef, *_ = np.linalg.lstsq(A, np.log(np.maximum(lg, 1e-3)), rcond=None)
        print(f" c={c}: n={list(map(int,ns))} logN_kmax={np.round(lg,2)}", flush=True)
        print(f"        alpha={coef[0]:.4f} (拟合 log logN = alpha log n + b, b={coef[1]:.3f})", flush=True)
        print(f"        => logN_kmax/n = {np.round(lg/nn, 5)}", flush=True)

    print("\n判别检验 (c): k_max/n 是否随 c 变化 (接触假设要求 = kappa_q, 截断假设允许多值)", flush=True)
    for c in (3.0, 4.0):
        ns = sorted(n for (cc, n) in res if cc == c and res[(cc, n)][2] >= 10)
        if not ns:
            continue
        z = [res[(c, n)][0] for n in ns]
        print(f" c={c}: kappa_q={['%.4f' % 0 for _ in [0]][0]}", end="")
        recs = load(c)
        print(f" (实际 kappa_q={recs[0]['kappa_q']:.4f})  k_max/n @n={ns} = {np.round(z,4)}", flush=True)

    print("\n结构性判别 (d): N_{k_max} ~ N_{k_max-1} 的比值是否 ~ 1 (接触) 或 << 1 (截断)", flush=True)
    for c in (3.0, 4.0):
        recs = load(c, nmin=18)
        rs = []
        for d in recs:
            a = np.asarray(d["Npf"], dtype=float)
            nz = np.nonzero(a > 0)[0]
            if len(nz) == 0:
                continue
            km = int(nz[-1])
            if km >= 1 and a[km - 1] > 0:
                rs.append(a[km] / a[km - 1])
        print(f" c={c}: S={len(rs)} N_kmax/N_{'{kmax-1}'} mean={np.mean(rs):.4f} median={np.median(rs):.4f}", flush=True)


if __name__ == "__main__":
    main()
