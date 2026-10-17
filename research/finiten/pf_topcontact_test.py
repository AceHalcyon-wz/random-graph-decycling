"""R1050-B: 顶端接触假设的样本量控制检验 (修正 D-75 式错误).

关键事实 (pf_spectrum_contact 输出):
  c=3: kappa_q*n = 0.8652n; 观测 kmax(n): 15.33(18), 17.17(20), 18.60(22), 20.40(24), 20.67(25), 23.00(26)
       -> kmax/n: 0.852, 0.858, 0.845, 0.850, 0.827, 0.885  ≈ kappa_q = 0.8652  (!!)
  c=4: kappa_q*n = 0.7871n; 观测 kmax(n): 13.70(18), 15.55(20), 17.10(22), 18.60(24)
       -> kmax/n: 0.761, 0.778, 0.777, 0.775  ≈ kappa_q = 0.7871  (!!)

结论方向: k_max/n 收敛到 kappa_q, 而非停滞。这不是"接触", 而是
  "N_k 在 k ≈ kappa_q n 被截断, 且截断位置与 kappa_q 同标度"。
必须与"随机子集"零假设对照, 判定 k_max 是否超出纯基数约束 (k <= m) 所能解释的范围。

检验设计 (硬性: 等种子数):
  H0: 条件于样例图 (n,m), 大小为 k 的顶点子集是伪森林的概率 ~ p_k, 与 k/n 无关;
      则 k_max 的分布由 N_k 的单调性 + 有限样本决定。
  更直接的零假设: 取 |A| = ceil(kappa_q n) + delta, 比较观测 N_A 与
      纯随机图同规模下"预期可达 A 的最大规模"。
  实操检验: 对同一 (n,c), 用等种子数 S 计算
       ratio(k) = N_k^obs / C(n,k)    (可行子集占全部 k-子集的比例)
  若 kappa_q 附近 ratio 未急剧衰减到 ~C(n,k)^{-1} 量级, 则 k_max 由基数支配,
  与 kappa_q 的"接触"只是巧合。
"""
import json
import glob
import math
import numpy as np
from collections import defaultdict


def load(c):
    pat = f"decycling_results/finiten/pf_entropy_exact_n*_c{int(c*10)}_*.json"
    out = []
    for f in sorted(glob.glob(pat)):
        d = json.load(open(f, encoding="utf-8"))
        if abs(d.get("c", -1) - c) < 1e-9:
            out.append(d)
    return out


def main():
    for c, name in [(3.0, "c=3"), (4.0, "c=4")]:
        recs = load(c)
        byn = defaultdict(list)
        for d in recs:
            byn[d["n"]].append(d)
        print(f"\n===== {name} =====", flush=True)
        print("n   S   kq    kmax/SD      kmax/n   kq     |  k=kmax  N_k   C(n,k)  ratio(N/C)", flush=True)
        for n in sorted(byn):
            lst = byn[n]
            km = np.array([int(np.max(np.nonzero(np.asarray(d['Npf'], dtype=float))[0]))
                           for d in lst if np.any(np.asarray(d['Npf'], dtype=float) > 0)])
            if len(km) == 0:
                continue
            kq = lst[0]["kappa_q"]
            kbar = int(round(np.median(km)))
            # 在 kbar 处的统计
            Nk = np.array([np.asarray(d['Npf'], dtype=float)[kbar] if kbar < len(d['Npf']) else 0.0 for d in lst])
            Cnk = math.comb(n, kbar) if kbar <= n else 0
            ratio = (Nk.mean() / Cnk) if Cnk > 0 else 0.0
            print(f"{n:>3} {len(lst):>3}  {kq:.4f}  {km.mean():6.2f}/{km.std():.2f}  {km.mean()/n:.4f}  {kq:.4f} | {kbar:>2}  {Nk.mean():10.1f}  {Cnk:12.0f}  {ratio:.3e}", flush=True)

        # 关键检验: 是否存在 k 使 ratio 单调降到 0 (真正的"接触")  vs  被基数截断
        print(f"\n  [{name}] ratio(k)=N_k/C(n,k) 剖面 (等种子, n=最大可用):", flush=True)
        nmax = max(byn)
        lst = byn[nmax]
        L = min(len(d['Npf']) for d in lst)
        M = np.vstack([np.asarray(d['Npf'], dtype=float)[:L] for d in lst]).mean(axis=0)
        print(f"  n={nmax} S={len(lst)} kq*n={lst[0]['kappa_q']*nmax:.2f}", flush=True)
        for k in range(max(0, L - 12), L):
            Cnk = math.comb(nmax, k) if k <= nmax else 0
            r = M[k] / Cnk if Cnk > 0 else 0.0
            print(f"    k={k:>3} ({k/nmax:.3f})  N_k={M[k]:12.2f}  C={Cnk:12.0f}  ratio={r:.4e}", flush=True)


if __name__ == "__main__":
    main()
