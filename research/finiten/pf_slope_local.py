"""R1058: H_q 的局部斜率结构 (kappa_q 邻域).

用精确谱 n=26 (c=3) / n=24 (c=4) 的多种子均值, 提取:
  H_q(kappa), 数值导数, H_bin(kappa), Phi(kappa)=H_bin-H_q, Phi'(kappa).
目标: 判定斜率是否由 H_bin'(kappa_q) = log((1-kq)/kq) 给出, 或由其他普适量.
"""
import json, glob, math
import numpy as np

for c, kq, nmax in ((3.0, 0.865201, 26), (4.0, 0.787110, 24)):
    recs = [json.load(open(f, encoding="utf-8"))
            for f in sorted(glob.glob(f"decycling_results/finiten/pf_entropy_exact_n{nmax}_c{int(c*10)}_*.json"))]
    L = min(len(d["Npf"]) for d in recs)
    M = np.mean([np.asarray(d["Npf"], dtype=float)[:L] for d in recs], axis=0)
    ks, hs, ph = [], [], []
    for k in range(2, L):
        if M[k] <= 0:
            continue
        kap = k / nmax
        H = math.log(M[k]) / nmax
        Hb = -(kap * math.log(kap) + (1 - kap) * math.log(1 - kap))
        ks.append(kap); hs.append(H); ph.append(Hb - H)
    ks = np.array(ks); hs = np.array(hs); ph = np.array(ph)
    print(f"=== c={c} n={nmax} kq={kq:.4f} S={len(recs)} ===")
    print(f" Hbin'(kq) = {math.log((1-kq)/kq):+.4f}")
    print(" kappa    H_q     H_q'    Hbin'   Phi     Phi'    Hq'-Hbin'")
    for i in range(len(ks)):
        if abs(ks[i] - kq) > 0.10:
            continue
        if 0 < i < len(ks) - 1:
            dH = (hs[i + 1] - hs[i - 1]) / (ks[i + 1] - ks[i - 1])
            dPhi = (ph[i + 1] - ph[i - 1]) / (ks[i + 1] - ks[i - 1])
            dHb = math.log((1 - ks[i]) / ks[i])
            print(f" {ks[i]:.4f}  {hs[i]:.4f}  {dH:+7.3f}  {dHb:+7.3f}  {ph[i]:.4f}  {dPhi:+7.3f}  {dH-dHb:+7.3f}")
    # 在最右端 (kmax 邻域) 的斜率
    kmax = max(i for i in range(L) if M[i] > 0)
    i = len(ks) - 1
    print(f" 最右端: kmax={kmax} kmax/n={kmax/nmax:.4f} H_q={math.log(M[kmax])/nmax:+.4f}")
    # 与 c 无关性检验: 直线 H = a*(kappa - kappa0)
    print()
