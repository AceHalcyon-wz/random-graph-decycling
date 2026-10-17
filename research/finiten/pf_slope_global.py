"""R1057: (U) 切线不等式的全局检验 + 线性零点斜率的定量标定.

R1056/R1057 结论:
  H_q(kappa) 在 kappa_q 处是 LINEAR ZERO:
    H_q(kappa_q) = 0,  dH_q/dkappa|_{kappa_q^-} = -a,  a ~ 2-3 (c=3/4)
  实测: n*H_q^{(n)}(kappa_q n) = 3.4+-1.5 (c=4), 2.3-6.8 (c=3) => a*theta = Theta(1).

  => 切线不等式 H_q(kappa) <= beta^*(kappa_q - kappa):
     头部 (kappa -> kappa_q): 需 a <= beta^*, 实测 a~2.7, beta^*(4)=23.1 => 余量 8x
     尾部 (kappa -> 0): H_q(0) = H_bin(0) - Phi(0); 需 0 <= beta^* kappa_q 平凡成立

  唯一可能违反处: kappa 使 H_q(kappa) 的切线斜率 > beta^* 之处.
  => 检验: sup_kappa [ (H_q(kappa_q) - H_q(kappa))/(kappa_q - kappa) ] <= beta^*
     即 H_q 的"平均斜率" <= beta^*.

本脚本: 用精确谱(有限 n)计算上式的有限 n 版本, 逐 n 报告 sup 斜率.
  有限 n 版本: slope_n(kappa) = (H_n(kappa_q) - H_n(kappa))/(kappa_q - kappa)
  注意 H_n(kappa_q) 用 k = round(kappa_q n) 且须 n*H ~ O(1) (因 O(1/n) 位移).
  更稳健: 用右端点 k_max/n 作为 kappa 的上界 (H_n 的定义域).
"""
import json
import glob
import math
import numpy as np
from collections import defaultdict

CAV = "decycling_results/cavity/theta_rs.json"


def load(c):
    out = []
    for f in sorted(glob.glob(f"decycling_results/finiten/pf_entropy_exact_n*_c{int(c*10)}_*.json")):
        d = json.load(open(f, encoding="utf-8"))
        if abs(d.get("c", -1) - c) < 1e-9:
            out.append(d)
    return out


def thetas():
    d = json.load(open(CAV, encoding="utf-8"))
    return {r["c"]: (r["theta_rs"], r["beta_star"], r["crisis"]) for r in d["theta"]}


def main():
    T = thetas()
    print("R1057: (U) 切线不等式的全局检验", flush=True)
    for c in (3.0, 4.0):
        th, bs, cr = T[c]
        kq = 1 - th
        recs = load(c)
        byn = defaultdict(list)
        for d in recs:
            byn[d["n"]].append(d)
        print(f"\n=== c={c}: theta_RS={th:.6f} kappa_q={kq:.6f} beta^*={bs} crisis={cr} ===", flush=True)
        if bs is None:
            print("  (无危机点: 切线不等式不需要 beta^* 形式; 报告 H_q 形状)", flush=True)
        print(" n  S | kappa_lo  H_lo    kappa_hi  H_hi   SupSlope  vs beta^*", flush=True)
        for n in sorted(byn):
            if len(byn[n]) < 5:
                continue
            L = min(len(d["Npf"]) for d in byn[n])
            M = np.mean([np.asarray(d["Npf"], dtype=float)[:L] for d in byn[n]], axis=0)
            kmax = max((i for i in range(L) if M[i] > 0), default=-1)
            kh = kmax / n
            Hh = math.log(M[kmax]) / n
            # 扫描下方所有 kappas, 计算 slope = (Hh - H(k))/(kh - k/n)
            best = None
            for k in range(1, kmax):
                if M[k] <= 0:
                    continue
                kl = k / n
                Hl = math.log(M[k]) / n
                if kh - kl < 1e-9:
                    continue
                sl = (Hh - Hl) / (kh - kl)
                if best is None or sl > best[0]:
                    best = (sl, kl, Hl)
            verdict = ""
            if bs is not None:
                verdict = "OK" if best[0] <= bs else f"VIOLATE by {best[0]-bs:+.3f}"
            print(f" {n:>3} {len(byn[n]):>2} | {best[1]:.4f} {best[2]:.4f} | {kh:.4f} {Hh:.4f} | "
                  f"{best[0]:8.4f}   {('%.2f' % bs) if bs else '--':>6}  {verdict}", flush=True)

    # 线性零点斜率标定
    print("\n--- 线性零点斜率标定: a := lim_{kappa->kappa_q^-} (H_q(kappa_q)-H_q(kappa))/(kappa_q-kappa) ---", flush=True)
    for c in (3.0, 4.0):
        th, bs, cr = T[c]
        kq = 1 - th
        recs = load(c)
        byn = defaultdict(list)
        for d in recs:
            byn[d["n"]].append(d)
        print(f"\n c={c} kappa_q={kq:.6f}", flush=True)
        for n in sorted(byn):
            if len(byn[n]) < 5:
                continue
            L = min(len(d["Npf"]) for d in byn[n])
            M = np.mean([np.asarray(d["Npf"], dtype=float)[:L] for d in byn[n]], axis=0)
            kmax = max((i for i in range(L) if M[i] > 0), default=-1)
            # 用右端点 (H=0 的近似位置) 作为零点, 拟合 kappa in [kq-0.1, kmax/n]
            ks, hs = [], []
            for k in range(max(1, int((kq - 0.12) * n)), kmax + 1):
                if M[k] > 0:
                    ks.append(k / n)
                    hs.append(math.log(M[k]) / n)
            if len(ks) >= 4:
                ks = np.array(ks); hs = np.array(hs)
                # 线性拟合局部 5 点
                sel = slice(max(0, len(ks) - 6), len(ks))
                coef = np.polyfit(ks[sel], hs[sel], 1)
                print(f"   n={n:>3}: 局部斜率(末6点)={coef[0]:+.3f} 零点外推 kappa0={-coef[1]/coef[0]:.4f} "
                      f"(vs kappa_q={kq:.4f}, kmax/n={kmax/n:.4f})", flush=True)


if __name__ == "__main__":
    main()
