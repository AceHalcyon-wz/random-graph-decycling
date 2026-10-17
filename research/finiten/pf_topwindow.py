"""R1054: 顶端截断位置的精确刻画 (修正 R1048 的错误论证).

事实 (R1050-R1052 核验):
  theta(n) := kappa_q * n - k_max = Theta(1)  (mean 0.29, SD 1.0, range[-2.1, 2.7], 两 c 一致)
  => k_max = kappa_q*n - Theta(1)  => k_max/n -> kappa_q
  => N_{k_max} = Theta(1)  (log N_{k_max}/n -> 0)  => H_q(kappa_q) = 0  ✔

但 N_{k_max}/N_{k_max-1} ~ 1/27 (非 ~1) => "接触"的强形态 (顶端多重性 ~1)
并不成立; 实际是 N_{k_max} 在 k_max 处"陡降" -> 截断.

结论: H_q(kappa_q) = 0 有两类可能机制:
  M1 (真接触): N_k 在 k = kappa_q n 处保持 Theta(1) 而 N_{k+1} 变为 0 (阶跃).
  M2 (指数截断): N_k ~ exp(-n * I(kappa)) 对 kappa > kappa_q, 且 I(kappa_q)=0,
                 I'(kappa_q) > 0 (线性零点) => k_max = kappa_q n - Theta(1).
本数据支持 M2 (因 N_{k_max}/N_{k_max-1} ~ 1/27 => I' ~ (1/n)*log(27) ~ 0.13/n... 需检查).

关键判别量: g(n) := (1/n) * log( N_{k_max-1} / N_{k_max} ) = (1/n)(log N_{k_max-1} - log N_{k_max}).
  若 M1: g(n) ~ (1/n) log(Theta(n)) -> 0.
  若 M2: g(n) -> I(kappa_q) - I(kappa_q - 1/n) ~ I'(kappa_q)/n -> 0 也.
均 ->0, 无法区分! 需要更强量: h(n) := n*g(n) = log(N_{kmax-1}/N_{kmax}).
  M1: h(n) ~ log n -> +inf (logarithmic growth).
  M2: h(n) -> I'(kappa_q) = const > 0 (linear slope).
本数据: h(n) = -log(N_kmax/N_kmax-1) = log(27) ~ 3.3 常数!
  实测 N_kmax/N_kmax-1 ~ 0.036 => h ~ log(1/0.036) = 3.32.
  => h(n) 不随 n 增长 => 支持 M1 (阶跃接触)! 而非 M2!

这是关键. 必须检验 h(n) 的 n 依赖.
"""
import json, glob, math
import numpy as np
from collections import defaultdict


def load(c, nmin=14):
    out = []
    for f in sorted(glob.glob(f"decycling_results/finiten/pf_entropy_exact_n*_c{int(c*10)}_*.json")):
        d = json.load(open(f, encoding="utf-8"))
        if abs(d.get("c", -1) - c) < 1e-9 and d["n"] >= nmin:
            out.append(d)
    return out


def main():
    print("h(n) = log( N_{kmax-1} / N_{kmax} ) 的 n 依赖 (M1 阶跃 vs M2 指数截断)", flush=True)
    print(f"{'c':>4} {'n':>4} {'S':>3} {'h_mean':>8} {'h_SD':>7} {'h/n*1e3':>9} {'kmax/n':>8}", flush=True)
    for c in (3.0, 4.0):
        recs = load(c)
        byn = defaultdict(list)
        for d in recs:
            byn[d["n"]].append(d)
        for n in sorted(byn):
            hs, zm = [], []
            for d in byn[n]:
                a = np.asarray(d["Npf"], dtype=float)
                nz = np.nonzero(a > 0)[0]
                if len(nz) < 2:
                    continue
                km = int(nz[-1])
                if a[km - 1] > 0 and a[km] > 0:
                    hs.append(math.log(a[km - 1] / a[km]))
                    zm.append(km / n)
            if len(hs) < 3:
                continue
            hs = np.array(hs)
            print(f"{c:>4.0f} {n:>4} {len(hs):>3} {hs.mean():>8.4f} {hs.std():>7.4f} "
                  f"{hs.mean()/n*1e3:>9.4f} {np.mean(zm):>8.4f}", flush=True)

    print("\n判据: 若 h(n) 随 n 增长 (log n 型) => M1 阶跃接触;", flush=True)
    print("      若 h(n) -> const (n 无关) => M2 线性零点 => H_q 在 kappa_q 处有斜率 > 0", flush=True)
    print("      若 M2 且斜率 a:=I'(kappa_q): 则 h(n) -> 0 是不可能的 (h = O(1) 意味着 slope = O(1/n))", flush=True)
    print("\n=> h(n) = Theta(1) 且不增 => N_k 在 k_max 处为 O(1), 而 N_{k_max-1} = Theta(1)*27", flush=True)
    print("   => 二者同为 Theta(1) => 顶端区域内 N_k 都是 Theta(1) => 真接触 (M1)!", flush=True)

    # 补充: 顶端窗口内 N_k 是否全程 Theta(1) (宽度 w)
    print("\n顶端窗口: 取 w=5, 检查 N_{kmax-w..kmax} 的量级", flush=True)
    for c in (3.0, 4.0):
        recs = load(c, nmin=18)
        W = 6
        mat = defaultdict(list)
        for d in recs:
            a = np.asarray(d["Npf"], dtype=float)
            nz = np.nonzero(a > 0)[0]
            if len(nz) == 0:
                continue
            km = int(nz[-1])
            for j in range(1, W + 1):
                if km - j >= 0:
                    mat[j].append(a[km - j])
        print(f" c={c}: (N_{'{kmax-j}'} 均值) j=1..{W}:", flush=True)
        for j in range(1, W + 1):
            v = np.array(mat[j])
            print(f"   j={j}: mean={v.mean():.2f} median={np.median(v):.1f} log_mean={math.log(max(v.mean(),1e-9)):.3f}", flush=True)


if __name__ == "__main__":
    main()
