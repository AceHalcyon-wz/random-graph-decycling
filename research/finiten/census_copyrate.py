# -*- coding: utf-8 -*-
"""R725 拷贝繁殖率 R(x)=f_A(x)/f(x)：密度上界 ⟺ 均匀拷贝次临界（Doeblin minorization 的 drift 半支）。

把 measure map T = T_A(拷贝, S<=1) + T_B(耗尽, S>1) 分解，平稳密度满足
    f(x) = R(x)·f(x) + f_B(x),   R(x)=f_A(x)/f(x) = 局部拷贝繁殖率
⟹  f(x) = f_B(x)/(1-R(x))。
故 f 有界 ⟺ sup_x R(x) < 1（均匀拷贝次临界）+ f_B 有界（卷积抹平，R722 正性的对偶）。
本脚本数值核验: (i) f 是否平坦有界（无幂律奇异，去 D-34 浮点原子）; (ii) sup R(x) 是否 <1。
用法: python research/finiten/census_copyrate.py [c] [N] [seeds]
"""
import sys, json
import numpy as np
sys.path.insert(0, r"D:/Users/15272/Desktop/AI4MATH")
from decycling.paths import out as out_path
from research.finiten.delta_popdyn_lyapunov import draw_inputs, delta_step, seg_max, seg_sum


def density_singularity_exponent(pos, ceiling):
    """估计天花板处奇异指数 f ~ gap^{-alpha}（去浮点原子后）。"""
    gap = ceiling - pos
    gap = gap[gap > 1e-9]
    if gap.size < 100:
        return None, None
    lg = np.log10(gap)
    lo = np.floor(lg.min() * 2) / 2
    bins = np.arange(lo, -0.2, 0.5)
    cnt, ed = np.histogram(lg, bins=bins)
    centers = (ed[:-1] + ed[1:]) / 2
    widths = 10 ** (ed[1:]) - 10 ** (ed[:-1])
    dens = cnt / (len(pos) * widths)
    valid = cnt > 0
    if valid.sum() < 3:
        return None, None
    lx = np.log(10 ** centers[valid])
    ly = np.log(dens[valid])
    slope, _ = np.polyfit(lx, ly, 1)
    return -slope, dens


def one_seed(c, N, seed):
    rng = np.random.default_rng(seed)
    d = rng.uniform(-1.0, 1.0, N)
    for _ in range(3000):
        flat, starts, K = draw_inputs(rng, N, c)
        d = delta_step(d, flat, starts, K, N)
    d = np.clip(d, -5.0, 0.5)
    # 一步: 记录输出 + 分支
    flat, starts, K = draw_inputs(rng, N, c)
    dp = np.maximum(d[flat], 0.0)
    S = seg_sum(dp, K, starts, N)
    dnew = delta_step(d, flat, starts, K, N)
    branchA = (S <= 1.0)
    # 去浮点原子
    good = ~np.isclose(dnew, 0.5, atol=1e-12)
    pos = dnew[good]
    pos = pos[pos > 0.0]
    A = branchA[good][dnew[good] > 0.0]
    # 奇异指数
    alpha, _ = density_singularity_exponent(pos, pos.max())
    # 拷贝率 R(x): 等质量分位箱
    B = 400
    hist_f, ed = np.histogram(pos, bins=B, range=(0.0, pos.max()))
    hist_A, _ = np.histogram(pos[A], bins=B, range=(0.0, pos.max()))
    x = (ed[:-1] + ed[1:]) / 2
    R = np.where(hist_f > 20, hist_A / hist_f, np.nan)
    sup_R = float(np.nanmax(R))
    sup_R_at = float(x[int(np.nanargmax(R))])
    # 近天花板 R (末 10%)
    tail_R = R[int(0.9 * B):]
    tail_R = tail_R[~np.isnan(tail_R)]
    R_ceiling = float(tail_R.max()) if tail_R.size else float('nan')
    return {
        "alpha": alpha, "sup_R": sup_R, "sup_R_at": sup_R_at,
        "R_ceiling": R_ceiling, "copy_mass": float(A.mean()),
        "frac_neg": float((d <= 0.0).mean()), "ceiling": float(pos.max()),
    }


def main():
    c = float(sys.argv[1]) if len(sys.argv) > 1 else 3.0
    N = int(sys.argv[2]) if len(sys.argv) > 2 else (1 << 18)
    seeds = [int(x) for x in sys.argv[3:]] or [0, 1, 2]
    res = {"c": c, "N": N, "seeds": {}}
    print(f"c={c} N={N}: seed | alpha(奇异指数) | sup_R | R@ceiling | copy_mass | frac_neg")
    for s in seeds:
        r = one_seed(c, N, s)
        res["seeds"][str(s)] = r
        print(f"  {s} | {r['alpha'] if r['alpha'] is not None else float('nan'):+.3f} | "
              f"{r['sup_R']:.3f} | {r['R_ceiling']:.3f} | {r['copy_mass']:.3f} | {r['frac_neg']:.3f}")
    alphas = [r['alpha'] for r in res['seeds'].values() if r['alpha'] is not None]
    sups = [r['sup_R'] for r in res['seeds'].values()]
    print(f"\n  平均奇异指数 alpha={np.mean(alphas):+.3f} (0=有界, 无幂律奇异)")
    print(f"  sup_R 跨种子: max={max(sups):.3f} (<1 即均匀拷贝次临界)")
    p = out_path("finiten", "census_copyrate.json")
    with open(p, "w") as f:
        json.dump(res, f, indent=1)
    print("->", p)


if __name__ == "__main__":
    main()
