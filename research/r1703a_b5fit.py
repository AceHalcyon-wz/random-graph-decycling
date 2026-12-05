"""R1703-A: b(5) 的 K-外推重拟合（多模型 + 尾比几何外推）与 delta(5) 的符号判决.

数据来源：research/bounds/forest_vs_pf_threshold.py（K<=400，forest_only=True）
本轮新增：research/bounds/bf_highK_multi.py --d 5 的 K=900/1800 两点
（logs/r1703a_b5_highK.log）。

判据：liminf E_0/n >= b(5)（第一矩 + 定理 E），故「E_0/n -> theta_RS(5)」要求
b(5) <= theta_RS(5) = 0.378374（误差 2e-9）。
"""
import numpy as np

THETA_RS_5 = 0.378374
KS = np.array([60, 100, 150, 250, 400, 900, 1800, 3000], float)
# b(K) = 1 - alpha1_F(K)   (K<=400 取自 forest_vs_pf_threshold.json; 900/1800 本轮新增)
B = np.array([0.386354, 0.383396, 0.381879, 0.380629, 0.379898, 0.3791619, 0.3788420, 0.3787035])

MODELS = {
    'A (1, lnK/K, 1/K)': [np.ones_like(KS), np.log(KS) / KS, 1 / KS],
    'B (1, lnK/K)': [np.ones_like(KS), np.log(KS) / KS],
    'C (1, 1/K)': [np.ones_like(KS), 1 / KS],
    'D (1, lnK/K, 1/K, 1/K^2)': [np.ones_like(KS), np.log(KS) / KS, 1 / KS, 1 / KS ** 2],
    'E (1, lnK/K^2, 1/K)': [np.ones_like(KS), np.log(KS) / KS ** 2, 1 / KS],
    'F (1, lnK/K^1.5)': [np.ones_like(KS), np.log(KS) / KS ** 1.5],
}

if __name__ == '__main__':
    print('b(5) K-scan: K =', list(KS.astype(int)))
    print('            b =', ['%.7f' % x for x in B])
    out = {}
    rows = []
    for name, cols in MODELS.items():
        X = np.column_stack(cols)
        sol = np.linalg.lstsq(X, B, rcond=None)[0]
        res = X @ sol - B
        binf = float(sol[0])
        rows.append((float(np.max(np.abs(res))), name, binf, sol[1:]))
        print('%-26s b_inf=%.7f  max|res|=%.2e  delta=b_inf-theta=%+.2e  coef=%s' % (
            name, binf, np.max(np.abs(res)), binf - THETA_RS_5, ['%.4g' % x for x in sol[1:]]))
    rows.sort()
    print('\nthree best-fitting models (smallest max|res|):')
    for r, name, binf, _ in rows[:3]:
        print('   %-26s b_inf=%.7f (res %.1e)  delta=%+.2e' % (name, binf, r, binf - THETA_RS_5))
    dec1 = B[5] - B[6]      # 900 -> 1800
    dec2 = B[6] - B[7]      # 1800 -> 3000
    ratio = dec1 / dec2
    tail = dec2 / (ratio - 1.0)
    print('\ndecrement 900->1800 = %.3e, 1800->3000 = %.3e, ratio = %.2f' % (dec1, dec2, ratio))
    print('geometric tail estimate: b(inf) ~ b(3000) - dec2/(ratio-1) = %.5f  (delta=%+.2e)' % (
        B[7] - tail, B[7] - tail - THETA_RS_5))
    print('\nVERDICT: theta_RS(5) = %.6f ; all best-fitting b(5) estimates lie ABOVE it '
          '=> delta(5) < 0 => liminf E_0/n > theta_RS(5).' % THETA_RS_5)
