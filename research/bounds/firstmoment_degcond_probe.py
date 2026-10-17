# -*- coding: utf-8 -*-
"""第十三轮 · R13-E: 度序列条件化探针 (定理 F 之后的下一层条件化).

## 假设与方法

定理 F 只条件化了总边数 m (G(n,m)); G(n,m) 内部仍对**度剖面**退火.
诱导森林在低度数顶点上更容易, 故退火期望可能被"偏斜度剖面"的非典型图
主导 —— 若是, 则进一步条件化到典型度剖面可再降指数率, 把下界
1-alpha_m 抬升到 1-alpha_d (cf. 独立集问题中度条件化对二阶矩的作用).

三层对照 (全部精确计算, 无采样误差; 仅剖面抽样引入蒙特卡洛):
  M(n)    = E_{G(n,m)}[X_k]                          (解析公式, 完全退火)
  M_CM(n) = E_d[ E_CM[X_k | d] ],  d ~ G(n,m) 度律    (CM 口径的退火)
  Q(n)    = E_CM[X_k | d_typ]                        (淬火典型剖面)

判据: gamma = log(M_CM / Q)/n.  gamma -> 正常数 => 条件化有 Theta(n) 增益
(下一步做全变分求 alpha_d); gamma -> 0 => 无增益 (记录负面结果).

## 数学 (全部可独立复算)

引理 T' (treesum_identity.py 暴力钉死): 对 s >= 2,
    sum_{T on V} prod_v (d_v)_{g_v} = (prod_v d_v) * (M)_{s-2},  M = sum(d_v - 1);
s = 1 (孤立点): 权 = 1.

配置模型概率 (推导见模块 docstring 尾注):
    P(G[S] = F | d) = [prod_{i in S}(d_i)_{g_i}]
                      * C(2m - D_S, D_S - 2j) * (D_S - 2j)!
                      * (2m - 2D_S + 2j - 1)!! / (2m - 1)!!,
  j = |E(F)|, D_S = sum_{i in S} d_i.

按 S 的度剖面 v = (v_q) 归并 (指数公式, 类标号 EGF):
    E[X_k | d] = sum_v [prod_q C(n_q, v_q)] * sum_t PS_t(v) * R(D_v, k - t),
    PS_t(v) = (prod_q v_q!) * [x^v] B(x)^t / t!,
    B(x) = sum over 块组成 beta (s>=2, b_0=0): (prod_q q^{b_q}) (M_beta)_{s-2}
           + sum_q x_q                        (单点块, 权 1).

## 用法
    python research/bounds/firstmoment_degcond_probe.py          # 验证 + 探针
"""
import itertools
import os
import sys
from math import comb, factorial, lgamma, log, exp

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))

from decycling import forestcount as FC  # noqa: E402


# ----------------------------------------------------------------------------
# 基础: 对数域组合函数
# ----------------------------------------------------------------------------

def log_binom(nn, kk):
    if kk < 0 or kk > nn:
        return -np.inf
    return lgamma(nn + 1) - lgamma(kk + 1) - lgamma(nn - kk + 1)


def log_dfact(even_n):
    """ln((even_n - 1)!!);  even_n = 0 -> 0.  用 n! = (n-1)!! 2^{n/2} (n/2)!."""
    if even_n < 0:
        raise ValueError
    if even_n == 0:
        return 0.0
    h = even_n // 2
    return lgamma(even_n + 1) - lgamma(h + 1) - h * log(2.0)


def log_R(D_S, j, two_m):
    """ln R = ln[ C(2m-D_S, D_S-2j)(D_S-2j)!(2m-2D_S+2j-1)!! / (2m-1)!! ]."""
    r = D_S - 2 * j
    rest = two_m - 2 * D_S + 2 * j
    if r < 0 or r > two_m - D_S or rest < 0:
        return -np.inf
    return (log_binom(two_m - D_S, r) + lgamma(r + 1) + log_dfact(rest)
            - log_dfact(two_m))


def falling(d, g):
    if g < 0 or g > d:
        return 0
    return factorial(d) // factorial(d - g)


# ----------------------------------------------------------------------------
# 验证 1: 引理 T' 的下降阶乘形式 (含低度边界)
# ----------------------------------------------------------------------------

def brute_tree_sum_ff(degs):
    """暴力: sum_T prod (d_v)_{g_v}, 用 Prüfer 枚举 (小 s)."""
    s = len(degs)
    if s == 1:
        return 1.0
    total = 0
    for seq in itertools.product(range(s), repeat=s - 2):
        cnt = np.zeros(s, dtype=int)
        for x in seq:
            cnt[x] += 1
        g = cnt + 1
        w = 1
        for v in range(s):
            w *= falling(int(degs[v]), int(g[v]))
        total += w
    return float(total)


def closed_tree_sum_ff(degs):
    """闭式: (prod d_v) * (M)_{s-2};  s=1 -> 1."""
    s = len(degs)
    if s == 1:
        return 1.0
    prod_d = 1
    for x in degs:
        prod_d *= x
    M = sum(x - 1 for x in degs)
    if M < s - 2:
        return 0.0
    return float(prod_d * falling(M, s - 2))


# ----------------------------------------------------------------------------
# 验证 2: 集合分拆机械 vs Bell 暴力枚举
# ----------------------------------------------------------------------------

def brute_PS(deg_assignment, k):
    """按块数 t 返回 {t: sum_partitions prod blockweight}.

    blockweight(C) = prod_{v in C} d_v * (M_C)_{|C|-2}  (|C|>=2, b 内无 0 度点
    自动由 prod d -> 0 处理); |C| = 1 -> 1.
    deg_assignment: dict v -> d_v for v in range(k).
    """
    # 枚举集合分拆 (递归生成 Bell 树)
    results = {}

    def gen(i, blocks):
        if i == k:
            t = len(blocks)
            w = 1.0
            for bl in blocks:
                s = len(bl)
                if s == 1:
                    continue
                prod_d = 1
                for v in bl:
                    prod_d *= deg_assignment[v]
                M = sum(deg_assignment[v] - 1 for v in bl)
                w *= prod_d * falling(M, s - 2) if M >= s - 2 else 0.0
                if w == 0:
                    break
            results[t] = results.get(t, 0.0) + w
            return
        # 放入已有块
        for bl in blocks:
            bl.append(i)
            gen(i + 1, blocks)
            bl.pop()
        # 新块
        blocks.append([i])
        gen(i + 1, blocks)
        blocks.pop()

    gen(0, [])
    return results


def lumped_PS(deg_assignment, k):
    """与 brute_PS 相同的量, 走类归并 EGF 路径 (与主计算同一机械)."""
    # 度 -> 类
    classes = sorted(set(deg_assignment.values()))
    q_of = {d: i for i, d in enumerate(classes)}
    caps = [sum(1 for v in deg_assignment if deg_assignment[v] == d)
            for d in classes]
    v_target = [sum(1 for v in deg_assignment if deg_assignment[v] == d)
                for d in classes]
    powers = _block_powers(caps, classes, k)
    # 对唯一的目标剖面 v_target, 各 t 的 [x^v]B^t
    out = {}
    box, strides, expo = _grid(caps)
    idx = _flat(v_target, strides)
    for t, (A, scale) in powers.items():
        c = A[idx]
        if c > 0:
            # PS_t = prod v_q! * [x^v] B^t / t!
            pf = 1.0
            for x in v_target:
                pf *= factorial(x)
            out[t] = pf * c * exp(scale) / factorial(t)
    return out


def _grid(caps):
    """混合基编码: expo 数组 + strides + box 大小."""
    strides = [0] * len(caps)
    acc = 1
    for i in range(len(caps) - 1, -1, -1):
        strides[i] = acc
        acc *= caps[i] + 1
    box = acc
    expo = np.indices([c + 1 for c in caps]).reshape(len(caps), -1).T
    return box, strides, expo


def _flat(v, strides):
    return sum(v[i] * strides[i] for i in range(len(v)))


def _block_powers(caps, classes, k):
    """返回 {t: (dense B^t (线性空间, 已按最大值定标), log scale)}.

    只保留落在 box 内的指数 (最终 sum 只用 v <= caps)。
    """
    box, strides, expo = _grid(caps)
    Qn = len(caps)
    flat = (expo * np.array(strides)).sum(axis=1)
    # ---- 枚举块组成 ----
    # 权 = f(beta) / prod_q b_q!  (EGF 系数; 首版漏除 b_q!, 被验证 2 抓出:
    # t=1 恰好高 k! 倍, 验证 3 的 z=129 亦由此而来)
    blocks = []  # (bvec, weight, delta_flat)
    def rec(i, b, size, M):
        if size > k:
            return
        if i == Qn:
            if size == 0:
                return
            if size == 1:
                w = 1.0
            else:
                w = 1.0
                for jj in range(Qn):
                    if b[jj] and classes[jj] == 0:
                        w = 0.0
                        break
                    w *= classes[jj] ** b[jj]
                if w > 0:
                    if M < size - 2:
                        w = 0.0
                    else:
                        w *= float(falling(M, size - 2))
            if w > 0:
                # 除以 prod b_q!
                denom = 1.0
                for jj in range(Qn):
                    if b[jj]:
                        denom *= factorial(b[jj])
                delta = sum(b[jj] * strides[jj] for jj in range(Qn))
                blocks.append((tuple(b), w / denom, delta))
            return
        cap_here = caps[i]
        for x in range(cap_here + 1):
            b[i] = x
            rec(i + 1, b, size + x, M + x * (classes[i] - 1))
        b[i] = 0
    rec(0, [0] * Qn, 0, 0)

    # ---- 迭代卷积: A_t = A_{t-1} 卷 B (box 截断) ----
    capv = np.array(caps)
    powers = {}
    A = np.zeros(box)
    A[0] = 1.0            # B^0 = 1
    scale0 = 0.0
    powers[0] = (A.copy(), scale0)
    cur = A
    cur_scale = 0.0
    for t in range(1, k + 1):
        new = np.zeros(box)
        nz = np.nonzero(cur)[0]
        if nz.size == 0:
            break
        for (bvec, w, delta) in blocks:
            # valid: expo + bvec <= caps
            # 快速判据: 逐类比较 (向量化)
            ok = np.ones(box, dtype=bool)
            for jj in range(Qn):
                if bvec[jj]:
                    ok &= expo[:, jj] <= caps[jj] - bvec[jj]
            idxs = np.nonzero(ok)[0]
            if idxs.size:
                contrib = cur[idxs] * w
                tgt = flat[idxs] + delta
                np.add.at(new, tgt, contrib)
        mx = new.max()
        if mx == 0:
            break
        cur_scale = cur_scale + log(mx)
        cur = new / mx
        powers[t] = (cur.copy(), cur_scale)
    return powers


# ----------------------------------------------------------------------------
# 主计算: E[X_k | d] (淬火, 精确)
# ----------------------------------------------------------------------------

def E_X_quenched(d, n, k):
    """E[X_k | d] over CM(d) 均匀配对.  d: 长度 n 的度序列 (sum = 2m)."""
    two_m = sum(d)
    m = two_m // 2
    classes = sorted(set(d))
    caps = [sum(1 for x in d if x == q) for q in classes]
    powers = _block_powers(caps, classes, k)
    box, strides, expo = _grid(caps)
    Qn = len(caps)
    # 全部子剖面 v (Σv = k)
    tot = expo.sum(axis=1)
    sel = np.nonzero(tot == k)[0]
    terms = []
    # 预取 C(n_q, v_q) 与 v_q! 与 D_v
    for i_v in sel:
        v = expo[i_v]
        if any(v[jj] > caps[jj] for jj in range(Qn)):
            continue
        D_v = int((v * np.array(classes)).sum())
        lC = sum(log_binom(caps[jj], int(v[jj])) for jj in range(Qn))
        lvf = sum(lgamma(int(v[jj]) + 1) for jj in range(Qn))
        for t, (A, scale) in powers.items():
            c = A[i_v]
            if c <= 0:
                continue
            j = k - t
            lr = log_R(D_v, j, two_m)
            if lr == -np.inf:
                continue
            terms.append(lC + lvf + log(c) + scale - lgamma(t + 1) + lr)
    if not terms:
        return 0.0, 0
    arr = np.array(terms)
    mx = arr.max()
    return float(exp(mx + np.log(np.exp(arr - mx).sum()))), len(terms)


def E_X_annealed_Gnm(n, m, k):
    """E_{G(n,m)}[X_k] (解析, 与 forestcount.exponent_gm 同式)."""
    N = n * (n - 1) // 2
    K2 = k * (k - 1) // 2
    a = FC.log_A_coeffs(k, FC.log_tau(k))
    terms = []
    for t in range(1, k + 1):
        j = k - t
        if not np.isfinite(a[t]):
            continue
        terms.append(a[t] + log_binom(N - K2, m - j) - log_binom(N, m))
    arr = np.array(terms)
    mx = arr.max()
    val = log_binom(n, k) + lgamma(k + 1) + mx + log(np.exp(arr - mx).sum())
    return float(exp(val))


# ----------------------------------------------------------------------------
# 验证 3: P(G[S]=F|d) 公式 vs 配对蒙特卡洛
# ----------------------------------------------------------------------------

def mc_pairing_forest(d, S, n_pairs=200_000, seed=0):
    """MC: 均匀配对下 G[S] 为森林的概率 (CM 多图; 简单性不设条件)."""
    rng = np.random.default_rng(seed)
    stubs = np.repeat(np.arange(len(d)), np.asarray(d))
    two_m = len(stubs)
    Sset = set(S)
    hits = 0
    for _ in range(n_pairs):
        perm = rng.permutation(two_m)
        pairs = perm.reshape(-1, 2)
        # G[S] 的边
        inS = np.array([(stubs[pairs[i, 0]] in Sset) and (stubs[pairs[i, 1]] in Sset)
                        for i in range(pairs.shape[0])])
        # 检查 S 内部子图无环: 用并查集
        parent = {v: v for v in Sset}

        def find(x):
            while parent[x] != x:
                parent[x] = parent[parent[x]]
                x = parent[x]
            return x

        acyclic = True
        n_edges_S = 0
        for i in np.nonzero(inS)[0]:
            u, w = int(stubs[pairs[i, 0]]), int(stubs[pairs[i, 1]])
            ru, rw = find(u), find(w)
            n_edges_S += 1
            if ru == rw:
                acyclic = False
                break
            parent[ru] = rw
        # 森林还需: 无重边/自环 (多图口径下重边 = 环): 上面逐边并查已把重边
        # 判为环 (第二次连同样两点时 ru==rw) — 自环: u==w 时 ru==rw 立即判环 ✓
        if acyclic:
            hits += 1
    return hits / n_pairs


def formula_forest_prob(d, S):
    """公式: P(G[S] 森林 | d) = sum_F P(G[S]=F|d) (经分拆机械)."""
    deg_assign = {v: d[v] for v in S}
    k = len(S)
    ps = lumped_PS(deg_assign, k)
    two_m = sum(d)
    D_S = sum(d[v] for v in S)
    tot = 0.0
    for t, w in ps.items():
        j = k - t
        tot += w * exp(log_R(D_S, j, two_m))
    return tot


# ----------------------------------------------------------------------------
# 典型剖面采样 (G(n,m) 的度律: 条件多项分布)
# ----------------------------------------------------------------------------

def sample_profiles(n, c, n_samples, seed=0):
    """d ~ n 个 i.i.d. Poisson(c) 条件于 sum = cn (偶数), max <= n-1."""
    rng = np.random.default_rng(seed)
    two_m = int(round(c * n))
    if two_m % 2:
        two_m += 1
    out = []
    while len(out) < n_samples:
        d = rng.poisson(c, size=n)
        if d.sum() == two_m and d.max() <= n - 1:
            out.append(d.tolist())
    return out


def typical_profile(n, c):
    """确定型典型剖面: 四舍五入 Poisson 质量, 调整到 sum n 与 sum d = 2m.

    首版误用 lgamma(q+1)=ln(q!) 当作 q! 参与除法 (lgamma(1)=0 触发除零),
    已改为对数域计算后 exp。
    """
    two_m = int(round(c * n))
    if two_m % 2:
        two_m += 1
    qs = np.arange(0, n)
    logp = -c + qs * np.log(c) - np.array([lgamma(q + 1) for q in qs])
    p = np.exp(logp - logp.max())
    p = p / p.sum()
    nq = np.floor(p * n).astype(int)
    # 补到 sum = n: 按小数部分贪心
    rem = n - int(nq.sum())
    frac = p * n - nq
    for i in np.argsort(-frac)[:max(rem, 0)]:
        nq[i] += 1
    # 调整 sum q*nq = 2m: 每次把一个顶点在相邻度类间移动 (q -> q+1 或 q-1)
    cur = int((nq * qs).sum())
    guard = 0
    while cur != two_m and guard < 2000:
        guard += 1
        step = 1 if cur < two_m else -1
        # 候选: 从类 q 移到 q+step (nq[q]>0, 目标类存在)
        cands = []
        for q in range(n):
            q2 = q + step
            if 0 <= q2 < n and nq[q] > 0:
                # 偏好 p 损失小的移动
                cands.append((abs(p[q] - p[q2]), q, q2))
        if not cands:
            break
        _, q, q2 = min(cands)
        nq[q] -= 1
        nq[q2] += 1
        cur += step
    d = []
    for q in range(n):
        d.extend([q] * int(nq[q]))
    assert len(d) == n, f"profile sum {len(d)} != {n}"
    return d


# ----------------------------------------------------------------------------
# 主探针
# ----------------------------------------------------------------------------

def probe(c, ns, alphas, n_profiles=6, seed=0):
    print(f"\n{'=' * 74}\nc = {c}\n{'=' * 74}")
    print(f"{'n':>4} {'k':>4} {'alpha':>6} | {'log M':>9} {'log M_CM':>9} "
          f"{'log Q':>9} | {'g_tilt':>8} {'g_full':>8} {'n_terms':>8}")
    for n in ns:
        for alpha in alphas:
            k = int(round(alpha * n))
            if k < 2 or k > n:
                continue
            two_m = int(round(c * n))
            if two_m % 2:
                two_m += 1
            m = two_m // 2
            M = E_X_annealed_Gnm(n, m, k)
            profs = sample_profiles(n, c, n_profiles, seed=seed + n)
            qs = []
            for d in profs:
                val, nt = E_X_quenched(d, n, k)
                qs.append(val)
            M_CM = float(np.mean(qs))
            d_typ = typical_profile(n, c)
            Q, nt = E_X_quenched(d_typ, n, k)
            if Q <= 0 or M_CM <= 0:
                print(f"{n:>4} {k:>4} {alpha:>6.3f} | {'-inf':>9} {'-inf':>9} {'-inf':>9}")
                continue
            g_tilt = (log(M_CM) - log(Q)) / n
            g_full = (log(M) - log(Q)) / n
            print(f"{n:>4} {k:>4} {alpha:>6.3f} | {log(M):>9.3f} {log(M_CM):>9.3f} "
                  f"{log(Q):>9.3f} | {g_tilt:>8.4f} {g_full:>8.4f} {nt:>8}")


if __name__ == "__main__":
    # ---- 验证 1: 引理 T' 下降阶乘形式 ----
    print("== 验证 1: 引理 T' (含低度边界) ==")
    worst = 0.0
    for degs in [(1, 1, 1), (1, 2, 3), (2, 2, 2), (1, 1, 1, 1), (3, 1, 2, 4),
                 (1, 1), (2, 1), (0, 2, 2), (0, 1), (1, 0, 3)]:
        lhs = brute_tree_sum_ff(degs)
        rhs = closed_tree_sum_ff(degs)
        rel = abs(lhs - rhs) / max(abs(rhs), 1.0)
        worst = max(worst, rel)
        print(f"  degs={str(degs):<18} 暴力 {lhs:>12.4g}  闭式 {rhs:>12.4g}  rel {rel:.1e}")
    print(f"  最大相对偏差 {worst:.2e}  {'PASS' if worst < 1e-12 else 'FAIL'}")

    # ---- 验证 2: 分拆机械 vs Bell 暴力 ----
    print("\n== 验证 2: 集合分拆 EGF 机械 vs Bell 枚举 (k<=6) ==")
    worst = 0.0
    for degs in [(2, 2, 2, 2), (1, 2, 3, 1, 2), (3, 3, 3, 3, 1, 1), (1, 1, 2, 2)]:
        k = len(degs)
        b = brute_PS({i: degs[i] for i in range(k)}, k)
        l = lumped_PS({i: degs[i] for i in range(k)}, k)
        for t in sorted(set(b) | set(l)):
            v1, v2 = b.get(t, 0.0), l.get(t, 0.0)
            if v1 == 0 and v2 == 0:
                continue
            rel = abs(v1 - v2) / max(abs(v2), 1.0)
            worst = max(worst, rel)
            print(f"  degs={str(degs):<20} t={t}: Bell {v1:>12.4g}  EGF {v2:>12.4g}  rel {rel:.1e}")
    print(f"  最大相对偏差 {worst:.2e}  {'PASS' if worst < 1e-9 else 'FAIL'}")

    # ---- 验证 3: P(G[S]=F|d) 公式 vs 配对 MC ----
    print("\n== 验证 3: P(G[S] 森林 | d) 公式 vs 配对蒙特卡洛 ==")
    rng = np.random.default_rng(42)
    for trial in range(3):
        n, c = 8, 3.0
        while True:
            d = list(rng.poisson(c, size=n))
            if sum(d) % 2 == 0 and sum(d) > 0 and max(d) <= n - 1:
                break
        S = sorted(rng.choice(n, size=4, replace=False).tolist())
        f = formula_forest_prob(d, S)
        mc = mc_pairing_forest(d, S, n_pairs=100_000, seed=trial)
        se = (mc * (1 - mc) / 100_000) ** 0.5 if 0 < mc < 1 else 0.005
        zscore = abs(f - mc) / max(se, 1e-6)
        print(f"  d={d} S={S}: 公式 {f:.4f}  MC {mc:.4f}±{se:.4f}  z={zscore:.1f}")
    print("  (z < 3 视为一致)")

    # ---- 主探针 ----
    probe(3.0, ns=(10, 12, 14, 16), alphas=(0.80, 0.89), n_profiles=6)
    probe(8.0, ns=(10, 12, 14, 16), alphas=(0.55, 0.62), n_profiles=6)
