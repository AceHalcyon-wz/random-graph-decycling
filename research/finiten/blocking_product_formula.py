"""R1138-A/C: 极大性 = 局部阻断概率之积（条件独立，精确）。

核验两条（G(n,p) 全枚举，n<=6，任意 p）：
 (1) [诱导森林族] A 极大  <=>  每个 v 不属于 A 者，其 A-邻点中有一对落在 G[A] 的同一分量内。
 (2) E[M_k] = sum_{|A|=k} E[ 1[G[A] 森林] * prod_{v notin A} p_v ],
     其中 p_v = P[G[A+v] 非森林 | G[A]]，给定 G[A] 后各 v 的阻断事件相互独立。
 (3) 闭式：p_v = 1 - (1-p)^{|A|} * prod_j (1 + p*s_j/(1-p))，s_j = G[A] 各分量大小。
     （推导：分量 j 内至多被抽 1 个的概率 = (1-p)^{s_j}(1+s_j p/(1-p))，各分量独立相乘。）
"""
import itertools
import numpy as np

def comp_struct(n, edges, mask):
    par = list(range(n))
    def find(x):
        while par[x] != x:
            par[x] = par[par[x]]; x = par[x]
        return x
    cyc = False
    for (u, v) in edges:
        if (mask >> u) & 1 and (mask >> v) & 1:
            ru, rv = find(u), find(v)
            if ru == rv:
                cyc = True
            else:
                par[ru] = rv
    if cyc:
        return None, None
    root = {}
    for i in range(n):
        if (mask >> i) & 1:
            x = i
            while par[x] != x:
                x = par[x]
            root[i] = x
    sizes = {}
    for i, r in root.items():
        sizes[r] = sizes.get(r, 0) + 1
    return root, list(sizes.values())

def pv_closed(p, k, sizes):
    if k == 0:
        return 0.0
    t = p / (1.0 - p)
    q = (1.0 - p) ** k
    for s in sizes:
        q *= (1.0 + t * s)
    return 1.0 - q

def pv_brute(p, k, sizes, trials=200000, seed=0):
    rng = np.random.default_rng(seed)
    tot = 0
    for _ in range(trials):
        cnt = rng.binomial(sizes, p)
        tot += (cnt >= 2).any()
    return tot / trials

for (n, p) in [(5, 0.5), (5, 0.3), (6, 0.5), (6, 0.25)]:
    pairs = list(itertools.combinations(range(n), 2))
    M = len(pairs)
    kf = np.zeros(n + 1)
    lhs = np.zeros(n + 1)
    for bits in range(1 << M):
        edges = [pairs[i] for i in range(M) if (bits >> i) & 1]
        w = (p ** len(edges)) * ((1 - p) ** (M - len(edges)))
        for mask in range(1 << n):
            k = bin(mask).count("1")
            root, sizes = comp_struct(n, edges, mask)
            if root is None:
                continue
            pvA = pv_closed(p, k, sizes)
            maximal = True
            for v in range(n):
                if (mask >> v) & 1:
                    continue
                nb = [u for u in range(n) if (mask >> u) & 1 and
                      ((bits >> pairs.index((min(u, v), max(u, v)))) & 1)]
                cnt = {}
                for u in nb:
                    cnt[root[u]] = cnt.get(root[u], 0) + 1
                if not any(c >= 2 for c in cnt.values()):
                    maximal = False
                    break
            if maximal:
                kf[k] += w
            lhs[k] += w * (pvA ** (n - k))
    dev = np.max(np.abs(kf - lhs))
    print(f"n={n} p={p}: max|E[M_k]-sum_A E[prod p_v]| = {dev:.3e}",
          "PASS" if dev < 1e-9 else "FAIL", flush=True)

# 闭式核验（与 Monte-Carlo 比对）
rng = np.random.default_rng(1)
for (p, sizes) in [(0.4, [3, 2, 1]), (0.25, [5, 2]), (0.15, [4, 4, 4])]:
    k = sum(sizes)
    pc = pv_closed(p, k, sizes)
    pb = pv_brute(p, k, sizes, trials=400000, seed=7)
    print(f"closed={pc:.5f} MC={pb:.5f}  sizes={sizes} p={p}", flush=True)
