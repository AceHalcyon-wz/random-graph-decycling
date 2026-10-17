"""R1044：ownership-LP 的负荷形式精确求解器 + 利润泛函（(U) 路线判决性实验）。

数学背景（本脚本核验的纸面结果）
------------------------------------------------
§2.9 原始 ownership LP：LP* = max sum_v x_v，整数化 = n - E0 ⟹ **n - LP* <= E0**。
R1036(b) 负荷形式：LP* = min_{s>=0} [ sum_e s_e + sum_v (1 + M_v - A_v)^+ ]，
  A_v = sum_{e∋v} s_e，M_v = max_{e∋v} s_e。
故 (U) 的**无空腔、无 RS 假设**形式 = 构造显式 s 使 cost(s) <= (1 - theta_RS + o(1)) n。

R1044-B（本脚本核验的新恒等式，初等）：
  记 eps_v := min(1, A_v - M_v)，g_v := A_v/2 - eps_v。则
      cost(s) = n + sum_v g_v(s)          （逐图精确恒等式）
  ⟹ **cost(s) <= (1-theta)n  <=>  sum_v g_v(s) <= -theta n**（theta = theta_RS）。
  读法：每个"满足顶点"(A_v-M_v>=1) 贡献利润 -(d-2)/(2(d-1))（其理想值）；
  未满足顶点贡献 ~0；故 (U) 归约为**利润泛函的极小化**，目标 Σg_v <= -0.1348n @c=3。

R1044-A（初等下界）：对每个顶点独立极小化 A_v/2 + p_v 得
      LP* >= sum_{d_v>=2} d_v/(2(d_v-1)) + #{d_v <= 1}
  （d-正则图上取等 = (d-2)/(2(d-1))·n，与 L-U‴ 逐位一致；推广 R1036-A 的低度地板
   0.199n -> 0.816n @c=3。）

机器
------------------------------------------------
L1  epigraph-LP（本脚本）== 原始 ownership LP（小 n 逐位）
L2  cost(s) == n + sum g_v（任意随机 s，逐位）
L3  LP* >= sum_{d>=2} d/(2(d-1)) + #{d<=1}（R1044-A 零违例）
L4  LP* >= n - E0（n<=12 暴力 E0）
scale 模式：LP*/n 与 (n-LP*)/n 随 n 的走势 ⟹ (U)-LP 路线能否达到尖锐常数

落盘 decycling_results/finiten/lp_load_field_<tag>.json
用法：python research/finiten/lp_load_field.py validate
      python research/finiten/lp_load_field.py scale c n列表 seeds tag
"""
import sys, json, time
from pathlib import Path
import numpy as np
from scipy.sparse import coo_matrix
from scipy.optimize import linprog

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from decycling.paths import out

THETA = {1.5: 0.01339, 2.0: 0.04925, 3.0: 0.13480, 4.0: 0.21289,
         6.0: 0.33452, 8.0: 0.41882, 10.0: 0.48370}


# ---------------- 采样 ----------------
def sample_er(n, c, seed):
    """G(n,m)，m ~ Binomial(C(n,2), c/n)，均匀 m-子集。"""
    rng = np.random.default_rng(seed)
    N = n * (n - 1) // 2
    m = int(rng.binomial(N, min(1.0, c / n)))
    if m <= 1:
        return np.zeros(0, np.int64), np.zeros(0, np.int64)
    got = np.zeros(0, dtype=np.int64)
    while got.size < m:
        need = m - got.size
        k = int(need * 1.3) + 16
        a = rng.integers(0, n, size=k)
        b = rng.integers(0, n, size=k)
        sel = a != b
        a, b = a[sel], b[sel]
        key = np.minimum(a, b).astype(np.int64) * n + np.maximum(a, b).astype(np.int64)
        got = np.unique(np.concatenate([got, key]))
    key = rng.permutation(got)[:m]
    return (key // n).astype(np.int64), (key % n).astype(np.int64)


# ---------------- 负荷形式 LP（epigraph） ----------------
def load_form_lp(n, u, v):
    """min sum_e s_e + sum_v p_v  s.t. M_v >= s_e (e∋v), p_v >= 1+M_v-A_v, s,M,p>=0."""
    m = u.size
    if m == 0:
        return float(n), None
    nv = m + 2 * n                       # s(m), M(n), p(n)
    cobj = np.zeros(nv)
    cobj[:m] = 1.0
    cobj[m + n:] = 1.0
    # 类型 A：s_e - M_v <= 0（2m 行）
    eid = np.arange(m)
    rA = np.concatenate([2 * eid, 2 * eid, 2 * eid + 1, 2 * eid + 1])
    cA = np.concatenate([eid, m + u, eid, m + v])
    vA = np.concatenate([np.ones(m), -np.ones(m), np.ones(m), -np.ones(m)])
    bA = np.zeros(2 * m)
    # 类型 B：p_v >= 1 + M_v - A_v  <=>  M_v - sum_{e∋v} s_e - p_v <= -1（n 行）
    vidx = np.arange(n)
    rB = np.concatenate([2 * m + u, 2 * m + v, 2 * m + vidx, 2 * m + vidx])
    cB = np.concatenate([eid, eid, m + vidx, m + n + vidx])
    vB = np.concatenate([-np.ones(2 * m), np.ones(n), -np.ones(n)])
    bB = -np.ones(n)
    rows = np.concatenate([rA, rB])
    cols = np.concatenate([cA, cB])
    vals = np.concatenate([vA, vB])
    A_ub = coo_matrix((vals, (rows, cols)), shape=(2 * m + n, nv)).tocsr()
    b_ub = np.concatenate([bA, bB])
    bounds = [(0, None)] * m + [(0, None)] * n + [(0, 1)] * n
    r = linprog(cobj, A_ub=A_ub, b_ub=b_ub, bounds=bounds,
                method="highs", options=dict(presolve=True))
    if not r.success:
        return None, None
    return float(r.fun), r.x[:m]


def cost_and_g(n, u, v, s):
    """cost(s) = sum s_e + sum (1+M_v-A_v)^+ ；同时返回 sum g_v 用于 L2 恒等式核验。"""
    A = np.zeros(n); M = np.zeros(n)
    np.add.at(A, u, s); np.add.at(A, v, s)
    np.maximum.at(M, u, s); np.maximum.at(M, v, s)
    eps = np.minimum(1.0, A - M)
    g = A / 2.0 - eps
    cost = s.sum() + np.maximum(0.0, 1.0 + M - A).sum()
    return float(cost), float(g.sum())


def ownership_lp(n, u, v):
    """原始 ownership LP（小 n），返回 LP*。"""
    m = len(u)
    nx = n + 2 * m
    c = np.zeros(nx); c[:n] = -1.0
    rows = []; cols = []; vals = []; b = []
    r = 0
    for ei in range(m):
        a = u[ei]; b_ = v[ei]
        rows += [r, r, r, r]; cols += [a, b_, n + 2 * ei, n + 2 * ei + 1]
        vals += [1.0, 1.0, -1.0, -1.0]; b.append(1.0); r += 1
        rows += [r, r]; cols += [n + 2 * ei, a]; vals += [1.0, -1.0]; b.append(0.0); r += 1
        rows += [r, r]; cols += [n + 2 * ei + 1, b_]; vals += [1.0, -1.0]; b.append(0.0); r += 1
    for vv in range(n):
        idx = np.where((u == vv) | (v == vv))[0]
        rows += [r] * (1 + len(idx))
        cols += [vv] + [n + 2 * e + (1 if v[e] == vv else 0) for e in idx]
        vals += [-1.0] + [1.0] * len(idx)
        b.append(0.0); r += 1
    A_ub = coo_matrix((vals, (rows, cols)), shape=(r, nx)).tocsr()
    rr = linprog(c, A_ub=A_ub, b_ub=np.array(b), bounds=[(0, 1)] * n + [(0, None)] * (2 * m),
                 method="highs")
    return None if not rr.success else float(-rr.fun)


def feasible_pf(n, u, v, keep):
    par = np.arange(n)

    def find(x):
        while par[x] != x:
            par[x] = par[par[x]]; x = par[x]
        return x

    cnt = {}
    for ei in range(len(u)):
        a, b = u[ei], v[ei]
        if keep[a] and keep[b]:
            ra, rb = find(a), find(b)
            if ra != rb:
                par[ra] = rb
    for ei in range(len(u)):
        a, b = u[ei], v[ei]
        if keep[a] and keep[b]:
            r = find(a); cnt[r] = cnt.get(r, 0) + 1
    num = {}
    for x in range(n):
        if keep[x]:
            r = find(x); num[r] = num.get(r, 0) + 1
    for r, e in cnt.items():
        if e > num.get(r, 0):
            return False
    return True


def E0_brute(n, u, v):
    best = -1
    for mask in range(1 << n):
        keep = np.array([(mask >> i) & 1 == 1 for i in range(n)], dtype=bool)
        k = int(keep.sum())
        if k <= best:
            continue
        if feasible_pf(n, u, v, keep):
            best = k
    return n - best


# ---------------- 模式 ----------------
def run_validate(c=3.0, ns=(10, 12, 14, 16, 18), seeds=4):
    res = dict(mode="validate", c=c, L1=[], L2=[], L3=[], L4=[], counts=dict(
        n=0, L1_ok=0, L2_ok=0, L3_viol=0, L4_viol=0))
    t0 = time.time()
    for n in ns:
        for sd in range(seeds):
            u, v = sample_er(n, c, 1000 * n + sd)
            lp_own = ownership_lp(n, u, v)
            lp_lf, s = load_form_lp(n, u, v)
            if lp_lf is None or lp_own is None:
                print(f"n={n} sd={sd} LP fail", flush=True); continue
            deg = np.zeros(n, int)
            np.add.at(deg, u, 1); np.add.at(deg, v, 1)
            res["counts"]["n"] += 1
            rel = abs(lp_lf - lp_own) / max(1e-12, abs(lp_own))
            res["L1"].append(dict(n=n, seed=sd, lp_primal=lp_own, lp_load=lp_lf, rel=rel))
            if rel <= 1e-7:
                res["counts"]["L1_ok"] += 1
            # L2：cost = n + sum g（随机 s 与最优 s 双测）
            rng = np.random.default_rng(sd + 5)
            ok2 = True
            for _ in range(25):
                sr = rng.random(max(1, len(u))) * 2.0
                cst, sg = cost_and_g(n, u, v, sr)
                if abs(cst - (n + sg)) > 1e-9 * max(1.0, abs(cst)):
                    ok2 = False
            cst, sg = cost_and_g(n, u, v, s)
            if abs(cst - (n + sg)) > 1e-9 * max(1.0, abs(cst)):
                ok2 = False
            res["L2"].append(dict(n=n, seed=sd, ok=ok2, cost=cst, n_plus_g=n + sg))
            if ok2:
                res["counts"]["L2_ok"] += 1
            # L3：R1044-A 初等下界
            floor = float((deg[deg >= 2] / (2.0 * np.maximum(1, deg[deg >= 2] - 1))).sum()
                          + int((deg <= 1).sum()))
            res["L3"].append(dict(n=n, seed=sd, lp=lp_lf, floor=floor,
                                  slack=lp_lf - floor))
            if lp_lf + 1e-7 < floor:
                res["counts"]["L3_viol"] += 1
            # L4：LP* >= n - E0
            if n <= 14:
                e0 = E0_brute(n, u, v)
                res["L4"].append(dict(n=n, seed=sd, lp=lp_lf, n_minus_E0=n - e0,
                                      gap=lp_lf - (n - e0)))
                if lp_lf + 1e-7 < n - e0:
                    res["counts"]["L4_viol"] += 1
            print(f"validate n={n} sd={sd} LP_primal={lp_own:.6f} LP_load={lp_lf:.6f} "
                  f"rel={rel:.1e} floor_slack={lp_lf-floor:.4f} t={time.time()-t0:.1f}s", flush=True)
    res["elapsed_s"] = time.time() - t0
    fp = out("finiten", "lp_load_field_validate.json")
    Path(fp).write_text(json.dumps(res, ensure_ascii=False, indent=1), encoding="utf-8")
    print("counts:", res["counts"]); print("saved:", fp, flush=True)


def run_scale(c, ns, seeds, tag):
    th = THETA.get(c, float("nan"))
    res = dict(mode="scale", c=c, theta_RS=th, one_minus_theta=1 - th, rows=[])
    t0 = time.time()
    for n in ns:
        for sd in range(seeds):
            u, v = sample_er(n, c, 7919 * n + 13 * sd + int(c * 100))
            lp, s = load_form_lp(n, u, v)
            if lp is None:
                print(f"c={c} n={n} sd={sd} LP FAIL", flush=True); continue
            deg = np.zeros(n, int)
            np.add.at(deg, u, 1); np.add.at(deg, v, 1)
            cst, sg = cost_and_g(n, u, v, s)
            floor = float((deg[deg >= 2] / (2.0 * np.maximum(1, deg[deg >= 2] - 1))).sum()
                          + int((deg <= 1).sum()))
            A = np.zeros(n); M = np.zeros(n)
            np.add.at(A, u, s); np.add.at(A, v, s)
            np.maximum.at(M, u, s); np.maximum.at(M, v, s)
            eps = np.minimum(1.0, A - M)
            res["rows"].append(dict(
                n=n, seed=sd, m=int(u.size), lp=lp, lp_dens=lp / n,
                n_minus_lp_dens=(n - lp) / n, cost_check=cst, g_sum=sg,
                floor=floor, floor_dens=floor / n, asym_tax=(lp - floor) / n,
                frac_satisfied=float((eps >= 1 - 1e-9).mean()),
                eps_mean=float(eps.mean()), pen_dens=float((1 - eps).sum() / n),
                s_sum_dens=float(s.sum() / n), secs=time.time() - t0))
            r0 = res["rows"][-1]
            print(f"c={c} n={n} sd={sd} LP*={lp:.3f} dens={r0['lp_dens']:.5f} "
                  f"1-th={1-th:.5f} floor={r0['floor_dens']:.5f} tax={r0['asym_tax']:.5f} "
                  f"sat={r0['frac_satisfied']:.3f} t={time.time()-t0:.1f}s", flush=True)
    res["elapsed_s"] = time.time() - t0
    fp = out("finiten", f"lp_load_field_{tag}.json")
    Path(fp).write_text(json.dumps(res, ensure_ascii=False, indent=1), encoding="utf-8")
    print("saved:", fp, flush=True)


def main():
    a = sys.argv[1:]
    mode = a[0] if a else "validate"
    if mode == "validate":
        run_validate()
    else:
        c = float(a[1])
        ns = [int(x) for x in a[2].split(",")]
        seeds = int(a[3]) if len(a) > 3 else 1
        tag = a[4] if len(a) > 4 else f"c{int(c*10)}"
        run_scale(c, ns, seeds, tag)


if __name__ == "__main__":
    main()
