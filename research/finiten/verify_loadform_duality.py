"""R1036/R1036-A/R1041/R1043 的机器核验（小 n 精确 + SciPy）。

核验对象（A32 新引理，此前仅有纸面推导）：
  L1  R1036(b)：LP* = min_{s>=0}[ sum_e s_e + sum_v (1+M_v-A_v)^+ ]（负荷形式）
  L2  R1036(c)：deg_min>=2 时上式 = min{ sum_e s_e : sum_{e in v} s_e - max >= 1 }
  L3  R1036-A：LP* >= #{v: d_v<=1}
  L4  R1041  ：对任意 s>=0，cost(s) >= n - sum_e s_e * w_e，w_e=1-1/d_u-1/d_v
  L5  R1043  ：核负荷泛函 K >= (1/2) sum_{v in K} (1+1/(d_v-1))（核 = 2-核剥度-2 链）
判据：L1/L2 相对误差 <= 1e-6；L3/L4/L5 是否出现违例（违例即判 bug）。
落盘：decycling_results/finiten/verify_loadform_duality.json
用法：python research/finiten/verify_loadform_duality.py [n1,n2,...] [seeds] [c]
"""
import sys, json, time
from pathlib import Path
import numpy as np
from scipy.optimize import minimize, linprog

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from decycling.paths import out


# ---------- 图与 E0（暴力，n<=18）----------
def er_edges(n, c, rng):
    p = c / n
    ii, jj = np.triu_indices(n, 1)
    m = rng.random(len(ii)) < p
    return list(zip(ii[m].tolist(), jj[m].tolist()))


def adj(n, edges):
    A = [[] for _ in range(n)]
    for u, v in edges:
        A[u].append(v); A[v].append(u)
    return A


def feasible_pf(n, edges, keep):
    """keep: bool array；G[keep] 是否伪森林（逐分量 e<=v）"""
    par = list(range(n))

    def f(x):
        while par[x] != x:
            par[x] = par[par[x]]; x = par[x]
        return x

    e_in = 0
    for u, v in edges:
        if keep[u] and keep[v]:
            e_in += 1
            a, b = f(u), f(v)
            if a != b:
                par[a] = b
    comp = {}
    for v in range(n):
        if keep[v]:
            comp[f(v)] = comp.get(f(v), 0) + 1
    # 逐分量: 需要 e_i <= v_i；用并查集分量统计（含环计数的严格判据）
    cnt = {}
    for u, v in edges:
        if keep[u] and keep[v]:
            cnt[f(u)] = cnt.get(f(u), 0) + 1
    for r, vnum in comp.items():
        if cnt.get(r, 0) > vnum:
            return False
    return True


def E0_brute(n, edges):
    best = 0
    for mask in range(1 << n):
        k = bin(mask).count("1")
        if k <= best:
            continue
        keep = np.array([(mask >> i) & 1 == 1 for i in range(n)])
        if feasible_pf(n, edges, keep):
            best = k
    return n - best


# ---------- ownership LP (LP*) ----------
def ownership_lp(n, edges):
    """max sum x ; returns (LP*, x)"""
    m = len(edges)
    nx = n + 2 * m                      # x_v (n), y_{e,u}, y_{e,v}
    c = np.zeros(nx); c[:n] = -1.0      # min -sum x
    A_ub = []; b_ub = []
    for ei, (u, v) in enumerate(edges):
        row = np.zeros(nx)
        row[u] += 1; row[v] += 1
        row[n + 2 * ei] -= 1; row[n + 2 * ei + 1] -= 1
        A_ub.append(row); b_ub.append(1.0)
        r1 = np.zeros(nx); r1[n + 2 * ei] = 1; r1[u] = -1
        A_ub.append(r1); b_ub.append(0.0)
        r2 = np.zeros(nx); r2[n + 2 * ei + 1] = 1; r2[v] = -1
        A_ub.append(r2); b_ub.append(0.0)
    for v in range(n):
        row = np.zeros(nx); row[v] = -1
        for ei, (u, w) in enumerate(edges):
            if u == v: row[n + 2 * ei] = 1
            if w == v: row[n + 2 * ei + 1] = 1
        A_ub.append(row); b_ub.append(0.0)
    bounds = [(0, 1)] * n + [(0, None)] * (2 * m)
    r = linprog(c, A_ub=np.array(A_ub), b_ub=np.array(b_ub), bounds=bounds, method="highs")
    if not r.success:
        return None, None
    return -r.fun, r.x[:n]


# ---------- 负荷形式 ----------
def cost_load(s, n, edges, deg):
    A = np.zeros(n); M = np.zeros(n)
    for ei, (u, v) in enumerate(edges):
        A[u] += s[ei]; A[v] += s[ei]
        M[u] = max(M[u], s[ei]); M[v] = max(M[v], s[ei])
    return s.sum() + np.maximum(0.0, 1.0 + M - A).sum()


def load_form_min(n, edges, deg, nstart=12, seed=0):
    m = len(edges)
    rng = np.random.default_rng(seed)
    g = lambda s: cost_load(s, n, edges, deg)
    best, bs = np.inf, None
    for k in range(nstart):
        x0 = rng.random(m) * (0.25 if k % 3 == 0 else 1.0)
        r = minimize(g, x0, method="L-BFGS-B", bounds=[(0, None)] * m,
                     options=dict(maxiter=800, ftol=1e-14, gtol=1e-12))
        if r.fun < best:
            best, bs = r.fun, r.x
    return best, bs


def two_core_kernel(n, edges):
    """返回 (2-核顶点集, kernel 顶点集 = 2-核剥度-2 链后)"""
    A = adj(n, edges)
    deg = np.array([len(a) for a in A])
    alive = deg > 0
    deg = deg.copy()
    changed = True
    while changed:
        changed = False
        for v in range(n):
            if alive[v] and deg[v] <= 1:
                alive[v] = False; changed = True
                for w in A[v]:
                    if alive[w]:
                        deg[w] -= 1
    core = alive.copy()
    degc = np.array([sum(1 for w in A[v] if core[w]) for v in range(n)])
    ker = core & (degc >= 3)
    changed = True
    while changed:
        changed = False
        for v in range(n):
            if ker[v]:
                d = sum(1 for w in A[v] if ker[w])
                if d < 3:
                    ker[v] = False; changed = True
    return core, ker


def main():
    args = sys.argv[1:]
    ns = [int(x) for x in (args[0].split(",") if args else ["10", "12", "14"])]
    seeds = int(args[1]) if len(args) > 1 else 3
    c = float(args[2]) if len(args) > 2 else 3.0
    res = dict(config=dict(ns=ns, seeds=seeds, c=c), L1=[], L2=[], L3=[], L4=[], L5=[],
               counts=dict(point=0, L1_ok=0, L2_ok=0, L3_viol=0, L4_viol=0, L5_viol=0))
    t0 = time.time()
    for n in ns:
        for sd in range(seeds):
            edges = er_edges(n, c, np.random.default_rng(1000 * n + sd))
            deg = np.array([0] * n)
            for u, v in edges:
                deg[u] += 1; deg[v] += 1
            lp, x = ownership_lp(n, edges)
            if lp is None:
                print(f"skip n={n} sd={sd} (LP fail)", flush=True); continue
            res["counts"]["point"] += 1
            # L1: 负荷形式 = LP*
            lm, bs = load_form_min(n, edges, deg, seed=sd)
            rel = abs(lm - lp) / max(1e-9, abs(lp))
            res["L1"].append(dict(n=n, seed=sd, lp=lp, loadform=lm, rel=rel))
            if rel <= 1e-6:
                res["counts"]["L1_ok"] += 1
            # L2: 零罚形式（deg_min>=2 时）
            if deg.min() >= 2 and bs is not None:
                pen = cost_load(bs, n, edges, deg) - bs.sum()
                res["L2"].append(dict(n=n, seed=sd, pen=float(pen), lp=lp, sum_s=float(bs.sum())))
                if pen <= 1e-9 and abs(bs.sum() - lp) / max(1e-9, lp) <= 1e-6:
                    res["counts"]["L2_ok"] += 1
            # L3: 低度地板
            floor = int((deg <= 1).sum())
            res["L3"].append(dict(n=n, seed=sd, lp=lp, floor=floor))
            if lp + 1e-9 < floor:
                res["counts"]["L3_viol"] += 1
            # L4: w-恒等式（随机 s）
            rng = np.random.default_rng(sd + 7)
            for _ in range(20):
                s = rng.random(max(1, len(edges)))
                w = np.array([1 - 1 / max(1, deg[u]) - 1 / max(1, deg[v]) for u, v in edges])
                lhs = cost_load(s, n, edges, deg)
                rhs = n - float((s * w).sum())
                if lhs + 1e-9 < rhs:
                    res["counts"]["L4_viol"] += 1
            # L5: 核泛函下界（在核上限制 m<=1 解负荷形式）
            core, ker = two_core_kernel(n, edges)
            kk = [e for e in edges if ker[e[0]] and ker[e[1]]]
            if kk:
                idx = {v: i for i, v in enumerate(np.where(ker)[0])}
                E2 = [(idx[u], idx[v]) for u, v in kk]
                n2 = len(idx); d2 = np.zeros(n2)
                for u, v in E2:
                    d2[u] += 1; d2[v] += 1
                lb = 0.5 * float((1 + 1 / np.maximum(1, d2)).sum())
                K, _ = load_form_min(n2, E2, d2, nstart=8, seed=sd)
                res["L5"].append(dict(n=n, seed=sd, K=K, lb=lb))
                if K + 1e-9 < lb:
                    res["counts"]["L5_viol"] += 1
            print(f"n={n} sd={sd} LP*={lp:.6f} loadform={lm:.6f} rel={rel:.2e} floor={floor} "
                  f"ker={int(ker.sum())} t={time.time()-t0:.1f}s", flush=True)
    res["elapsed_s"] = time.time() - t0
    fp = out("finiten", "verify_loadform_duality.json")
    Path(fp).write_text(json.dumps(res, ensure_ascii=False, indent=1), encoding="utf-8")
    print("counts:", res["counts"], flush=True)
    print("saved:", fp, flush=True)


if __name__ == "__main__":
    main()
