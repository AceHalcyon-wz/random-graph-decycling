"""R1047：ownership-LP 的**超额约束层级（F16-B 提升）**能否关闭 c=3 的积分间隙？

背景（本会话 R1046 判决）：ownership-LP 在 $c=3$ 处 $LP^*/n=0.8670$，而 $1-\theta_{RS}=0.8651$
（$\theta_{RS}(3)=0.13491\pm0.00010$，R1046）⟹ 间隙密度 $+0.0018$。**若该间隙可被"提升"关闭，
(U) 路线复活**（证书变成分层形态）；若不可关闭，则间隙是 ownership 松弛的内在量。

提升的候选：F16-B 子图族超额不等式（§1.3、定理 A 的 $U$-参数化）。以 $x_v=$ **保留指示** 写，
对任意 $U\subseteq V$（$e(U)\ge|U|$）：

    sum_{v in U} (d_U(v)-1) x_v  <=  e(U) - 1      (★)

（推导：F16-B 于删除集 $S$：$\sum_{v\in S\cap U}(d_U(v)-1)\ge \mathrm{exc}(U)+1$；
代入 $1[v\in S]=1-x_v$ 并用 $\sum_{v\in U}(d_U(v)-1)=2e(U)-|U|$ 即得。）

机器：在 ownership 原始 LP（$n+2m$ 变量）上追加 (★) 的若干 $U$，测 $LP^*$ 是否下降。
族：$\{V\}$ / $\{$2-核$\}$ / $\{k$-核，$k\le12\}$ / 随机大子集（$|U|=\alpha n$）/ 球邻域（半径 2）。

落盘 decycling_results/finiten/lp_excess_hierarchy.json
用法：python research/finiten/lp_excess_hierarchy.py [c] [n列表] [seeds]
"""
import sys, json, time
from pathlib import Path
import numpy as np
from scipy.sparse import coo_matrix, csr_matrix
from scipy.optimize import linprog

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from decycling.paths import out
from research.finiten.lp_load_field import sample_er

THETA3 = 0.13491


def adjacency(n, u, v):
    return coo_matrix((np.ones(u.size), (u, v)), shape=(n, n)).tocsr()


def kcore(n, A, k):
    d = np.asarray(A.sum(1)).ravel().astype(int)
    alive = np.ones(n, bool)
    changed = True
    while changed:
        changed = False
        rem = alive & (d < k)
        if rem.any():
            changed = True
            alive[rem] = False
            for w in np.where(rem)[0]:
                nb = A.indices[A.indptr[w]:A.indptr[w + 1]]
                d[nb] -= 1
    return alive


def subset_rows(n, A, U):
    """返回 (coeff, rhs)：sum_{v in U}(d_U(v)-1) x_v <= e(U)-1；若 e(U)<|U| 则返回 None。"""
    idx = np.where(U)[0]
    if idx.size == 0:
        return None
    sub = A[idx][:, idx]
    dU = np.asarray(sub.sum(1)).ravel().astype(float)
    eU = sub.nnz / 2.0
    if eU < idx.size:
        return None
    coeff = np.zeros(n)
    coeff[idx] = dU - 1.0
    return coeff, eU - 1.0


def ownership_solve(n, u, v, extra=None):
    """ownership 原始 LP（max sum x）；extra = list of (coeff, rhs) 追加行。"""
    m = u.size
    nx = n + 2 * m
    c = np.zeros(nx); c[:n] = -1.0
    rows = []; cols = []; vals = []; b = []
    r = 0
    for ei in range(m):
        a_, b_ = u[ei], v[ei]
        rows += [r, r, r, r]; cols += [a_, b_, n + 2 * ei, n + 2 * ei + 1]
        vals += [1.0, 1.0, -1.0, -1.0]; b.append(1.0); r += 1
        rows += [r, r]; cols += [n + 2 * ei, a_]; vals += [1.0, -1.0]; b.append(0.0); r += 1
        rows += [r, r]; cols += [n + 2 * ei + 1, b_]; vals += [1.0, -1.0]; b.append(0.0); r += 1
    for vv in range(n):
        idx = np.where((u == vv) | (v == vv))[0]
        rows += [r] * (1 + len(idx))
        cols += [vv] + [n + 2 * e + (1 if v[e] == vv else 0) for e in idx]
        vals += [-1.0] + [1.0] * len(idx)
        b.append(0.0); r += 1
    for (coeff, rhs) in (extra or []):
        nz = np.where(np.abs(coeff) > 1e-12)[0]
        if nz.size == 0:
            continue
        rows += [r] * nz.size; cols += list(nz); vals += list(coeff[nz]); b.append(rhs); r += 1
    A_ub = coo_matrix((vals, (rows, cols)), shape=(r, nx)).tocsr()
    rr = linprog(c, A_ub=A_ub, b_ub=np.array(b),
                 bounds=[(0, 1)] * n + [(0, None)] * (2 * m), method="highs")
    return (float(-rr.fun) if rr.success else None)


def main():
    a = sys.argv[1:]
    c = float(a[0]) if a else 3.0
    ns = [int(x) for x in (a[1].split(",") if len(a) > 1 else ["400", "800"])]
    seeds = int(a[2]) if len(a) > 2 else 2
    res = dict(c=c, rows=[])
    t0 = time.time()
    for n in ns:
        for sd in range(seeds):
            u, v = sample_er(n, c, 31337 * n + 17 * sd)
            A = adjacency(n, u, v)
            d = np.asarray(A.sum(1)).ravel()
            rng = np.random.default_rng(sd + 5)
            fam = {}
            fam["V"] = [(np.ones(n, bool))]
            try:
                for k in [2, 3, 4, 5, 6, 8, 10, 12]:
                    fam.setdefault("cores", []).append(kcore(n, A, k))
            except Exception as ex:
                print("kcore fail", ex, flush=True)
            for frac in (0.5, 0.25):
                for _ in range(12):
                    U = np.zeros(n, bool); U[rng.choice(n, int(frac * n), replace=False)] = True
                    fam.setdefault("rand", []).append(U)
            for _ in range(12):
                s = int(rng.integers(n))
                nb1 = A.indices[A.indptr[s]:A.indptr[s + 1]]
                nb2 = set(nb1.tolist()) | {s}
                for w in nb1:
                    nb2 |= set(A.indices[A.indptr[w]:A.indptr[w + 1]].tolist())
                U = np.zeros(n, bool); U[list(nb2)] = True
                fam.setdefault("ball", []).append(U)
            def mk(sets):
                out = []
                for U in sets:
                    r_ = subset_rows(n, A, U)
                    if r_ is not None:
                        out.append(r_)
                return out
            variants = {
                "base": [],
                "V": mk(fam["V"]),
                "V+cores": mk(fam["V"] + fam.get("cores", [])),
                "V+cores+rand": mk(fam["V"] + fam.get("cores", []) + fam.get("rand", [])),
                "all": mk(fam["V"] + fam.get("cores", []) + fam.get("rand", []) + fam.get("ball", [])),
            }
            row = dict(n=n, seed=sd, m=int(u.size), deg_mean=float(d.mean()))
            for name, ex in variants.items():
                val = ownership_solve(n, u, v, extra=ex)
                row[name] = val
                row[name + "_dens"] = (val / n) if val is not None else None
                row[name + "_nrows"] = len(ex)
            row["target_1_minus_theta"] = 1 - THETA3
            row["secs"] = time.time() - t0
            res["rows"].append(row)
            print(f"c={c} n={n} sd={sd} base={row['base_dens']:.5f} "
                  f"V={row['V_dens']:.5f} V+cores={row['V+cores_dens']:.5f} "
                  f"+rand={row['V+cores+rand_dens']:.5f} all={row['all_dens']:.5f} "
                  f"target={1-THETA3:.5f} t={time.time()-t0:.0f}s", flush=True)
    res["elapsed_s"] = time.time() - t0
    fp = out("finiten", "lp_excess_hierarchy.json")
    Path(fp).write_text(json.dumps(res, ensure_ascii=False, indent=1), encoding="utf-8")
    print("saved:", fp, flush=True)


if __name__ == "__main__":
    main()
