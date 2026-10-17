"""R1025: ownership-LP 的 nu-形对偶（新引理）的代数核验 + 剖面泛函的极值判据。

新引理（待核验）: 对任意 G 与任意 nu_v in [0, 1/(d_v-1)]，
    E_0(G) >= Phi(nu) := sum_v (d_v-1) nu_v - sum_e max(nu_u, nu_v)
且 LP* = n - max_nu Phi(nu)（强对偶），故 max_nu Phi(nu) <= E_0。
层饼恒等式: Phi(nu) = int_0^inf exc(S_t) dt, S_t={nu>t}, exc(S)=e(S)-|S|。

用法: python verify_nu_dual.py small 3 10,12,14      # 小图：三量互校
      python verify_nu_dual.py profile 3,4,6,10 40   # 剖面泛函极值 vs theta_RS
"""
import sys
import numpy as np
from scipy.optimize import linprog
from scipy.sparse import coo_matrix

THETA = {1.5: 0.01339, 2: 0.04925, 3: 0.13480, 4: 0.21289, 6: 0.33452, 8: 0.41882, 10: 0.48370}


# ---------- 基础 ----------
def er(n, c, seed):
    rng = np.random.default_rng(seed)
    M = rng.random((n, n)) < c / n
    M = np.triu(M, 1)
    return [(int(u), int(v)) for u, v in zip(*np.nonzero(M))]


def degs(n, E):
    d = np.zeros(n, dtype=int)
    for u, v in E:
        d[u] += 1
        d[v] += 1
    return d


def e0_brute(n, E, d):
    """E_0 = n - max{|A|: G[A] 伪森林}；逐分量判 e_c <= v_c。"""
    nbr = [[] for _ in range(n)]
    for u, v in E:
        nbr[u].append(v)
        nbr[v].append(u)
    best = 0
    for mask in range(1 << n):
        A = [i for i in range(n) if mask >> i & 1]
        if len(A) <= best:
            continue
        par = {i: i for i in A}

        def find(x):
            while par[x] != x:
                par[x] = par[par[x]]
                x = par[x]
            return x

        for u, v in E:
            if (mask >> u & 1) and (mask >> v & 1):
                ru, rv = find(u), find(v)
                if ru != rv:
                    par[ru] = rv
        vc, ec = {}, {}
        for i in A:
            r = find(i)
            vc[r] = vc.get(r, 0) + 1
        for u, v in E:
            if (mask >> u & 1) and (mask >> v & 1):
                r = find(u)
                ec[r] = ec.get(r, 0) + 1
        if all(ec.get(r, 0) <= vc[r] for r in vc):
            best = len(A)
    return n - best


def lp_ownership(n, E, d):
    """primal: max sum x  s.t. x_u+x_v-y_uv-y_vu <= 1; y<=x; sum_e y <= x; x<=1; y>=0."""
    m = len(E)
    nx_, ny = n, 2 * m
    N = nx_ + ny

    def xi(v):
        return v

    def yi(e, k):
        return nx_ + 2 * e + k

    r, cc, dd, b = [], [], [], []

    def add(row, rhs):
        for j, a in row:
            r.append(len(b))
            cc.append(j)
            dd.append(a)
        b.append(rhs)

    for e, (u, v) in enumerate(E):
        add([(xi(u), 1.0), (xi(v), 1.0), (yi(e, 0), -1.0), (yi(e, 1), -1.0)], 1.0)
        add([(yi(e, 0), 1.0), (xi(u), -1.0)], 0.0)
        add([(yi(e, 1), 1.0), (xi(v), -1.0)], 0.0)
    for v in range(n):
        add([(yi(e, 0 if E[e][0] == v else 1), 1.0) for e in range(m) if v in E[e]] + [(xi(v), -1.0)], 0.0)
        add([(xi(v), 1.0)], 1.0)
    A = coo_matrix((dd, (r, cc)), shape=(len(b), N)).tocsr()
    obj = np.zeros(N)
    obj[:n] = -1.0
    res = linprog(obj, A_ub=A, b_ub=np.array(b),
                  bounds=[(0, None)] * N, method="highs")
    return -res.fun


def lp_nu(n, E, d):
    """dual: min n + sum_e lam_e - sum_v (d_v-1) nu_v  s.t. lam_e>=nu_u,nu_v; (d_v-1)nu_v<=1."""
    m = len(E)
    N = n + m  # nu first, then lam
    r, cc, dd, b = [], [], [], []

    def add(row, rhs):
        for j, a in row:
            r.append(len(b))
            cc.append(j)
            dd.append(a)
        b.append(rhs)

    for e, (u, v) in enumerate(E):
        add([(u, 1.0), (n + e, -1.0)], 0.0)   # nu_u - lam_e <= 0
        add([(v, 1.0), (n + e, -1.0)], 0.0)
    for v in range(n):
        if d[v] >= 2:
            add([(v, float(d[v] - 1))], 1.0)
    A = coo_matrix((dd, (r, cc)), shape=(len(b), N)).tocsr()
    obj = np.zeros(N)
    obj[n:] = 1.0
    obj[:n] = -np.maximum(np.array(d) - 1.0, 0.0)
    res = linprog(obj, A_ub=A, b_ub=np.array(b),
                  bounds=[(0, None)] * N, method="highs")
    return n + res.fun, res.x[:n], res.x[n:]


def phi_of_nu(n, E, d, nu):
    s = 0.0
    for v in range(n):
        s += (d[v] - 1) * nu[v]
    for u, v in E:
        s -= max(nu[u], nu[v])
    return s


def lp_full_dual(n, E, d):
    """完整双（R1025 的推导链核验）: min sum lam + sum pi
       s.t. lam_e - mu_e,u - nu_u >= 0 ; lam_e - mu_e,v - nu_v >= 0 ;
            sum_{e∋v} lam_e - sum_{e∋v} mu_e,v - nu_v + pi_v >= 1 ; all >= 0."""
    m = len(E)
    nlam, nmu, nnu, npi = m, 2 * m, n, n
    o_lam, o_mu, o_nu, o_pi = 0, m, m + 2 * m, m + 2 * m + n
    N = nlam + nmu + nnu + npi
    r, cc, dd, bb = [], [], [], []

    def add(row, rhs):
        for j, a in row:
            r.append(len(bb))
            cc.append(j)
            dd.append(a)
        bb.append(rhs)

    for e, (u, v) in enumerate(E):
        add([(o_lam + e, 1.0), (o_mu + 2 * e, -1.0), (o_nu + u, -1.0)], 0.0)
        add([(o_lam + e, 1.0), (o_mu + 2 * e + 1, -1.0), (o_nu + v, -1.0)], 0.0)
    for v in range(n):
        row = [(o_nu + v, 1.0)]
        for e in range(m):
            if E[e][0] == v:
                row += [(o_lam + e, -1.0), (o_mu + 2 * e, 1.0)]
            elif E[e][1] == v:
                row += [(o_lam + e, -1.0), (o_mu + 2 * e + 1, 1.0)]
        row += [(o_pi + v, -1.0)]
        add(row, -1.0)
    A = coo_matrix((dd, (r, cc)), shape=(len(bb), N)).tocsr()
    obj = np.zeros(N)
    obj[o_lam:o_lam + m] = 1.0
    obj[o_pi:o_pi + n] = 1.0
    res = linprog(obj, A_ub=A, b_ub=np.array(bb), bounds=[(0, None)] * N, method="highs")
    return res.fun


def lp_reduced(n, E):
    """约化双（R1025 的终端形式）: min sum_e lam_e + sum_v t_v
       s.t. t_v >= 1 + nu_v - sum_{e∋v} s_{e,v}, t_v>=0, 0<=s<=lam, 0<=s<=nu, lam,nu>=0."""
    m = len(E)
    o_lam, o_nu, o_s, o_t = 0, m, m + n, m + n + 2 * m
    N = m + n + 2 * m + n
    r, cc, dd, bb = [], [], [], []

    def add(row, rhs):
        for j, a in row:
            r.append(len(bb))
            cc.append(j)
            dd.append(a)
        bb.append(rhs)

    for e, (u, v) in enumerate(E):
        add([(o_s + 2 * e, 1.0), (o_lam + e, -1.0)], 0.0)
        add([(o_s + 2 * e, 1.0), (o_nu + u, -1.0)], 0.0)
        add([(o_s + 2 * e + 1, 1.0), (o_lam + e, -1.0)], 0.0)
        add([(o_s + 2 * e + 1, 1.0), (o_nu + v, -1.0)], 0.0)
    for v in range(n):
        row = [(o_nu + v, 1.0), (o_t + v, -1.0)]
        for e in range(m):
            if E[e][0] == v:
                row.append((o_s + 2 * e, -1.0))
            elif E[e][1] == v:
                row.append((o_s + 2 * e + 1, -1.0))
        add(row, -1.0)
    A = coo_matrix((dd, (r, cc)), shape=(len(bb), N)).tocsr()
    obj = np.zeros(N)
    obj[o_lam:o_lam + m] = 1.0
    obj[o_t:o_t + n] = 1.0
    res = linprog(obj, A_ub=A, b_ub=np.array(bb), bounds=[(0, None)] * N, method="highs")
    return res.fun, res.x[o_lam:o_lam + m], res.x[o_nu:o_nu + n]


def cmd_struct(c, n):
    """检查约化双最优解形态：lambda 与 max(nu_u,nu_v) 的关系（"开/关"结构假设判据）。"""
    E = er(n, c, 1)
    d = degs(n, E)
    val, lam, nu = lp_reduced(n, E)
    nu = np.where(d >= 2, nu, 0.0)
    mx = np.array([max(nu[u], nu[v]) for u, v in E])
    below = lam < mx - 1e-6
    print(f"c={c} n={n}  1-LP*/n={(n-val)/n:.5f}  frac(lam<max(nu)): {below.mean():.3f}")
    print(f"  lam: mean={lam.mean():.4f} max={lam.max():.4f} frac(lam<0.1*mean)={np.mean(lam < 0.1*lam.mean()):.3f}")
    print("  mean nu by degree d=0..8: " +
          " ".join(f"{np.mean(nu[d == k]) if (d == k).any() else float('nan'):.3f}" for k in range(9)))
    print(f"  corr(lam, min(nu_u,nu_v)) = {np.corrcoef(lam, np.array([min(nu[u], nu[v]) for u, v in E]))[0,1]:.3f}")
    print("  cap 1/(d-1) for d=2..8: " + " ".join(f"{1.0/(k-1):.3f}" for k in range(2, 9)))


def lp_ownership_mat(n, E):
    """返回 (A_ub, b_ub, N, n)，供 linprog/milp 共用。"""
    m = len(E)
    N = n + 2 * m
    r, cc, dd, b = [], [], [], []

    def add(row, rhs):
        for j, a in row:
            r.append(len(b))
            cc.append(j)
            dd.append(a)
        b.append(rhs)

    for e, (u, v) in enumerate(E):
        add([(u, 1.0), (v, 1.0), (n + 2 * e, -1.0), (n + 2 * e + 1, -1.0)], 1.0)
        add([(n + 2 * e, 1.0), (u, -1.0)], 0.0)
        add([(n + 2 * e + 1, 1.0), (v, -1.0)], 0.0)
    for v in range(n):
        row = [(v, -1.0)]
        for e in range(m):
            if E[e][0] == v:
                row.append((n + 2 * e, 1.0))
            elif E[e][1] == v:
                row.append((n + 2 * e + 1, 1.0))
        add(row, 0.0)
        add([(v, 1.0)], 1.0)
    A = coo_matrix((dd, (r, cc)), shape=(len(b), N)).tocsr()
    return A, np.array(b), N, n


def ilp_value(n, E):
    """ownership ILP（x,y 全整）最优 = n - E_0（x 整时逐字等价于伪森林）。"""
    from scipy.optimize import milp, LinearConstraint, Bounds
    A, b, N, nv = lp_ownership_mat(n, E)
    obj = np.zeros(N)
    obj[:nv] = -1.0
    res = milp(c=obj, constraints=LinearConstraint(A, -np.inf, b),
               integrality=np.ones(N), bounds=Bounds(0, 1))
    return -res.fun


def cmd_e0check(c_list, n_list):
    """定义一致性三查：LP* >= ILP = n - E_0（必须成立） + 两者的密度对照。落盘 JSON。"""
    import os
    import json
    rows = []
    print("c   n    LP*/n      (n-E0)/n   LP*-(n-E0)  [>=0 必须]")
    for c in c_list:
        for n in n_list:
            E = er(n, c, 1)
            A, b, N, nv = lp_ownership_mat(n, E)
            obj = np.zeros(N)
            obj[:nv] = -1.0
            res = linprog(obj, A_ub=A, b_ub=b, bounds=[(0, None)] * N, method="highs")
            lp1 = -res.fun
            ilp = ilp_value(n, E)
            rows.append({"c": c, "n": n, "m": len(E), "LP_star": lp1, "n_minus_E0": ilp,
                         "LP_minus_nminusE0": lp1 - ilp, "lp_dens": lp1 / n, "E0_dens": (n - ilp) / n})
            print(f"{c} {n:5d} {lp1/n:.6f}   {ilp/n:.6f}   {lp1-ilp:+.4f}")
    out = "decycling_results/finiten/verify_nu_dual_e0.json"
    os.makedirs(os.path.dirname(out), exist_ok=True)
    with open(out, "w", encoding="utf-8") as fh:
        json.dump({"task": "R1028/R1037", "kind": "e0-consistency",
                   "note": "LP* >= n - E0 必须成立；证明 ownership-LP 的加性间隙 O(1)", "rows": rows},
                  fh, ensure_ascii=False, indent=1)
    print("-> ", out)


def lp_type1(n, E, d, K):
    """R=1 局部型证书（R1032/R1033）：nu_v=N[d_v], lam_e=L[d_u,d_v]，
       最大化 sum_v min(1, star_v - N[d_v]) - sum_e L[d_u,d_v]（对任意 (N,L) 均为 E_0 的合法下界）。"""
    deg = np.minimum(d, K)
    oN, oL, oM, oS = 0, K + 1, (K + 1) + (K + 1) ** 2, (K + 1) + 2 * (K + 1) ** 2
    N = oS + n
    r, cc, dd, bb = [], [], [], []

    def add(row, rhs):
        for j, a in row:
            r.append(len(bb))
            cc.append(j)
            dd.append(a)
        bb.append(rhs)

    for a in range(K + 1):
        for b in range(K + 1):
            add([(oM + a * (K + 1) + b, 1.0), (oL + a * (K + 1) + b, -1.0)], 0.0)
            add([(oM + a * (K + 1) + b, 1.0), (oN + a, -1.0)], 0.0)
    nbr = [[] for _ in range(n)]
    for u, v in E:
        nbr[u].append(v)
        nbr[v].append(u)
    for v in range(n):
        a = deg[v]
        a = min(a, K)
        row = [(oS + v, 1.0), (oN + a, 1.0)]
        cnt = {}
        for u in nbr[v]:
            b = min(deg[u], K)
            cnt[b] = cnt.get(b, 0) + 1
        for b, k in cnt.items():
            row.append((oM + a * (K + 1) + b, -float(k)))
        add(row, 0.0)
        add([(oS + v, 1.0)], 1.0)
    A = coo_matrix((dd, (r, cc)), shape=(len(bb), N)).tocsr()
    obj = np.zeros(N)
    obj[oS:oS + n] = -1.0   # 最小化 -sum s + sum L  ⟹ val = -res.fun = sum s - sum L
    for u, v in E:
        obj[oL + min(deg[u], K) * (K + 1) + min(deg[v], K)] += 0.5
        obj[oL + min(deg[v], K) * (K + 1) + min(deg[u], K)] += 0.5
    res = linprog(obj, A_ub=A, b_ub=np.array(bb), bounds=[(0, 1.0)] * N, method="highs")
    if res.fun is None:
        print("  [type1 LP 失败]", res.status, res.message)
        return 0.0, np.zeros(K + 1)
    val = -res.fun
    Nu = res.x[oN:oN + K + 1]
    return val, Nu


def cmd_type1(c_list, n_list, K):
    print("c   n      type1_val/n   LP*/n      1-LP*/n    theta_RS   type1-theta  (N[d] for d=2..8)")
    for c in c_list:
        for n in n_list:
            E = er(n, c, 1)
            d = degs(n, E)
            val, Nu = lp_type1(n, E, d, K)
            lpstar = lp_ownership(n, E, d)
            t = THETA.get(c, float("nan"))
            print(f"{c} {n:6d}  {val/n:.6f}     {lpstar/n:.6f}   {(n-lpstar)/n:.6f}  {t:.6f}  "
                  f"{val/n-t:+.6f}   " + " ".join(f"{Nu[k]:.3f}" for k in range(2, 9)))


def cmd_big(c_list, n_list):
    """大 n：盒式 nu-形式的最优值密度 max_nu Phi/n（= 1 - lp_nu/n）与显式常值 ansatz 对照。"""
    print("c   n     maxPhi/n    const_ansatz/n   theta_RS   gap(opt-theta)")
    for c in c_list:
        for n in n_list:
            E = er(n, c, 1)
            d = degs(n, E)
            lp2, nu, lam = lp_nu(n, E, d)
            phi_opt = n - lp2
            nu_c = np.array([min(0.25, 1.0 / (d[v] - 1)) if d[v] >= 2 else 0.0 for v in range(n)])
            phi_c = phi_of_nu(n, E, d, nu_c)
            t = THETA.get(c, float("nan"))
            print(f"{c} {n:6d} {phi_opt/n:.6f}   {phi_c/n:.6f}      {t:.6f}   {phi_opt/n-t:+.6f}")


def cmd_small(c_list, n_list):
    print("c  n  LP*        dual_full   nu-form(n-maxP)  diff1     diff2      E0")
    for c in c_list:
        for n in n_list:
            for seed in (1, 2):
                E = er(n, c, seed)
                d = degs(n, E)
                lp1 = lp_ownership(n, E, d)
                lpf = lp_full_dual(n, E, d)
                lp2, nu, lam = lp_nu(n, E, d)
                e0 = e0_brute(n, E, d)
                ok = True
                rng = np.random.default_rng(7)
                for _ in range(60):
                    nu_r = np.array([rng.random() * (1.0 / (d[v] - 1) if d[v] >= 2 else 0.0)
                                     for v in range(n)])
                    if phi_of_nu(n, E, d, nu_r) > e0 + 1e-9:
                        ok = False
                lpr = lp_reduced(n, E)
                lpr = float(lpr[0]) if isinstance(lpr, (tuple, list)) else float(lpr)  # D-62 修复：lp_reduced 返回元组
                print(f"{c} {n:3d} {lp1:.6f} {lpf:.6f} {lp2:.6f} {lpr:.6f} "
                      f"{abs(lp1-lpf):.1e} {abs(lp1-lpr):.1e} {e0:4d} {ok}")


# ---------- 剖面泛函 ----------
def profile_lp(c, K=40):
    """max_u  sum_d pi_d (d-1) u_d - (1/(2c)) sum_{d,d'} w_d w_d' z_dd'
       s.t. z >= u_d, z >= u_d', 0 <= u_d <= 1/(d-1) (d>=2), u_d=0 (d<=1)."""
    d = np.arange(K + 1)
    from scipy.special import gammaln
    logpi = -c + d * np.log(c) - gammaln(d + 1.0)   # d=0 时 d*log c=0 须用 float 乘
    logpi[0] = -c
    pi = np.exp(logpi)
    w = pi * d
    iv = np.zeros(K + 1)
    iv[2:] = 1.0 / (d[2:] - 1)
    # 变量: u_0..u_K (K+1), z_dd' (K+1)^2
    P = (K + 1) ** 2
    N = (K + 1) + P

    def zi(a, b):
        return (K + 1) + a * (K + 1) + b

    r, cc, dd, bb = [], [], [], []

    def add(row, rhs):
        for j, a in row:
            r.append(len(bb))
            cc.append(j)
            dd.append(a)
        bb.append(rhs)

    for a in range(K + 1):
        for b in range(K + 1):
            add([(a, 1.0), (zi(a, b), -1.0)], 0.0)
            add([(b, 1.0), (zi(a, b), -1.0)], 0.0)
            add([(zi(a, b), -1.0)], 0.0)
    for a in range(2, K + 1):
        add([(a, 1.0)], float(iv[a]))
    for a in (0, 1):
        add([(a, 1.0)], 0.0)

    A = coo_matrix((dd, (r, cc)), shape=(len(bb), N)).tocsr()
    obj = np.zeros(N)
    obj[:K + 1] = -pi * np.maximum(d - 1, 0)
    for a in range(K + 1):
        for b in range(K + 1):
            obj[zi(a, b)] = w[a] * w[b] / (2 * c)
    res = linprog(obj, A_ub=A, b_ub=np.array(bb), bounds=[(0, None)] * N, method="highs")
    u = res.x[:K + 1]
    val = -res.fun
    return val, u


def cmd_profile(c_list, K):
    print("c  profile_val   theta_RS   diff        argmax_u[d]=u_d (d=2..8)")
    for c in c_list:
        val, u = profile_lp(c, K)
        t = THETA.get(c, float("nan"))
        print(f"{c} {val:.6f} {t:.6f} {val-t:+.6f}  " +
              " ".join(f"{u[d]:.3f}" for d in range(2, 9)))


if __name__ == "__main__":
    mode = sys.argv[1]
    if mode == "small":
        cmd_small([float(x) for x in sys.argv[2].split(",")],
                  [int(x) for x in sys.argv[3].split(",")])
    elif mode == "e0":
        cmd_e0check([float(x) for x in sys.argv[2].split(",")],
                    [int(x) for x in sys.argv[3].split(",")])
    elif mode == "type1":
        cmd_type1([float(x) for x in sys.argv[2].split(",")],
                  [int(x) for x in sys.argv[3].split(",")], int(sys.argv[4]))
    elif mode == "struct":
        cmd_struct(float(sys.argv[2]), int(sys.argv[3]))
    elif mode == "big":
        cmd_big([float(x) for x in sys.argv[2].split(",")],
                [int(x) for x in sys.argv[3].split(",")])
    else:
        cmd_profile([float(x) for x in sys.argv[2].split(",")], int(sys.argv[3]))
