"""R1087: (U) 的"逐步扩展比"规范形 —— 三条独立核验。

(A) 扩展判据引理（精确、逐图穷举）：
    A 伪森林、v∉A，Y_1..Y_t = G[A] 中被 v 触及的分量、d_i=|N(v)∩Y_i|、c(Y)=e_Y-|Y|+1。
    则 G[A∪{v}] 伪森林  <=>  ∀i: d_i <= 2 - c(Y_i)。
    穷举 n<=6 全部图 × 全部 A × 全部 v，与"逐分量 e<=v"暴力逐位比对。

(B) 扩展计数恒等式：sum_{A in A_k} g(A) = (k+1)*|A_{k+1}|，其中 g(A)=#扩展。
    同一穷举中逐位核验。

(C) min g 与 avg g：验证"每个 k<k_max 的伪森林 k-集至少有一个扩展"（cliff 不存在），
    并给出 avg g 的量级。

(D) R_n := max_k log(N_k/N_{k+1})（逐步扩展比）在精确谱上的读数（c=3: n=26/28/30；c=4: n=24）。
    (U) 的斜率半边 <=> R_n <= beta*（+o(1)）；无需 secant 窗口、无需 J-窗。
"""
import sys, os, json, glob, itertools
import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))


def out(sub, name):
    d = os.path.join(ROOT, "decycling_results", sub)
    os.makedirs(d, exist_ok=True)
    return os.path.join(d, name)


def pf_components(n, edges, mask):
    """返回 G[mask] 各分量的 (v_Y, e_Y)；对非伪森林返回 None。"""
    par = list(range(n))

    def f(x):
        while par[x] != x:
            par[x] = par[par[x]]
            x = par[x]
        return x

    for (a, b) in edges:
        if ((mask >> a) & 1) and ((mask >> b) & 1):
            ra, rb = f(a), f(b)
            if ra != rb:
                par[ra] = rb
    vY = {}
    for i in range(n):
        if (mask >> i) & 1:
            r = f(i)
            vY[r] = vY.get(r, 0) + 1
    eY = {r: 0 for r in vY}
    for (a, b) in edges:
        if ((mask >> a) & 1) and ((mask >> b) & 1):
            eY[f(a)] += 1
    comps = {}
    for r in vY:
        comps[r] = (vY[r], eY[r])
    ok = all(e <= v for (v, e) in comps.values())
    return comps if ok else None


def is_pf(n, edges, mask):
    return pf_components(n, edges, mask) is not None


def crit_ext(n, edges, A, v):
    """扩展判据（正确形态）：设 Y_1..Y_t = G[A] 中被 v 触及的分量、d_i=|N(v)∩Y_i|、
    c_i = e_i-|Y_i|+1。则 G[A∪{v}] 伪森林 <=> sum_i c_i + sum_i d_i - t <= 1
    <=>  d_A(v) - t_A(v) + u_A(v) <= 1   (u = 被触及的单环分量数)。
    （旧版逐分量判据 d_i<=2-c_i 只在 t=1 时正确 —— t>=2 时被自动合并的环数漏算。）"""
    par = list(range(n))

    def f(x):
        while par[x] != x:
            par[x] = par[par[x]]
            x = par[x]
        return x
    for (a, b) in edges:
        if ((A >> a) & 1) and ((A >> b) & 1):
            ra, rb = f(a), f(b)
            if ra != rb:
                par[ra] = rb
    vY, eY = {}, {}
    for i in range(n):
        if (A >> i) & 1:
            r = f(i)
            vY[r] = vY.get(r, 0) + 1
    for r in vY:
        eY[r] = 0
    for (a, b) in edges:
        if ((A >> a) & 1) and ((A >> b) & 1):
            eY[f(a)] += 1
    d = {}
    for (a, b) in edges:
        if a == v and ((A >> b) & 1):
            r = f(b)
            d[r] = d.get(r, 0) + 1
        if b == v and ((A >> a) & 1):
            r = f(a)
            d[r] = d.get(r, 0) + 1
    t = len(d)
    cyc = sum(eY[r] - vY[r] + 1 for r in d)
    return (cyc + sum(d.values()) - t) <= 1


def exhaustive(nmax, res):
    bad_A = bad_B = 0
    nA = nv = 0
    min_g_report = []
    for n in range(2, nmax + 1):
        pairs = list(itertools.combinations(range(n), 2))
        for emask in range(1 << len(pairs)):
            edges = [pairs[i] for i in range(len(pairs)) if (emask >> i) & 1]
            # Npf[k] and per-A extension counts
            Nk = np.zeros(n + 1, dtype=np.int64)
            pfmasks = [[] for _ in range(n + 1)]
            for A in range(1 << n):
                k = bin(A).count("1")
                if is_pf(n, edges, A):
                    Nk[k] += 1
                    pfmasks[k].append(A)
            # (A)+(B)
            for k in range(n + 1):
                if Nk[k] == 0:
                    continue
                tot = 0
                for A in pfmasks[k]:
                    g = 0
                    for v in range(n):
                        if (A >> v) & 1:
                            continue
                        brute = is_pf(n, edges, A | (1 << v))
                        crit = crit_ext(n, edges, A, v)
                        if brute != crit:
                            bad_A += 1
                            if bad_A <= 3:
                                print("  LEMMA MISMATCH n=%d edges=%s A=%s v=%d brute=%s crit=%s"
                                      % (n, edges, bin(A), v, brute, crit), flush=True)
                        if brute:
                            g += 1
                    nA += 1
                    nv += g
                    tot += g
                if k + 1 <= n:
                    if tot != (k + 1) * Nk[k + 1]:
                        bad_B += 1
                        if bad_B <= 3:
                            print("  IDENTITY FAIL n=%d k=%d sum_g=%d (k+1)N=%d"
                                  % (n, k, tot, (k + 1) * Nk[k + 1]), flush=True)
            # (C) min g over k < k_max
            kmax = max(k for k in range(n + 1) if Nk[k] > 0)
            for k in range(kmax):
                if Nk[k] == 0:
                    continue
                gmin = 10**9
                gsum = 0
                for A in pfmasks[k]:
                    g = sum(1 for v in range(n) if not ((A >> v) & 1) and is_pf(n, edges, A | (1 << v)))
                    gmin = min(gmin, g)
                    gsum += g
                min_g_report.append((n, k, gmin, gsum / Nk[k], Nk[k], Nk[k + 1]))
        print("n=%d done: lemma-ok=%s identity-ok=%s" % (n, bad_A == 0, bad_B == 0), flush=True)
    res["A_lemma_mismatch"] = bad_A
    res["B_identity_fail"] = bad_B
    res["A_pairs_checked"] = nA
    # min/avg g summary
    mn = min(r[2] for r in min_g_report)
    res["C_min_g_over_all"] = int(mn)
    res["C_rows"] = len(min_g_report)
    agg = {}
    for (n, k, gmin, gavg, Nk, Nk1) in min_g_report:
        agg.setdefault(n, []).append((k, gmin, round(gavg, 3)))
    res["C_table"] = {str(k): v for k, v in sorted(agg.items())}
    return res


def ratio_readings(res):
    specs = []
    for n, tag in ((26, "c30"), (28, "c30"), (30, "c30"), (24, "c40")):
        pats = ["decycling_results/finiten/pf_entropy_exact_n%d_%s_*.json" % (n, tag),
                "decycling_results/finiten/pf_lean_n%d_%s_*.json" % (n, tag)]
        fs = []
        for p in pats:
            fs += glob.glob(os.path.join(ROOT, p))
        specs.append((n, tag, sorted(fs)))
    rows = []
    for (n, tag, fs) in specs:
        if not fs:
            continue
        c = 4.0 if tag == "c40" else 3.0
        beta = 23.14 if tag == "c40" else 44.0
        Rmax = -1e9
        ratios_all = []
        for f in fs:
            d = json.load(open(f, encoding="utf-8"))
            N = np.array(d["Npf"], dtype=float)
            k = np.arange(len(N))
            m = (N > 0) & (np.r_[N[1:], 0.0] > 0)
            if m.sum() == 0:
                continue
            lg = np.log(N[m] / N[m][1:]) if False else np.log(N[m]) - np.log(np.r_[N[1:], 0.0][m])
            Rmax = max(Rmax, float(lg.max()))
            ratios_all.append(lg)
        allr = np.concatenate(ratios_all) if ratios_all else np.array([0.0])
        rows.append({"n": n, "c": c, "seeds": len(fs), "beta_star": beta,
                     "Rmax_max_over_seeds": round(Rmax, 4),
                     "Rmax_mean_of_seeds": round(float(np.mean([r.max() for r in ratios_all])), 4),
                     "ratio_mean": round(float(allr.mean()), 4),
                     "ratio_p95": round(float(np.percentile(allr, 95)), 4),
                     "ratio_min": round(float(allr.min()), 4),
                     "margin_beta_over_R": round(beta / Rmax, 1)})
        print("n=%2d c=%.0f seeds=%2d  R_n(max over seeds)=%.4f  ratio_mean=%.3f  beta*=%.2f  margin=%.1fx"
              % (n, c, len(fs), Rmax, allr.mean(), beta, beta / Rmax), flush=True)
    res["D_ratio"] = rows
    return res


if __name__ == "__main__":
    res = {}
    mode = sys.argv[1] if len(sys.argv) > 1 else "all"
    if mode in ("all", "exh"):
        nmax = int(sys.argv[2]) if len(sys.argv) > 2 else 6
        exhaustive(nmax, res)
    if mode in ("all", "ratio"):
        ratio_readings(res)
    p = out("finiten", "pf_ext_lemma.json")
    with open(p, "w", encoding="utf-8") as fh:
        json.dump(res, fh, indent=1, ensure_ascii=False)
    print("saved", p, flush=True)
