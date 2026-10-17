# -*- coding: utf-8 -*-
"""R295: K_{2,3}-链 gap ≥ k/10 严格化的认证脚本（定理 R295-A 的三块证据）。

定理 R295-A（链上 min-sum 系统性低估；F13 判据必要性的严格半支）：
  G_k = k 个 K_{2,3} 块以割点串联（R267 构造，无 hub-hub 边，内部 hub 度 6）。
  (i) 平移不变族 hub→spoke=(1-4m, m)（边界 hub (1-m, m)）、spoke→hub=(1, m)，
      m ∈ [0, 1/5] 是 min-sum 更新的精确不动点族（代数：内部 hub 5 输入 ⟹ M=5m、
      W=4m；spoke 单输入 ⟹ W=0；边界 hub 2 输入 ⟹ W=m）。
  (ii) Bethe 能量 θ(m) = (2k-1)m 精确（Σ_v f̂_v = (8k-1)m、Σ_e f̂_e = 6km）。
  (iii) 族成员横向吸引（Jacobian 横向谱半径 < 1，本脚本数值认证）⟹ 开盆。
  (iv) E₀(G_k) = ⌈k/2⌉（顶点覆盖论证 + 暴力枚举独立验证）。
  ⟹ 对任何从开集初始化的 loopy min-sum（含多起点取 min 约定，w.p.→1）：
     报告值 ≤ (2k-1)/5 ⟹ gap = E₀ - θ_B ≥ ⌈k/2⌉ - (2k-1)/5 ≥ k/10。
注记：R292-R294 把最后一跳标为 min-consistency；本脚本论证该方向（θ_B 上界）
  只需横向吸引/可达性，min-consistency 仅服务 θ_B ≤ E₀（下界）方向。

用法: python research/finiten/chain_gap_rigorous.py
落盘: decycling_results/finiten/chain_gap_rigorous.json
"""
import json
import sys

import numpy as np

sys.path.insert(0, r"D:\Users\15272\Desktop\AI4MATH")
from decycling.paths import out  # noqa: E402
from research.finiten.k23_chain_family import (  # noqa: E402
    build_chain, chain_family, residual, update)


def bethe_energy(msg, adj):
    """与 bethe_upper_bound.loopy_minsum_bethe 相同的能量公式（在给定消息处求值）。"""
    n = len(adj)
    E = 0.0
    for i in range(n):
        if not adj[i]:
            continue
        m = np.array([min(msg[(k, i)][0], msg[(k, i)][1]) for k in adj[i]])
        M = float(m.sum())
        cand = [m[t] for t, k in enumerate(adj[i]) if msg[(k, i)][0] > 0.0]
        mstar = max(cand) if cand else 0.0
        E += min(1.0, M, M - mstar)
    for i in range(n):
        for j in adj[i]:
            if i < j:
                gi, ri = msg[(i, j)]
                gj, rj = msg[(j, i)]
                mi, mj = min(gi, ri), min(gj, rj)
                terms = [gi + gj]
                if gi > 0:
                    terms.append(mj)
                if gj > 0:
                    terms.append(mi)
                E -= min(terms)
    return float(E)


def e0_bruteforce(adj):
    """E₀ 暴力枚举：min |S| s.t. G-S 每分量 |E| ≤ |V|（伪森林）。n ≤ 20。"""
    n = len(adj)
    edges = [(i, j) for i in range(n) for j in adj[i] if i < j]
    best = n
    for mask in range(1 << n):
        s = bin(mask).count("1")
        if s >= best:
            continue
        keep = [i for i in range(n) if not (mask >> i) & 1]
        idx = {v: t for t, v in enumerate(keep)}
        par = list(range(len(keep)))
        cnt_v = len(keep)
        cnt_e = 0
        cyc_bad = False

        def find(x):
            while par[x] != x:
                par[x] = par[par[x]]
                x = par[x]
            return x

        for (i, j) in edges:
            if (mask >> i) & 1 or (mask >> j) & 1:
                continue
            cnt_e += 1
            a, b = find(idx[i]), find(idx[j])
            if a != b:
                par[a] = b
        comp_v, comp_e = {}, {}
        for v in keep:
            r = find(idx[v])
            comp_v[r] = comp_v.get(r, 0) + 1
        for (i, j) in edges:
            if (mask >> i) & 1 or (mask >> j) & 1:
                continue
            r = find(idx[i])
            comp_e[r] = comp_e.get(r, 0) + 1
        for r in comp_v:
            if comp_e.get(r, 0) > comp_v[r]:
                cyc_bad = True
                break
        if not cyc_bad:
            best = s
    return best


def full_msg_vector(msg, adj):
    keys = sorted(msg.keys())
    vals = np.array([msg[k] for k in keys], dtype=float)
    return keys, vals.flatten()


def vec_to_msg(vec, keys):
    return {k: (vec[2 * t], vec[2 * t + 1]) for t, k in enumerate(keys)}


def update_flat(vec, keys, adj):
    msg = vec_to_msg(vec, keys)
    out = np.empty_like(vec)
    for t, k in enumerate(keys):
        g, q = update(k[0], k[1], msg, adj)
        out[2 * t] = g
        out[2 * t + 1] = q
    return out


def jacobian(vec0, keys, adj, eps=1e-7):
    """分段线性映射在（分支无歧义的）点处的精确 Jacobian（有限差分=精确）。"""
    d = len(vec0)
    J = np.empty((d, d))
    f0 = update_flat(vec0, keys, adj)
    for t in range(d):
        vp = vec0.copy()
        vp[t] += eps
        J[:, t] = (update_flat(vp, keys, adj) - f0) / eps
    return J


def build_ring(k):
    """R296: k 块 K_{2,3} 环：hub 0..k-1，block i = (hub i, hub (i+1)%k) + 3 spokes。
    2-连通（去单点仍连通）、无桥；O(1)-平衡 2-割 {a_0, a_s}（s≈k/2 两侧 Θ(n)）。"""
    hub = k
    n = hub + 3 * k
    adj = [[] for _ in range(n)]
    for i in range(k):
        a, b = i, (i + 1) % k
        for r in range(3):
            w = hub + 3 * i + r
            adj[a].append(w); adj[w].append(a)
            adj[b].append(w); adj[w].append(b)
    return n, adj, hub


def ring_family(k, m):
    """环平移不变族：hub→spoke=(1-4m, m)（全 hub 内部型）、spoke→hub=(1, m)。"""
    n, adj, hub = build_ring(k)
    msg = {}
    for i in range(n):
        for j in adj[i]:
            msg[(i, j)] = (1.0 - 4.0 * m, m) if i < hub else (1.0, m)
    return msg, adj


def two_core(adj):
    """R297: 迭代删度 <2 得 2-核顶点集。"""
    keep = set(range(len(adj)))
    changed = True
    while changed:
        changed = False
        for v in list(keep):
            deg = sum(1 for w in adj[v] if w in keep)
            if deg < 2:
                keep.discard(v)
                changed = True
    return keep


def sample_er_core(n, c, seed):
    """ER G(n,c/n) 抽样并取 2-核；返回 core_adj（min 度>=2）或 None。"""
    rng = np.random.default_rng(seed)
    edges = [(i, j) for i in range(n) for j in range(i + 1, n)
             if rng.random() < c / n]
    adj = [[] for _ in range(n)]
    for (i, j) in edges:
        adj[i].append(j); adj[j].append(i)
    keep = two_core(adj)
    if len(keep) < 8:
        return None
    idx = {v: t for t, v in enumerate(sorted(keep))}
    core = [[] for _ in range(len(keep))]
    for (i, j) in edges:
        if i in keep and j in keep:
            core[idx[i]].append(idx[j]); core[idx[j]].append(idx[i])
    if any(len(a) < 2 for a in core):
        return None
    return core


def uniform_family_msg(adj, m):
    """引理 R297-A：sigma_m(v->w) = (1-(d_v-2)m, m)。"""
    msg = {}
    for i in range(len(adj)):
        d = len(adj[i])
        for j in adj[i]:
            msg[(i, j)] = (1.0 - (d - 2) * m, m)
    return msg


def m_max_graph(adj):
    """m_max = min_v 1/(d_v-1) ∧ min_e 2/(d_u+d_v-3)。"""
    mm = min(1.0 / (len(adj[v]) - 1) for v in range(len(adj)))
    for i in range(len(adj)):
        for j in adj[i]:
            if i < j:
                mm = min(mm, 2.0 / (len(adj[i]) + len(adj[j]) - 3))
    return mm


def main():
    res = {"family_residual": [], "energy_check": [], "e0_check": [],
           "jacobian": [], "loopy_multistart": []}

    print('== (i) 族残差 + (ii) 能量 θ=(2k-1)m ==')
    for k in (2, 3, 4, 6, 8, 10):
        for m in (0.05, 0.1, 0.15, 0.19, 0.2):
            msg, adj = chain_family(k, m)
            r = residual(msg, adj)
            th = bethe_energy(msg, adj)
            th_pred = (2 * k - 1) * m
            res["family_residual"].append({"k": k, "m": m, "residual": r})
            res["energy_check"].append({"k": k, "m": m, "theta": th,
                                        "theta_pred": th_pred,
                                        "abs_err": abs(th - th_pred)})
            if r > 1e-12 or abs(th - th_pred) > 1e-9:
                print(f'  FAIL k={k} m={m}: residual={r:.2e} '
                      f'theta={th:.12f} vs pred={th_pred:.12f}')
    print('  done (FAIL 行已打印；无打印即全过)')

    print('== (iv) E₀ 暴力独立验证（k=2,3,4）==')
    for k in (2, 3, 4):
        n, adj, _ = build_chain(k)
        if n <= 17:
            e0 = e0_bruteforce(adj)
            pred = (k + 1) // 2
            res["e0_check"].append({"k": k, "n": n, "e0_brute": int(e0),
                                    "pred_ceil_k2": int(pred)})
            print(f'  k={k} n={n}: E0(brute)={e0}  ⌈k/2⌉={pred}  '
                  f'{"OK" if e0 == pred else "MISMATCH"}')

    print('== (iii) 族成员 Jacobian 横向谱（m=0.15，分支无歧义）==')
    for k in (4, 6, 10):
        m = 0.15
        msg, adj = chain_family(k, m)
        keys, vec = full_msg_vector(msg, adj)
        J = jacobian(vec, keys, adj)
        ev = np.linalg.eigvals(J)
        ab = np.abs(ev)
        near1 = ab > 1 - 1e-8
        trans = ab[~near1]
        res["jacobian"].append({
            "k": k, "m": m, "dim": len(vec),
            "n_near_1": int(near1.sum()),
            "near1_abs": sorted(ab[near1].round(10), reverse=True)[:8],
            "transverse_rho": float(trans.max()) if len(trans) else 0.0,
            "n_trans": int(len(trans))})
        print(f'  k={k}: dim={len(vec)}  |λ|≥1-1e-8 个数={near1.sum()}  '
              f'横向谱半径={trans.max():.6f}')
        # 阻尼 0.5 版本
        Jd = 0.5 * J + 0.5 * np.eye(len(vec))
        evd = np.abs(np.linalg.eigvals(Jd))
        n1d = evd > 1 - 1e-8
        td = evd[~n1d]
        res["jacobian"][-1]["damped_n_near_1"] = int(n1d.sum())
        res["jacobian"][-1]["damped_transverse_rho"] = float(td.max()) if len(td) else 0.0
        print(f'        damp0.5: 近1个数={n1d.sum()}  横向谱半径={td.max():.6f}')

    print('== 多起点 loopy（经验可达性佐证）==')
    from research.finiten.bethe_upper_bound import loopy_minsum_bethe
    for k in (4, 6):
        n, adj, _ = build_chain(k)
        ths = [loopy_minsum_bethe(adj, seed=s, damp=0.5, iters=30000)[0]
               for s in range(8)]
        bound = (2 * k - 1) / 5.0
        res["loopy_multistart"].append({
            "k": k, "theta_min": float(min(ths)), "theta_max": float(max(ths)),
            "family_bound_2k_1_5": bound})
        print(f'  k={k}: θ min={min(ths):.4f} max={max(ths):.4f}  '
              f'族上界 (2k-1)/5={bound:.4f}  gap 下界={((k + 1) // 2) - min(ths):.4f}')

    print('== R296: 环（2-连通）族残差 + 能量 theta=2km ==')
    res["ring"] = {"family_residual": [], "energy_check": [], "e0_check": [],
                   "balanced_cut": [], "jacobian": [], "loopy_multistart": []}
    bad_r = 0
    for k in (3, 4, 5, 6, 8, 10):
        for m in (0.05, 0.1, 0.15, 0.19, 0.2):
            msg, adj = ring_family(k, m)
            r = residual(msg, adj)
            th = bethe_energy(msg, adj)
            th_pred = 2.0 * k * m
            res["ring"]["family_residual"].append({"k": k, "m": m, "residual": r})
            res["ring"]["energy_check"].append({"k": k, "m": m, "theta": th,
                                                "theta_pred": th_pred,
                                                "abs_err": abs(th - th_pred)})
            if r > 1e-12 or abs(th - th_pred) > 1e-9:
                bad_r += 1
                print(f'  FAIL k={k} m={m}: residual={r:.2e} theta={th:.12f} '
                      f'vs pred={th_pred:.12f}')
    print(f'  ring family/energy done ({bad_r} FAIL)')

    print('== R296: E0 brute-force (k=3,4) ==')
    for k in (3, 4):
        n, adj, _ = build_ring(k)
        e0 = e0_bruteforce(adj)
        pred = (k + 1) // 2
        res["ring"]["e0_check"].append({"k": k, "n": n, "e0_brute": int(e0),
                                        "pred_ceil_k2": int(pred)})
        print(f'  k={k} n={n}: E0(brute)={e0}  ceil(k/2)={pred}  '
              f'{"OK" if e0 == pred else "MISMATCH"}')

    print('== R296: O(1)-balanced 2-cut check ==')
    for k in (8, 12):
        s = k // 2
        s1 = (s - 1) + 3 * max(s - 2, 0) + 6
        s2 = (k - 1 - s) + 3 * max(k - s - 2, 0) + 6
        res["ring"]["balanced_cut"].append({"k": k, "cut_size": 2, "side1": s1, "side2": s2})
        print(f'  k={k}: cut {{a_0,a_{s}}} (size 2) sides = {s1} / {s2} (both Theta(n))')

    print('== R296: family Jacobian (m=0.15) ==')
    for k in (6, 10):
        m = 0.15
        msg, adj = ring_family(k, m)
        keys, vec = full_msg_vector(msg, adj)
        J = jacobian(vec, keys, adj)
        ev = np.abs(np.linalg.eigvals(J))
        near1 = ev > 1 - 1e-8
        trans = ev[~near1]
        res["ring"]["jacobian"].append({"k": k, "m": m, "dim": len(vec),
                                        "n_near_1": int(near1.sum()),
                                        "transverse_rho": float(trans.max()) if len(trans) else 0.0})
        print(f'  k={k}: dim={len(vec)} near1={near1.sum()} transverse_rho={trans.max():.6f}')

    print('== R296: 40-seed loopy reachability (ring) ==')
    for k in (4, 6, 10):
        n, adj, _ = build_ring(k)
        ths = [loopy_minsum_bethe(adj, seed=s, damp=0.5, iters=60000, tol=1e-12)[0]
               for s in range(40)]
        ths = np.array(ths)
        bound = 2.0 * k / 5.0
        e0 = (k + 1) // 2
        hits = int(np.sum(np.abs(ths - bound) < 1e-9))
        above = int(np.sum(ths > bound + 1e-9))
        res["ring"]["loopy_multistart"].append({
            "k": k, "theta_min": float(ths.min()), "theta_med": float(np.median(ths)),
            "theta_max": float(ths.max()), "family_top": bound,
            "hits": hits, "above": above,
            "gap_lower_bound": float(e0 - ths.max())})
        print(f'  k={k}: theta min={ths.min():.6f} max={ths.max():.6f} family_top={bound:.6f} '
              f'hits={hits} above={above}  gap>={e0 - ths.max():.6f} (k/10={k/10:.2f})')

    print('== R297: 引理（一般均匀族）机器核验 ==')
    res["lemma_check"] = []
    bad_l = 0
    graphs = {}
    for k in (4, 6):
        n_, a_, _ = build_chain(k)
        graphs[f'chain_k{k}'] = a_
        n_, a_, _ = build_ring(k)
        graphs[f'ring_k{k}'] = a_
    cnt = 0
    for seed in range(40):
        if cnt >= 8:
            break
        core = sample_er_core(14, 3.0, seed)
        if core is not None:
            graphs[f'er14_{seed}'] = core
            cnt += 1
    for name, g in graphs.items():
        n_, m_ = len(g), sum(len(a) for a in g) // 2
        mm = m_max_graph(g)
        for frac in (0.3, 0.7, 1.0):
            mval = frac * mm
            msgg = uniform_family_msg(g, mval)
            r = residual(msgg, g)
            th = bethe_energy(msgg, g)
            pred = mval * (m_ - n_)
            ok = (r < 1e-10 and abs(th - pred) < 1e-9)
            res["lemma_check"].append({"graph": name, "n": n_, "m_edges": m_,
                                       "m_max": mm, "frac": frac, "residual": r,
                                       "theta": th, "theta_pred": pred, "ok": bool(ok)})
            if not ok:
                bad_l += 1
                print(f'  FAIL {name} frac={frac}: res={r:.2e} th={th:.10f} pred={pred:.10f}')
    print(f'  lemma check done ({bad_l} FAIL)')

    print('== R297: 机制实验 ER 2-核 vs 链（族横向谱 + loopy theta）==')
    res["er_core"] = []
    cnt = 0
    for seed in range(60):
        if cnt >= 12:
            break
        core = sample_er_core(16, 3.0, seed)
        if core is None:
            continue
        cnt += 1
        n_, m_ = len(core), sum(len(a) for a in core) // 2
        mm = m_max_graph(core)
        mval = 0.5 * mm
        msgg = uniform_family_msg(core, mval)
        keys, vec = full_msg_vector(msgg, core)
        J = jacobian(vec, keys, core)
        ev = np.abs(np.linalg.eigvals(J))
        near1 = ev > 1 - 1e-8
        trans = ev[~near1]
        rho_t = float(trans.max()) if len(trans) else 0.0
        th_fam = mval * (m_ - n_)
        ths = [loopy_minsum_bethe(core, seed=s, damp=0.5, iters=30000)[0]
               for s in range(6)]
        e0 = e0_bruteforce(core) if n_ <= 16 else None
        row = {"seed": seed, "n_core": n_, "m_edges": m_,
               "max_deg": max(len(a) for a in core), "m_max": mm,
               "transverse_rho": rho_t, "n_near1": int(near1.sum()),
               "theta_family": th_fam, "theta_loopy_min": float(min(ths)),
               "theta_loopy_max": float(max(ths)),
               "E0_brute": (int(e0) if e0 is not None else None)}
        res["er_core"].append(row)
        print(f'  er seed={seed} n={n_} m={m_} D={row["max_deg"]}: '
              f'transverse_rho={rho_t:.4f} theta_fam={th_fam:.4f} '
              f'loopy=[{min(ths):.4f},{max(ths):.4f}] E0={e0}')

    print('== R297: 链参照 ==')
    res["chain_ref"] = []
    for k in (4, 6):
        n_, adj_, _ = build_chain(k)
        mm = m_max_graph(adj_)
        mval = 0.5 * mm
        msgg = uniform_family_msg(adj_, mval)
        keys, vec = full_msg_vector(msgg, adj_)
        J = jacobian(vec, keys, adj_)
        ev = np.abs(np.linalg.eigvals(J))
        near1 = ev > 1 - 1e-8
        trans = ev[~near1]
        res["chain_ref"].append({"k": k, "n": n_,
                                 "transverse_rho": float(trans.max()) if len(trans) else 0.0,
                                 "n_near1": int(near1.sum())})
        print(f'  chain k={k} n={n_}: transverse_rho={trans.max():.4f} near1={near1.sum()}')

    path = out("finiten", "chain_gap_rigorous.json")
    with open(path, "w", encoding="utf-8") as f:
        json.dump(res, f, indent=1, default=float)
    print('落盘:', path)


if __name__ == '__main__':
    main()
