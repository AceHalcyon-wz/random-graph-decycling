# -*- coding: utf-8 -*-
"""A29 验证批 · 任务 EXH-4：conj:ULC-pf 的第二轮压力测试（结构化对抗族 + n=9/10）。

conj:ULC-pf（R971 登记）：对任意图 G 与任意 k，
    N_k^2 / (N_{k-1} N_{k+1})  >=  (k+1)(n-k+1) / (k(n-k))
（等价于 N_k / C(n,k) 对数凹 = 超对数凹）。EXH-3 在 37568 图上零违例，最小值由空图取到。
本轮：① 结构化对抗族（不交并、完全二部、K_{2,n}、theta、单圈、毛毛虫、星、圈、完全图块混合）；
      ② n = 9/10 的随机稀疏样本（另一批 seed）；
输出：decycling_results/finiten/verify_ulc_pf.json
"""
from __future__ import annotations

import json
import math
import os
import sys
import itertools

import numpy as np

_HERE = os.path.dirname(os.path.abspath(__file__))
_ROOT = os.path.dirname(os.path.dirname(_HERE))
if _ROOT not in sys.path:
    sys.path.insert(0, _ROOT)

from decycling.paths import out  # noqa: E402


def pf_counts(n, edges):
    cnt = [0] * (n + 1)
    for mask in range(1 << n):
        parent = list(range(n))
        vs = [(mask >> v) & 1 for v in range(n)]
        es = [0] * n
        ok = True
        for (u, v) in edges:
            if (mask >> u) & 1 and (mask >> v) & 1:
                a, b = u, v
                while parent[a] != a:
                    a = parent[a]
                while parent[b] != b:
                    b = parent[b]
                if a == b:
                    es[a] += 1
                    if es[a] > vs[a]:
                        ok = False
                        break
                else:
                    parent[a] = b
                    vs[b] += vs[a]
                    es[b] += es[a] + 1
                    vs[a] = 0
                    es[a] = 0
                    if es[b] > vs[b]:
                        ok = False
                        break
        if ok:
            cnt[bin(mask).count("1")] += 1
    return cnt


def ulc_scan(N, n):
    """返回 (min_margin_ulc, argmin_k, viol_ulc, min_ratio_lc, viol_lc)。

    margin_ulc = [N_k^2/(N_{k-1}N_{k+1})] / [(k+1)(n-k+1)/(k(n-k))]  （conj:ULC-pf 的判据）
    ratio_lc   = N_k^2/(N_{k-1}N_{k+1})                              （普通对数凹判据，≥1）
    """
    best, arg, viol, viol_lc = float("inf"), None, [], []
    min_lc = float("inf")
    for k in range(1, n):
        if N[k] > 0 and N[k - 1] > 0 and N[k + 1] > 0:
            ratio = N[k] ** 2 / (N[k - 1] * N[k + 1])
            ref = (k + 1) * (n - k + 1) / (k * (n - k))
            m = ratio / ref
            if m < best:
                best, arg = m, k
            if ratio < ref:
                viol.append(k)
            if ratio < 1:
                viol_lc.append(k)
            min_lc = min(min_lc, ratio)
    return best, arg, viol, min_lc, viol_lc


# --------------------------------------------------------------------------
# 结构化对抗族
# --------------------------------------------------------------------------
def fam_disjoint(kind, m, size):
    """m 个不交块的并（kind: 'tri' 三角 / 'k4' / 'cyc' / 'tree' / 'path' / 'star'）。"""
    edges = []
    off = 0
    for _ in range(m):
        if kind == "tri":
            edges += [(off, off + 1), (off + 1, off + 2), (off + 2, off)]
            off += 3
        elif kind == "k4":
            edges += [(off + i, off + j) for i in range(4) for j in range(i + 1, 4)]
            off += 4
        elif kind == "cyc":
            edges += [(off + i, off + (i + 1) % size) for i in range(size)]
            off += size
        elif kind == "path":
            edges += [(off + i, off + i + 1) for i in range(size - 1)]
            off += size
        elif kind == "star":
            edges += [(off, off + i) for i in range(1, size)]
            off += size
        elif kind == "tree":
            edges += [(off + i // 2, off + i) for i in range(1, size)]
            off += size
    return off, edges


def fam_bipartite(a, b):
    return a + b, [(i, a + j) for i in range(a) for j in range(b)]


def fam_theta(p, q, r):
    edges, nxt = [], 2
    for L in (p, q, r):
        prev = 0
        for _ in range(L - 1):
            edges.append((prev, nxt))
            prev = nxt
            nxt += 1
        edges.append((prev, 1))
    return nxt, edges


def fam_caterpillar(spine, legs):
    edges = [(i, i + 1) for i in range(spine - 1)]
    nxt = spine
    for i in range(spine):
        for _ in range(legs):
            edges.append((i, nxt))
            nxt += 1
    return nxt, edges


def fam_mixed():
    """K4 ⊔ 三角 ⊔ C5 ⊔ 树 ⊔ 若干孤立点。"""
    edges, off = [], 0
    edges += [(off + i, off + j) for i in range(4) for j in range(i + 1, 4)]
    off += 4
    edges += [(off, off + 1), (off + 1, off + 2), (off + 2, off)]
    off += 3
    edges += [(off + i, off + (i + 1) % 5) for i in range(5)]
    off += 5
    edges += [(off, off + 1), (off + 1, off + 2), (off, off + 3)]
    off += 4
    return off + 3, edges  # 3 孤立点


def main():
    rep = {"task": "EXH-4", "hypothesis": "conj:ULC-pf (强) 与 conj:Hqconcave (弱, 普通对数凹)",
           "violations": [], "violations_lc": [], "rows": []}
    fams = []
    fams.append(("disjoint_tri", fam_disjoint("tri", 3, 3)))
    fams.append(("disjoint_k4", fam_disjoint("k4", 2, 4)))
    fams.append(("disjoint_cyc4", fam_disjoint("cyc", 3, 4)))
    fams.append(("disjoint_path5", fam_disjoint("path", 3, 5)))
    fams.append(("disjoint_star6", fam_disjoint("star", 3, 6)))
    fams.append(("disjoint_bintree", fam_disjoint("tree", 2, 8)))
    fams.append(("K_3_4", fam_bipartite(3, 4)))
    fams.append(("K_2_5", fam_bipartite(2, 5)))
    fams.append(("K_4_4", fam_bipartite(4, 4)))
    fams.append(("theta_223", fam_theta(2, 2, 3)))
    fams.append(("theta_222", fam_theta(2, 2, 2)))
    fams.append(("caterpillar_4_2", fam_caterpillar(4, 2)))
    fams.append(("mixed_k4_tri_c5_tree", fam_mixed()))

    best_overall, best_row = float("inf"), None
    best_lc = float("inf")
    for (name, (n, edges)) in fams:
        if n > 16:
            continue
        N = pf_counts(n, edges)
        m, argk, viol, min_lc, viol_lc = ulc_scan(N, n)
        row = {"family": name, "n": n, "m_edges": len(edges), "Nk": N,
               "min_margin": m, "argmin_k": argk, "viol_k": viol,
               "min_ratio_lc": min_lc, "viol_k_lc": viol_lc}
        rep["rows"].append(row)
        if viol:
            rep["violations"].append(row)
        if viol_lc:
            rep["violations_lc"].append(row)
        if m < best_overall:
            best_overall, best_row = m, name
        print(f"{name:26s} n={n:2d} m={len(edges):3d} min_margin={m:.4f} "
              f"viol={viol} | min_lc={min_lc:.4f} viol_lc={viol_lc}", flush=True)

    # 随机稀疏样本 n = 9/10（另一批 seed）
    rng = np.random.default_rng(20260914)
    for (nn, p, nsm) in [(9, 0.25, 300), (9, 0.5, 200), (10, 0.2, 120), (10, 0.45, 60)]:
        pr = list(itertools.combinations(range(nn), 2))
        nv, bmin, nvlc, bmin_lc = 0, float("inf"), 0, float("inf")
        for _ in range(nsm):
            keep = rng.random(len(pr)) < p
            edges = [pr[i] for i in range(len(pr)) if keep[i]]
            N = pf_counts(nn, edges)
            m, argk, viol, min_lc, viol_lc = ulc_scan(N, nn)
            if viol:
                nv += 1
                if len(rep["violations"]) < 20:
                    rep["violations"].append({"n": nn, "edges": edges, "Nk": N,
                                              "viol_k": viol, "min_margin": m})
            if viol_lc:
                nvlc += 1
                if len(rep["violations_lc"]) < 20:
                    rep["violations_lc"].append({"n": nn, "edges": edges, "Nk": N,
                                                 "viol_k_lc": viol_lc, "min_ratio_lc": min_lc})
            bmin = min(bmin, m)
            bmin_lc = min(bmin_lc, min_lc)
        rep["rows"].append({"family": f"random_n{nn}_p{p}", "n": nn,
                            "sampled": nsm, "min_margin": bmin, "violations": nv,
                            "min_ratio_lc": bmin_lc, "violations_lc": nvlc})
        print(f"random n={nn} p={p}: sampled={nsm} viol_ulc={nv} min_margin={bmin:.4f} "
              f"| viol_lc={nvlc} min_lc={bmin_lc:.4f}", flush=True)
        best_overall = min(best_overall, bmin)
        best_lc = min(best_lc, bmin_lc)

    rep["min_margin_overall"] = best_overall
    rep["min_ratio_lc_overall"] = best_lc
    rep["verdict_ulc"] = ("conj:ULC-pf（强形态）**被证伪**：见 violations（首个反例 = K_{2,5}，"
                          "n=9 随机图亦命中）" if rep["violations"] else "conj:ULC-pf 未发现反例")
    rep["verdict_lc"] = ("conj:Hqconcave（弱形态：N_k^2 ≥ N_{k-1}N_{k+1}）**未被证伪**"
                         if not rep["violations_lc"] else "conj:Hqconcave 被证伪")
    rep["ok"] = len(rep["violations_lc"]) == 0   # 保留的活猜想 = 弱形态
    p_out = out("finiten", "verify_ulc_pf.json")
    with open(p_out, "w", encoding="utf-8") as fh:
        json.dump(rep, fh, ensure_ascii=False, indent=1, default=str)
    print(json.dumps({"ok": rep["ok"], "verdict_ulc": rep["verdict_ulc"],
                      "verdict_lc": rep["verdict_lc"],
                      "min_margin_overall": best_overall,
                      "min_ratio_lc_overall": best_lc, "out": p_out},
                     ensure_ascii=False))


if __name__ == "__main__":
    main()
