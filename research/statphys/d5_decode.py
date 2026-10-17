# -*- coding: utf-8 -*-
"""R690: d=5 正则图 β*=15.5 处 q0 解码为删除集 —— 正则存在半支的构造验证。

R689: e(β)=⟨q0⟩=删除密度期望。本脚本: d=5 实例 β=15.5 处 BP 消息 → 顶点空概率
(删除概率) → 阈值解码(删 q0 最大者) → 验证余图伪森林 + 删除密度。
用法: python research/statphys/d5_decode.py [n]
"""
import sys, json
import numpy as np
sys.path.insert(0, r"D:/Users/15272/Desktop/AI4MATH")
from decycling.graphthy import graphs as gph
from decycling.statphys.cavity import instance_bp_build, instance_bp_run
from decycling.paths import out as out_path


def vertex_empty_prob(g, q0, qR, beta):
    """顶点空概率(删除概率), 用完整度数 d 个输入消息。"""
    n, src, dst, start = g["n"], g["src"], g["dst"], g["start"]
    Q = np.maximum(q0 + qR, 1e-300)
    lnQ = np.log(Q)
    r = (1.0 - q0) / Q
    # 每顶点 d 个输入消息
    Tsum = np.zeros(n); Rsum = np.zeros(n)
    np.add.at(Tsum, dst, lnQ)
    np.add.at(Rsum, dst, r)
    w0 = np.exp(-beta)
    wR = np.exp(Tsum)
    wX = wR * Rsum
    return w0 / np.maximum(w0 + wR + wX, 1e-300)


def is_pseudoforest(n, edges_keep):
    adj = [[] for _ in range(n)]
    for u, v in edges_keep:
        adj[u].append(v); adj[v].append(u)
    seen = [False] * n
    for s in range(n):
        if seen[s]:
            continue
        ce = 0; cv = 0; st = [s]; seen[s] = True
        while st:
            u = st.pop(); cv += 1
            for w in adj[u]:
                ce += 1
                if not seen[w]:
                    seen[w] = True; st.append(w)
        if ce // 2 > cv:
            return False
    return True


def main():
    d = 5
    beta = 15.5
    n = int(sys.argv[1]) if len(sys.argv) > 1 else 60
    res = []
    for seed in range(3):
        rng = np.random.default_rng(seed)
        lo, hi = gph.sample_regular_edges_swap(n, d, rng)
        u = lo.astype(np.int64); v = hi.astype(np.int64)
        g = instance_bp_build(n, u, v)
        q0, qR, iters, diff, conv = instance_bp_run(g, beta, seed=0, damp=0.4)
        p_del = vertex_empty_prob(g, q0, qR, beta)
        mean_del = float(p_del.mean())
        # 阈值解码: 删 p_del 最大的 k 个顶点 (k = 期望删除数)
        k = int(round(n * 0.37838))
        order = np.argsort(-p_del)
        S = set(order[:k].tolist())
        edges_keep = [(int(a), int(b)) for a, b in zip(u, v)
                      if a not in S and b not in S]
        # 重新编号
        keep = [i for i in range(n) if i not in S]
        remap = {vv: i for i, vv in enumerate(keep)}
        e2 = [(remap[a], remap[b]) for a, b in edges_keep]
        ok = is_pseudoforest(len(keep), e2)
        res.append({"seed": seed, "mean_del": mean_del, "k": k, "pf": ok,
                    "conv": bool(conv), "diff": float(diff)})
        print(f"seed={seed}: ⟨q0⟩={mean_del:.4f} (θ_RS=0.37838) 删{k}顶点 余图伪森林={ok} 收敛={conv}", flush=True)
    p = out_path("cavity", "d5_decode.json")
    with open(p, "w", encoding="utf-8") as f:
        json.dump(res, f, indent=1)
    print("->", p)


if __name__ == "__main__":
    main()
