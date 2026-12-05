# -*- coding: utf-8 -*-
"""R1518s 扫描 2：核类（每个非终端顶点度 >= 3）定向反例搜索，n=8..12 多重图。

核类定义：K = V \\ {g,a,b} 中每个顶点度 >= 3（等价于 m >= ceil((3(n-3)+d_g+d_a+d_b)/2)）。
构造：
  (1) 配置模型：K 上度 3（若 3|K| 奇则一个顶点度 4），随机配对（禁自环，允平行边）；
  (2) 再加随机额外边到目标 m（含终端边，允平行边）；故非终端度 >=3 恒成立；
  (3) m 从 mk=ceil(3(n-3)/2) 到 2n-4；
  (4) 另加结构化种子：K4⊔K4(n=8)、K_{3,3}+3 个孤立终端(n=9)、3×K4(n=12)、
      随机 3-正则图（n=8,10,12，非终端度=3）。
每个实例取 2 个有序终端三元组。判 S<=0、Delta>=0、Delta<=c_PS；E1 与 E3 互算。

跑法：python research/r1518s_scan2_kernel.py
输出：合并写入 research/r1518s_scan.json 的 "scan2_kernel" 键；日志 logs/r1518s_scan2.log
"""
from __future__ import annotations

import json
import os
import random
import sys
import time
from multiprocessing import Pool

HERE = os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path:
    sys.path.insert(0, HERE)

N_RANGE = (8, 9, 10, 11, 12)


def ceil_half(x):
    return (x + 1) // 2


def kernel_min_m(n):
    return ceil_half(3 * (n - 3))


# ------------------------------------------------------------------ 构造
def pair_stubs(stubs, rng, tries=80):
    for _ in range(tries):
        s = stubs[:]
        rng.shuffle(s)
        rem = s
        edges = []
        ok = True
        while rem:
            u = rem.pop()
            cand = [i for i, x in enumerate(rem) if x != u]
            if not cand:
                ok = False
                break
            j = rng.choice(cand)
            v = rem.pop(j)
            edges.append((u, v) if u < v else (v, u))
        if ok:
            return edges
    return None


def build_kernel_graph(n, m_target, terminals, rng):
    """返回 n 顶点、m_target 条边的多重图（平行边允许，无自环），非终端度 >=3。"""
    g, a, b = terminals
    K = [v for v in range(n) if v not in terminals]
    degs = {v: 3 for v in K}
    if (3 * len(K)) % 2 == 1:
        degs[rng.choice(K)] = 4
    stubs = []
    for v in K:
        stubs.extend([v] * degs[v])
    base = pair_stubs(stubs, rng)
    if base is None:
        return None
    mk = len(base)
    if m_target < mk:
        return None
    edges = list(base)
    for _ in range(m_target - mk):
        if rng.random() < 0.55:
            u = rng.choice(terminals)
            v = rng.randrange(n)
            for _try in range(20):
                if v != u:
                    break
                v = rng.randrange(n)
            if v == u:
                continue
        else:
            u = rng.randrange(n)
            v = rng.randrange(n - 1)
            if v >= u:
                v += 1
        edges.append((u, v) if u < v else (v, u))
    # 要求恰好 m_target 条（极少情况下 continue 丢了一条，补回）
    while len(edges) < m_target:
        u = rng.randrange(n)
        v = rng.randrange(n - 1)
        if v >= u:
            v += 1
        edges.append((u, v) if u < v else (v, u))
    return edges


def simple_from_pairs(pairs):
    return [(u, v) if u < v else (v, u) for u, v in pairs]


def make_instances():
    rng = random.Random(20251023)
    inst = []
    per_cell = 7
    for n in N_RANGE:
        lo = kernel_min_m(n)
        hi = 2 * n - 4
        for m in range(lo, hi + 1):
            made = 0
            attempts = 0
            while made < per_cell and attempts < 400:
                attempts += 1
                terminals = tuple(rng.sample(range(n), 3))
                edges = build_kernel_graph(n, m, terminals, rng)
                if edges is None or len(edges) != m:
                    continue
                # 校验核条件
                deg = [0] * n
                for (u, v) in edges:
                    deg[u] += 1
                    deg[v] += 1
                if any(deg[v] < 3 for v in range(n) if v not in terminals):
                    continue
                # 两个有序三元组：给定终端及其两个换序
                triples = [terminals,
                           (terminals[1], terminals[0], terminals[2])]
                inst.append(dict(n=n, m=m, edges=edges, triples=triples,
                                 kind="random_kernel", seed=None))
                made += 1
    # ---- 结构化种子
    def add_struct(name, n, edges, triples):
        deg = [0] * n
        for (u, v) in edges:
            deg[u] += 1
            deg[v] += 1
        for tr in triples:
            assert all(deg[v] >= 3 for v in range(n) if v not in tr), (name, tr)
        inst.append(dict(n=n, m=len(edges), edges=edges, triples=triples,
                         kind=name, seed=None))

    # K4 ⊔ K4, n=8, m=12=2n-4
    E = []
    for base in (0, 4):
        for i in range(4):
            for j in range(i + 1, 4):
                E.append((base + i, base + j))
    add_struct("K4+K4", 8, E, [(0, 1, 2), (0, 4, 5), (3, 6, 7)])
    # K_{3,3} + 3 孤立终端, n=9, m=9（终端必须是 3 个孤立点，否则非终端里会出现 K33 内度 3 顶点）
    E = [(i, 3 + j) for i in range(3) for j in range(3)]
    add_struct("K33+3iso", 9, E, [(6, 7, 8), (6, 8, 7)])
    # 3×K4, n=12, m=18 (2n-6)
    E = []
    for base in (0, 4, 8):
        for i in range(4):
            for j in range(i + 1, 4):
                E.append((base + i, base + j))
    add_struct("3K4", 12, E, [(0, 1, 2), (0, 4, 9), (3, 7, 11)])
    # 随机 3-正则图（networkx），n=8,10,12；m=3n/2
    try:
        import networkx as nx
        for n in (8, 10, 12):
            for seed in range(4):
                G = nx.random_regular_graph(3, n, seed=1000 + seed)
                E = simple_from_pairs([(u, v) for u, v in G.edges()])
                r2 = random.Random(7000 + n * 10 + seed)
                triples = [tuple(r2.sample(range(n), 3)) for _ in range(2)]
                add_struct("cubic3_n%d_s%d" % (n, seed), n, E, triples)
    except Exception as exc:  # pragma: no cover
        print("networkx 3-正则构造失败:", exc, flush=True)
    return inst


# ------------------------------------------------------------------ 单元
def _run_one(task):
    import numpy as np
    idx, rec = task
    from r1518s_engine import all_triples, enumerate_valid, sweep_from_dist, derive
    n = rec["n"]
    edges = rec["edges"]
    tri_all = all_triples(n)
    tset = []
    for tr in rec["triples"]:
        tset.append([int(np.where((tri_all[:, 0] == tr[0]) & (tri_all[:, 1] == tr[1])
                                  & (tri_all[:, 2] == tr[2]))[0][0])])
    t0 = time.time()
    ev = enumerate_valid(n, edges, want_masks=False, dedupe=True)
    rows = []
    for tr, tids in zip(rec["triples"], tset):
        tri = tri_all[tids]
        S, buck = sweep_from_dist(n, tri, ev["dist"])
        d = derive(S, buck)
        rows.append(dict(triple=[int(x) for x in tr], S=int(S[0]),
                         delta=int(d["delta"][0]),
                         c_SI=int(d["c_SI"][0]), c_T1T2=int(d["c_T1T2"][0]),
                         c_PT1=int(d["c_PT1"][0]), c_PT2=int(d["c_PT2"][0]),
                         c_PS=int(d["c_PS"][0]), c_PP=int(d["c_PP"][0]),
                         dcps=int(d["delta"][0]) - int(d["c_PS"][0]),
                         identity_ok=bool(d["identity_ok"])))
    # E3 对撞（同两组三元组）
    from r1518s_engine import E3_instance
    tri_used = np.array([tri_all[t][0] for t in tset], dtype=np.int64)
    r3 = E3_instance(n, edges, tri_used)
    e3_ok = True
    e3_buck_ok = True
    for j in range(len(rows)):
        if int(r3["S"][j]) != rows[j]["S"]:
            e3_ok = False
        b3 = r3["buck"][j]
        got = dict(c_SI=int(b3[0 * 5 + 4]), c_T1T2=int(b3[1 * 5 + 2]),
                   c_PT1=int(b3[3 * 5 + 1]), c_PT2=int(b3[3 * 5 + 2]),
                   c_PS=int(b3[3 * 5 + 0]), c_PP=int(b3[3 * 5 + 3]))
        for k, v in got.items():
            if rows[j][k] != v:
                e3_buck_ok = False
    return dict(idx=idx, n=n, m=len(edges), kind=rec["kind"],
                nvalid=int(ev["nvalid"]), nstates=len(ev["dist"]), nodes=int(ev["nodes"]),
                rows=rows, e3_S_ok=bool(e3_ok), e3_buck_ok=bool(e3_buck_ok),
                secs=round(time.time() - t0, 3))


def main():
    t_start = time.time()
    inst = make_instances()
    print("instances:", len(inst), flush=True)
    tasks = list(enumerate(inst))
    nproc = min(8, os.cpu_count() or 1)
    with Pool(nproc) as pool:
        res = pool.map(_run_one, tasks, chunksize=4)
    res.sort(key=lambda r: r["idx"])

    dec = [dict(inst=r["idx"], n=r["n"], m=r["m"], kind=r["kind"], nvalid=r["nvalid"],
                nstates=r["nstates"], **row, e3=int(r["e3_S_ok"]))
           for r in res for row in r["rows"]]
    agg = dict(
        n_instances=len(inst),
        n_graphs=len({(r["n"], tuple(sorted(r["edges"]))) for r in inst}),
        n_decisions=len(dec),
        instances_with_valid=sum(1 for r in res if r["nvalid"] > 0),
        s_pos=sum(1 for d in dec if d["S"] > 0),
        s_zero=sum(1 for d in dec if d["S"] == 0),
        s_neg=sum(1 for d in dec if d["S"] < 0),
        delta_neg=sum(1 for d in dec if d["delta"] < 0),
        delta_zero=sum(1 for d in dec if d["delta"] == 0),
        delta_pos=sum(1 for d in dec if d["delta"] > 0),
        dcps_pos=sum(1 for d in dec if d["dcps"] > 0),
        dcps_zero=sum(1 for d in dec if d["dcps"] == 0),
        maxS=max(d["S"] for d in dec), minS=min(d["S"] for d in dec),
        maxDelta=max(d["delta"] for d in dec), minDelta=min(d["delta"] for d in dec),
        maxDcPS=max(d["dcps"] for d in dec),
        identity_bad=sum(1 for d in dec if not d["identity_ok"]),
        e3_bad=sum(1 for d in dec if d["e3"] == 0),
        wall_s=round(time.time() - t_start, 2),
        verdict_CS="PASS(no counterexample)" if all(d["S"] <= 0 for d in dec) else "FAIL",
        verdict_delta="PASS" if all(d["delta"] >= 0 for d in dec) else "FAIL",
        verdict_delta_le_cPS="PASS" if all(d["dcps"] <= 0 for d in dec) else "FAIL",
    )
    by_n = {}
    for n in sorted({d["n"] for d in dec}):
        sub = [d for d in dec if d["n"] == n]
        by_n[str(n)] = dict(
            decisions=len(sub), instances=len({d["inst"] for d in sub}),
            s_pos=sum(1 for d in sub if d["S"] > 0),
            s_neg=sum(1 for d in sub if d["S"] < 0),
            delta_neg=sum(1 for d in sub if d["delta"] < 0),
            dcps_pos=sum(1 for d in sub if d["dcps"] > 0),
            maxS=max(d["S"] for d in sub), minS=min(d["S"] for d in sub),
            maxDelta=max(d["delta"] for d in sub),
            maxDcPS=max(d["dcps"] for d in sub),
        )
    by_m = {}
    for n in sorted({d["n"] for d in dec}):
        for m in sorted({d["m"] for d in dec if d["n"] == n}):
            sub = [d for d in dec if d["n"] == n and d["m"] == m]
            by_m["%d_%d" % (n, m)] = dict(
                decisions=len(sub), maxS=max(d["S"] for d in sub),
                minS=min(d["S"] for d in sub), maxDelta=max(d["delta"] for d in sub),
                maxDcPS=max(d["dcps"] for d in sub),
                all_zero=int(all(d["S"] == 0 for d in sub)))
    # specimen：最大 S / 最小 S / 最大 Delta / 最大 Delta-c_PS
    specimens = {}
    for key, fn in (("maxS", lambda d: d["S"]), ("minS", lambda d: -d["S"]),
                    ("maxDelta", lambda d: d["delta"]),
                    ("maxDcPS", lambda d: d["dcps"])):
        d = max(dec, key=fn)
        rec = inst[d["inst"]]
        specimens[key] = dict(inst=d["inst"], n=d["n"], m=d["m"], kind=d["kind"],
                              triple=d["triple"], S=d["S"], delta=d["delta"],
                              c_PS=d["c_PS"], dcps=d["dcps"], nvalid=d["nvalid"],
                              edges=rec["edges"])
    result = dict(agg=agg, by_n=by_n, by_m=by_m, specimens=specimens, decisions=dec)
    path = os.path.join(HERE, "r1518s_scan.json")
    data = {}
    if os.path.exists(path):
        try:
            data = json.load(open(path, encoding="utf-8"))
        except Exception:
            data = {}
    data["scan2_kernel"] = result
    with open(path, "w", encoding="utf-8") as f:
        json.dump(data, f, ensure_ascii=False, indent=1)
    print(json.dumps(agg, indent=1, ensure_ascii=False), flush=True)
    print("by_n:", json.dumps(by_n, ensure_ascii=False)[:1500], flush=True)
    print("written:", path, flush=True)


if __name__ == "__main__":
    main()