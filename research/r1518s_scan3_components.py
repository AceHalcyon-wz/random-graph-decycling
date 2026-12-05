# -*- coding: utf-8 -*-
"""R1518s 扫描 3：单边翻转图分量律大样本验证。

单边翻转图：顶点 = 合法二染 mask（A/B 均为森林），边 = 相差一条边颜色（mask XOR 2^i）
的两顶点（两端都合法）。按连通分量分解，逐分量算
    S_comp     = sum_{染色 in comp} eta(tA,tB)
    Delta_comp = c_SI - c_T1T2 - c_PT1 - c_PT2  （桶只计分量内染色）
并检验：非平凡分量（size>=2）是否恒有 S_comp<=0、Delta_comp>=0、Delta_comp<=c_PS？
（分量律若成立则 (CS) 化归局部；r1517h 在小样本上观察到 S_comp<=0。）

实例类别（合计 60+）：
  A. m=2n-4 随机连通简单图（n=7..10）        B. m=2n-5 随机连通简单图（n=7..10）
  C. 核类（非终端度>=3，n=8..10）             D. 随机多重图（含平行边，n=6..9）
  E. 结构化：K_{2,8}、ladder2x6、grid3x4、C12+chords 等（n=10..12）

跑法：python research/r1518s_scan3_components.py
输出：合并写入 research/r1518s_scan.json 的 "scan3_components" 键；日志 logs/r1518s_scan3.log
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


# ---------------------------------------------------------------- 通用小工具
def is_connected(n, edges):
    if n == 0:
        return True
    adj = [[] for _ in range(n)]
    for (u, v) in edges:
        adj[u].append(v)
        adj[v].append(u)
    seen = {0}
    stack = [0]
    while stack:
        x = stack.pop()
        for y in adj[x]:
            if y not in seen:
                seen.add(y)
                stack.append(y)
    return len(seen) == n


def count_valid(n, edges):
    from r1518s_engine import enumerate_valid
    return enumerate_valid(n, edges, want_masks=False, dedupe=False)["nvalid"]


def components_of_masks(masks, m):
    """单边翻转图的连通分量。返回 list[list[int]]（每个分量的 mask 列表）。"""
    s = set(masks)
    comp = {}
    comps = []
    for start in masks:
        if start in comp:
            continue
        cid = len(comps)
        comp[start] = cid
        stack = [start]
        members = []
        while stack:
            x = stack.pop()
            members.append(x)
            for i in range(m):
                y = x ^ (1 << i)
                if y in s and y not in comp:
                    comp[y] = cid
                    stack.append(y)
        comps.append(members)
    return comps


# ---------------------------------------------------------------- 实例生成
def gen_instances():
    rng = random.Random(20251023)
    inst = []

    def simple_pairs(n):
        return [(u, v) for u in range(n) for v in range(u + 1, n)]

    def try_simple(n, m, want_connected=True, max_att=500):
        pairs = simple_pairs(n)
        for _ in range(max_att):
            edges = sorted(rng.sample(pairs, m))
            if want_connected and not is_connected(n, edges):
                continue
            if count_valid(n, edges) == 0:
                continue
            return edges
        return None

    # A: m=2n-4
    for n in (7, 8, 9, 10):
        m = 2 * n - 4
        got = 0
        while got < 4:
            edges = try_simple(n, m)
            if edges is None:
                print("WARN A n=%d 生成不足" % n, flush=True)
                break
            inst.append(dict(n=n, m=m, edges=edges, kind="m2n4"))
            got += 1
    # B: m=2n-5
    for n in (7, 8, 9, 10):
        m = 2 * n - 5
        got = 0
        while got < 4:
            edges = try_simple(n, m)
            if edges is None:
                print("WARN B n=%d 生成不足" % n, flush=True)
                break
            inst.append(dict(n=n, m=m, edges=edges, kind="m2n5"))
            got += 1
    # C: 核类
    try:
        import r1518s_scan2_kernel as s2
        for n in (8, 9, 10):
            base = s2.kernel_min_m(n)
            for m in (base, base + 2, 2 * n - 5, 2 * n - 4):
                for _try in range(200):
                    g, a, b = rng.sample(range(n), 3)
                    edges = s2.build_kernel_graph(n, m, (g, a, b), rng)
                    if edges is None or len(edges) != m:
                        continue
                    deg = [0] * n
                    for (u, v) in edges:
                        deg[u] += 1
                        deg[v] += 1
                    if any(deg[v] < 3 for v in range(n) if v not in (g, a, b)):
                        continue
                    if count_valid(n, edges) == 0:
                        continue
                    inst.append(dict(n=n, m=m, edges=edges, kind="kernel",
                                     terminals=(g, a, b)))
                    break
    except Exception as exc:  # pragma: no cover
        print("WARN 核类构造失败:", exc, flush=True)
    # D: 随机多重图（含平行边）
    for n in (6, 7, 8, 9):
        m = n + 1 if n <= 7 else n + 2
        got = 0
        att = 0
        while got < 3 and att < 400:
            att += 1
            edges = []
            for _ in range(m):
                u = rng.randrange(n)
                v = rng.randrange(n - 1)
                if v >= u:
                    v += 1
                edges.append((u, v) if u < v else (v, u))
            if count_valid(n, edges) == 0:
                continue
            inst.append(dict(n=n, m=m, edges=sorted(edges), kind="multigraph"))
            got += 1
    # E: 结构化
    def add(n, edges, kind):
        edges = [(u, v) if u < v else (v, u) for u, v in edges]
        nv = count_valid(n, edges)
        if nv == 0:
            print("WARN 结构化实例 %s 无合法染色，跳过" % kind, flush=True)
            return
        inst.append(dict(n=n, m=len(edges), edges=sorted(edges), kind=kind))

    E = [(0, i) for i in range(2, 10)] + [(1, i) for i in range(2, 10)]  # K_{2,8}
    add(10, E, "K28")
    E = []
    for i in range(5):
        E += [(i, i + 1), (6 + i, 6 + i + 1), (i, 6 + i)]
    E += [(0, 6), (5, 11)]
    add(12, E, "ladder2x6")
    E = []
    for r in range(3):
        for c in range(4):
            v = r * 4 + c
            if c < 3:
                E.append((v, v + 1))
            if r < 2:
                E.append((v, v + 4))
    add(12, E, "grid3x4")
    E = [(i, (i + 1) % 12) for i in range(12)] + [(i, (i + 3) % 12) for i in range(8)]
    add(12, E, "C12+8chords")
    # 两个 K4 由一条桥连接（n=8, m=13 > 2n-4=12 -> 正规化成 K4+K4）
    E = []
    for base in (0, 4):
        for i in range(4):
            for j in range(i + 1, 4):
                E.append((base + i, base + j))
    add(8, E, "K4+K4")
    # K_{3,3}+3 孤立终端
    E = [(i, 3 + j) for i in range(3) for j in range(3)]
    add(9, E, "K33+3iso")
    return inst


# ---------------------------------------------------------------- 单元计算
def _run_one(task):
    import numpy as np
    idx, rec = task
    from r1518s_engine import all_triples, derive, enumerate_valid, sweep_from_dist
    n = rec["n"]
    edges = rec["edges"]
    m = len(edges)
    t0 = time.time()
    ev = enumerate_valid(n, edges, want_masks=True, dedupe=False, collect_packs=True)
    masks = ev["masks"]
    packs = ev["packs"]
    nvalid = len(masks)
    out = dict(idx=idx, n=n, m=m, kind=rec["kind"], nvalid=nvalid, ncomp=0)
    if nvalid == 0:
        out.update(sizes=[], Tuse=0, T=0, triv=dict(n=0), nontriv=dict(n=0),
                   global_rows=dict(s_pos=0, s_neg=0, s_zero=0, delta_neg=0),
                   wall=round(time.time() - t0, 3), comp_rows=[])
        return out
    comps = components_of_masks(masks, m)
    # 分量内去重 (packA,packB) -> 计数
    comp_states = []
    ci = 0
    # 建立 mask -> comp 列表，按分量批量处理
    comp_of = {}
    for cid, mem in enumerate(comps):
        for x in mem:
            comp_of[x] = cid
    # 注意 masks 顺序即 packs 顺序；按分量收集
    bucket_by_comp = [dict() for _ in comps]
    for j in range(nvalid):
        d = bucket_by_comp[comp_of[masks[j]]]
        k = packs[j]
        d[k] = d.get(k, 0) + 1
    comp_states = bucket_by_comp
    states_total = sum(len(d) for d in comp_states)
    # 三元组集合
    tri_all = all_triples(n)
    T = len(tri_all)
    cap = max(24, int(8e6 / max(1, states_total)))
    Tuse = min(T, cap)
    rng = random.Random(123456 + idx)
    if Tuse >= T:
        tids = list(range(T))
    else:
        pool = list(range(T))
        rng.shuffle(pool)
        tids = sorted(pool[:Tuse])
    tri_used = tri_all[tids]
    # 全局（全部合法染色聚合）作为分量和的自检
    dist_all = {}
    for d in comp_states:
        for k, w in d.items():
            dist_all[k] = dist_all.get(k, 0) + w
    Sg, buckg = sweep_from_dist(n, tri_used, dist_all)
    dg = derive(Sg, buckg)
    ssum = np.zeros(Tuse, dtype=np.int64)
    dsum = np.zeros(Tuse, dtype=np.int64)
    # 逐分量
    sizes = [len(c) for c in comps]
    triv = dict(n=0, s_pos=0, s_neg=0, s_zero=0, dcps_pos=0, d_neg=0, d_pos=0)
    nontriv = dict(n=0, s_pos=0, s_neg=0, s_zero=0,
                   d_pos=0, d_neg=0, d_zero=0, dcps_pos=0, maxS=None, minD=None,
                   maxD=None)
    comp_rows = []
    violations = []
    for cid, d in enumerate(comp_states):
        if not d:
            continue
        S, buck = sweep_from_dist(n, tri_used, d)
        dd = derive(S, buck)
        delta = dd["delta"]
        dcps = delta - dd["c_PS"]
        ssum += S
        dsum += delta
        size = sizes[cid]
        row = dict(size=size, nstates=len(d), S_max=int(S.max()), S_min=int(S.min()),
                   S_pos=int((S > 0).sum()), D_min=int(delta.min()), D_max=int(delta.max()),
                   D_neg=int((delta < 0).sum()), D_pos=int((delta > 0).sum()),
                   dcps_pos=int((dcps > 0).sum()))
        comp_rows.append(row)
        if size >= 2:
            nontriv["n"] += 1
            nontriv["s_pos"] += row["S_pos"]
            nontriv["s_neg"] += int((S < 0).sum())
            nontriv["s_zero"] += int((S == 0).sum())
            nontriv["d_neg"] += row["D_neg"]
            nontriv["d_pos"] += row["D_pos"]
            nontriv["d_zero"] += int((delta == 0).sum())
            nontriv["dcps_pos"] += row["dcps_pos"]
            nontriv["maxS"] = row["S_max"] if nontriv["maxS"] is None else max(nontriv["maxS"], row["S_max"])
            nontriv["minD"] = row["D_min"] if nontriv["minD"] is None else min(nontriv["minD"], row["D_min"])
            nontriv["maxD"] = row["D_max"] if nontriv["maxD"] is None else max(nontriv["maxD"], row["D_max"])
            if row["S_pos"] > 0 or row["D_neg"] > 0:
                hots = [int(t) for t in np.where((S > 0) | (delta < 0))[0]]
                violations.append(dict(comp=cid, size=size, S_pos=row["S_pos"],
                                       D_neg=row["D_neg"],
                                       triples=[rec_triple(tri_used, t) for t in hots[:8]],
                                       S_vals=[int(S[t]) for t in hots[:8]],
                                       D_vals=[int(delta[t]) for t in hots[:8]],
                                       masks=sorted(comps[cid])[:200]))
            # 找该分量的极大 S 三元组
            if row["S_max"] > 0:
                t = int(np.argmax(S))
                violations.append(dict(comp=cid, size=size, argmaxS=rec_triple(tri_used, t),
                                       S=int(S[t]), delta=int(delta[t]),
                                       c_PS=int(dd["c_PS"][t]), nstates=len(d)))
        else:
            triv["n"] += 1
            triv["s_pos"] += row["S_pos"]
            triv["s_neg"] += int((S < 0).sum())
            triv["s_zero"] += int((S == 0).sum())
            triv["dcps_pos"] += row["dcps_pos"]
            triv["d_neg"] += row["D_neg"]
            triv["d_pos"] += row["D_pos"]
    # 自检：分量和 == 全局
    sum_ok = bool(np.array_equal(ssum, Sg)) and bool(np.array_equal(dsum, dg["delta"]))
    glob_rows = dict(s_pos=int((Sg > 0).sum()), s_neg=int((Sg < 0).sum()),
                     s_zero=int((Sg == 0).sum()),
                     delta_neg=int((dg["delta"] < 0).sum()),
                     delta_pos=int((dg["delta"] > 0).sum()),
                     dcps_pos=int((dg["delta"] - dg["c_PS"] > 0).sum()))
    out.update(sizes=sizes, Tuse=Tuse, T=T, triv=triv, nontriv=nontriv,
               global_rows=glob_rows, comp_sum_ok=sum_ok,
               states_total=states_total, ncomp=len(comps),
               comp_rows=comp_rows, violations=violations,
               wall=round(time.time() - t0, 3))
    return out


def rec_triple(tri_used, t):
    return [int(x) for x in tri_used[t]]


def main():
    t_start = time.time()
    inst = gen_instances()
    print("instances:", len(inst), flush=True)
    tasks = list(enumerate(inst))
    nproc = min(8, os.cpu_count() or 1)
    with Pool(nproc) as pool:
        res = pool.map(_run_one, tasks, chunksize=1)
    res.sort(key=lambda r: r["idx"])

    agg = dict(
        n_instances=len(inst),
        n_instances_with_valid=sum(1 for r in res if r["nvalid"] > 0),
        n_valid_total=sum(r["nvalid"] for r in res),
        n_components_total=sum(r["ncomp"] for r in res),
        n_components_singleton=sum(r["triv"]["n"] for r in res),
        n_components_nontrivial=sum(r["nontriv"]["n"] for r in res),
        pairs_total=sum((r["ncomp"] - r["triv"]["n"]) * r["Tuse"] for r in res),
        nontriv_S_pos=sum(r["nontriv"]["s_pos"] for r in res),
        nontriv_S_neg=sum(r["nontriv"]["s_neg"] for r in res),
        nontriv_S_zero=sum(r["nontriv"]["s_zero"] for r in res),
        nontriv_D_neg=sum(r["nontriv"]["d_neg"] for r in res),
        nontriv_D_pos=sum(r["nontriv"]["d_pos"] for r in res),
        nontriv_D_zero=sum(r["nontriv"]["d_zero"] for r in res),
        nontriv_DcPS_pos=sum(r["nontriv"]["dcps_pos"] for r in res),
        singleton_S_pos=sum(r["triv"]["s_pos"] for r in res),
        singleton_S_neg=sum(r["triv"]["s_neg"] for r in res),
        singleton_S_zero=sum(r["triv"]["s_zero"] for r in res),
        singleton_pairs=sum(r["triv"]["n"] * r["Tuse"] for r in res),
        singleton_D_neg=sum(r["triv"]["d_neg"] for r in res),
        singleton_DcPS_pos=sum(r["triv"]["dcps_pos"] for r in res),
        singleton_D_pos=sum(r["triv"]["d_pos"] for r in res),
        singleton_D_zero=sum(r["triv"]["n"] * r["Tuse"] - r["triv"]["d_neg"] - r["triv"]["d_pos"] for r in res),
        global_S_pos=sum(r["global_rows"]["s_pos"] for r in res),
        global_S_neg=sum(r["global_rows"]["s_neg"] for r in res),
        global_S_zero=sum(r["global_rows"]["s_zero"] for r in res),
        global_delta_neg=sum(r["global_rows"]["delta_neg"] for r in res),
        global_delta_pos=sum(r["global_rows"]["delta_pos"] for r in res),
        global_dcps_pos=sum(r["global_rows"]["dcps_pos"] for r in res),
        max_S_nontriv=max([r["nontriv"]["maxS"] for r in res
                           if r["nontriv"]["maxS"] is not None], default=None),
        min_Delta_nontriv=min([r["nontriv"]["minD"] for r in res
                               if r["nontriv"]["minD"] is not None], default=None),
        max_Delta_nontriv=max([r["nontriv"]["maxD"] for r in res
                               if r["nontriv"]["maxD"] is not None], default=None),
        comp_sum_bad=sum(1 for r in res if r.get("comp_sum_ok") is False),
        violations_total=sum(len(r["violations"]) for r in res),
        wall_s=round(time.time() - t_start, 2),
        verdict_comp_S="PASS(no S_comp>0 in nontrivial comps)"
        if sum(r["nontriv"]["s_pos"] for r in res) == 0 else "FAIL",
        verdict_comp_delta="PASS(no Delta_comp<0)"
        if sum(r["nontriv"]["d_neg"] for r in res) == 0 else "FAIL",
        verdict_comp_dcps="PASS(Delta_comp<=c_PS, all comps)"
        if sum(r["nontriv"]["dcps_pos"] + r["triv"]["dcps_pos"] for r in res) == 0
        else "FAIL",
    )
    by_kind = {}
    for kind in sorted({r["kind"] for r in res}):
        sub = [r for r in res if r["kind"] == kind]
        by_kind[kind] = dict(
            instances=len(sub), instances_with_valid=sum(1 for r in sub if r["nvalid"] > 0),
            ncomp=sum(r["ncomp"] for r in sub),
            nontriv=sum(r["nontriv"]["n"] for r in sub),
            S_pos=sum(r["nontriv"]["s_pos"] for r in sub),
            D_neg=sum(r["nontriv"]["d_neg"] for r in sub),
            D_pos=sum(r["nontriv"]["d_pos"] for r in sub),
            maxS=max([r["nontriv"]["maxS"] for r in sub
                      if r["nontriv"]["maxS"] is not None], default=None),
        )
    inst_defs = [dict(n=rec["n"], m=rec["m"], kind=rec["kind"], edges=rec["edges"],
                      terminals=list(rec.get("terminals", [])))
                 for rec in inst]
    rows = []
    for r in res:
        rows.append(dict(idx=r["idx"], n=r["n"], m=r["m"], kind=r["kind"],
                         nvalid=r["nvalid"], ncomp=r["ncomp"],
                         sizes_hist=hist(r["sizes"]), Tuse=r["Tuse"],
                         triv=r["triv"], nontriv=r["nontriv"],
                         global_rows=r["global_rows"], states_total=r.get("states_total", 0),
                         comp_sum_ok=r.get("comp_sum_ok"), wall=r["wall"],
                         comp_rows=r["comp_rows"][:200],
                         violations=r["violations"][:20]))
    result = dict(agg=agg, by_kind=by_kind, rows=rows, instances=inst_defs)
    path = os.path.join(HERE, "r1518s_scan.json")
    data = {}
    if os.path.exists(path):
        try:
            data = json.load(open(path, encoding="utf-8"))
        except Exception:
            data = {}
    data["scan3_components"] = result
    with open(path, "w", encoding="utf-8") as f:
        json.dump(data, f, ensure_ascii=False, indent=1)
    print(json.dumps(agg, indent=1, ensure_ascii=False), flush=True)
    print("by_kind:", json.dumps(by_kind, ensure_ascii=False)[:1200], flush=True)
    print("written:", path, flush=True)


def hist(sizes):
    h = {}
    for s in sizes:
        h[str(s)] = h.get(str(s), 0) + 1
    return h


if __name__ == "__main__":
    main()