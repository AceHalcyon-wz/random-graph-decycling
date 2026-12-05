# -*- coding: utf-8 -*-
"""R1518s 扫描 1：n<=7 全部简单图（atlas，含不连通）× 全部有序终端三元组。

判决（整数精确）：
    S(U;g,a,b) <= 0 ?          (CS)
    Delta := c_SI - c_T1T2 - c_PT1 - c_PT2 >= 0 ?     (经验律)
    Delta - c_PS <= 0 ?        (经验律 Delta <= c_PS)
    S == Delta - c_PS - c_PP   （恒等式自检）
三套实现互撞：E1（主）、E3（划分对 DP，全部图全三元组）、E2（位掩码 BFS 暴力，
抽样图全三元组 + 全部 m<=12 图抽 6 个三元组）。

跑法：python research/r1518s_scan1_atlas.py
输出：合并写入 research/r1518s_scan.json 的 "scan1_atlas" 键；日志 logs/r1518s_scan1.log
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

TRI_CACHE = {}


def tri_of(n):
    if n not in TRI_CACHE:
        from r1518s_engine import all_triples
        TRI_CACHE[n] = all_triples(n)
    return TRI_CACHE[n]


def _one_graph(task):
    gi, n, edges, connected, is_connected_graph_atlas = task
    import numpy as np
    from r1518s_engine import (E1_instance, E2_instance, E3_instance, E1_explicit_eta,
                               derive)
    tri = tri_of(n)
    t0 = time.time()
    r1 = E1_instance(n, edges, tri)
    S, buck = r1["S"], r1["buck"]
    d = derive(S, buck)
    T = len(tri)
    out = dict(
        gi=gi, n=n, m=len(edges), connected=bool(connected),
        nvalid=int(r1["nvalid"]), nodes=int(r1["nodes"]), nstates=int(r1["nstates"]),
        T=int(T),
        s_pos=int((S > 0).sum()), s_zero=int((S == 0).sum()), s_neg=int((S < 0).sum()),
        delta_neg=int((d["delta"] < 0).sum()), delta_pos=int((d["delta"] > 0).sum()),
        dcps_pos=int((d["delta"] - d["c_PS"] > 0).sum()),
        maxS=int(S.max()), minS=int(S.min()),
        maxDelta=int(d["delta"].max()), minDelta=int(d["delta"].min()),
        maxDeltaMinusCPS=int((d["delta"] - d["c_PS"]).max()),
        identity_ok=bool(d["identity_ok"]),
        t_e1=round(time.time() - t0, 3),
    )
    # 全局极值候选（供上层选取 specimen）
    out["argmaxS"] = [int(x) for x in tri[int(np.argmax(S))]] if S.max() > 0 else None
    out["argminDelta"] = [int(x) for x in tri[int(np.argmin(d["delta"]))]] if d["delta"].min() < 0 else None
    out["argmaxDcPS"] = ([int(x) for x in tri[int(np.argmax(d["delta"] - d["c_PS"]))]]
                         if (d["delta"] - d["c_PS"]).max() > 0 else None)
    out["argminS"] = [int(x) for x in tri[int(np.argmin(S))]] if S.min() < 0 else None
    # E1 显式 eta（不走 25 桶）：取 2 个三元组（首个 + 末个）直接逐染色累加
    ith = [0, T - 1] if T >= 2 else [0]
    expl_ok = 0
    for t in ith:
        g, a, b = (int(v) for v in tri[t])
        s_exp, nv, bd = E1_explicit_eta(n, edges, g, a, b)
        if s_exp == int(S[t]) and sum(bd.values()) == nv and nv == r1["nvalid"]:
            expl_ok += 1
    out["explicit_eta_checks"] = len(ith)
    out["explicit_eta_ok"] = expl_ok
    # E3 全三元组对撞
    r3 = E3_instance(n, edges, tri)
    out["cross_e3_S_ok"] = bool(np.array_equal(S, r3["S"]))
    out["cross_e3_buck_ok"] = bool(np.array_equal(buck, r3["buck"]))
    out["cross_e3_nvalid_ok"] = bool(int(r3["nvalid"]) == int(r1["nvalid"]))
    out["e3_states"] = int(r3["nstates"])
    # E2：m<=12 的图抽 6 个三元组；另外前 80 个 n<=6 图（m<=12）全三元组
    e2 = dict(ran=False, tri_ok=0, tri_total=0, full_ok=None, nvalid_ok=None)
    if len(edges) <= 12 and n >= 3:
        rng = random.Random(9000 + gi)
        idxs = list(range(T))
        rng.shuffle(idxs)
        pick = sorted(idxs[:6])
        sub = tri[pick]
        r2 = E2_instance(n, edges, sub)
        e2["ran"] = True
        e2["tri_total"] = len(pick)
        e2["nvalid_ok"] = bool(int(r2["nvalid"]) == int(r1["nvalid"]))
        ok = 0
        for j, t in enumerate(pick):
            if (int(r2["S"][j]) == int(S[t])
                    and np.array_equal(r2["buck"][j], buck[t])):
                ok += 1
        e2["tri_ok"] = ok
        if n <= 6 and gi < 100000 and (gi % 4 == 0):
            r2f = E2_instance(n, edges, tri)
            e2["full_ok"] = bool(np.array_equal(r2f["S"], S)
                                 and np.array_equal(r2f["buck"], buck)
                                 and int(r2f["nvalid"]) == int(r1["nvalid"]))
    out["e2"] = e2
    out["edges"] = edges
    return out


def main():
    import networkx as nx
    from r1518s_engine import all_triples  # noqa: F401
    t_start = time.time()
    atlas = nx.graph_atlas_g()
    graphs = []
    for gi, G in enumerate(atlas):
        n = G.number_of_nodes()
        if n < 3:
            continue
        edges = sorted((min(u, v), max(u, v)) for u, v in G.edges())
        graphs.append((gi, n, edges, nx.is_connected(G), True))
    print("atlas 图数（n>=3）:", len(graphs), flush=True)
    nproc = min(8, os.cpu_count() or 1)
    with Pool(nproc) as pool:
        rows = pool.map(_one_graph, graphs, chunksize=8)
    rows.sort(key=lambda r: r["gi"])

    # ---- 聚合
    agg = dict(
        n_graphs=len(rows),
        n_graphs_connected=sum(1 for r in rows if r["connected"]),
        decisions=sum(r["T"] for r in rows),
        decisions_connected=sum(r["T"] for r in rows if r["connected"]),
        nontrivial_decisions=sum(r["T"] for r in rows if r["nvalid"] > 0),
        graphs_with_valid=sum(1 for r in rows if r["nvalid"] > 0),
        s_pos=sum(r["s_pos"] for r in rows),
        s_zero=sum(r["s_zero"] for r in rows),
        s_neg=sum(r["s_neg"] for r in rows),
        delta_neg=sum(r["delta_neg"] for r in rows),
        delta_pos=sum(r["delta_pos"] for r in rows),
        dcps_pos=sum(r["dcps_pos"] for r in rows),
        identity_bad=sum(1 for r in rows if not r["identity_ok"]),
        maxS=max(r["maxS"] for r in rows),
        minS=min(r["minS"] for r in rows),
        maxDelta=max(r["maxDelta"] for r in rows),
        minDelta=min(r["minDelta"] for r in rows),
        maxDeltaMinusCPS=max(r["maxDeltaMinusCPS"] for r in rows),
        explicit_eta_checks=sum(r["explicit_eta_checks"] for r in rows),
        explicit_eta_ok=sum(r["explicit_eta_ok"] for r in rows),
        cross_e3_S_bad=sum(1 for r in rows if not r["cross_e3_S_ok"]),
        cross_e3_buck_bad=sum(1 for r in rows if not r["cross_e3_buck_ok"]),
        cross_e3_nvalid_bad=sum(1 for r in rows if not r["cross_e3_nvalid_ok"]),
        e2_graphs=sum(1 for r in rows if r["e2"]["ran"]),
        e2_tri_checks=sum(r["e2"]["tri_total"] for r in rows),
        e2_tri_ok=sum(r["e2"]["tri_ok"] for r in rows),
        e2_nvalid_bad=sum(1 for r in rows if r["e2"]["ran"] and not r["e2"]["nvalid_ok"]),
        e2_full_graphs=sum(1 for r in rows if r["e2"].get("full_ok") is not None),
        e2_full_bad=sum(1 for r in rows if r["e2"].get("full_ok") is False),
        wall_s=round(time.time() - t_start, 2),
    )
    agg["s_zero_ratio"] = round(agg["s_zero"] / max(1, agg["decisions"]), 6)
    agg["trivial_decisions"] = agg["decisions"] - agg["nontrivial_decisions"]
    agg["s_zero_nontrivial"] = agg["s_zero"] - agg["trivial_decisions"]
    agg["s_zero_ratio_nontrivial"] = round(
        agg["s_zero_nontrivial"] / max(1, agg["nontrivial_decisions"]), 6)
    agg["verdict_CS"] = "PASS(no counterexample)" if agg["s_pos"] == 0 else "FAIL"
    agg["verdict_delta"] = "PASS" if agg["delta_neg"] == 0 else "FAIL"
    agg["verdict_delta_le_cPS"] = "PASS" if agg["dcps_pos"] == 0 else "FAIL"

    # ---- 极值 specimen
    def best(key, pick):
        return pick(rows, key=lambda r: key(r))

    specimens = {}
    rs = max(rows, key=lambda r: r["maxS"])
    if rs["maxS"] > 0:
        specimens["maxS"] = dict(gi=rs["gi"], n=rs["n"], m=rs["m"], triple=rs["argmaxS"],
                                 S=rs["maxS"], edges=rs["edges"])
    rs = min(rows, key=lambda r: r["minS"])
    specimens["minS"] = dict(gi=rs["gi"], n=rs["n"], m=rs["m"], triple=rs["argminS"],
                             S=rs["minS"], nvalid=rs["nvalid"], edges=rs["edges"])
    rs = min(rows, key=lambda r: r["minDelta"])
    if rs["minDelta"] < 0:
        specimens["minDelta"] = dict(gi=rs["gi"], n=rs["n"], m=rs["m"],
                                     triple=rs["argminDelta"], delta=rs["minDelta"],
                                     edges=rs["edges"])
    rs = max(rows, key=lambda r: r["maxDeltaMinusCPS"])
    if rs["maxDeltaMinusCPS"] > 0:
        specimens["maxDeltaMinusCPS"] = dict(gi=rs["gi"], n=rs["n"], m=rs["m"],
                                             triple=rs["argmaxDcPS"],
                                             value=rs["maxDeltaMinusCPS"], edges=rs["edges"])
    by_n = {}
    for n in sorted({r["n"] for r in rows}):
        sub = [r for r in rows if r["n"] == n]
        by_n[str(n)] = dict(
            graphs=len(sub), graphs_connected=sum(1 for r in sub if r["connected"]),
            decisions=sum(r["T"] for r in sub), s_pos=sum(r["s_pos"] for r in sub),
            s_zero=sum(r["s_zero"] for r in sub), s_neg=sum(r["s_neg"] for r in sub),
            delta_neg=sum(r["delta_neg"] for r in sub),
            dcps_pos=sum(r["dcps_pos"] for r in sub),
            maxS=max(r["maxS"] for r in sub), minS=min(r["minS"] for r in sub),
            maxDelta=max(r["maxDelta"] for r in sub),
            minDelta=min(r["minDelta"] for r in sub),
            graphs_with_valid=sum(1 for r in sub if r["nvalid"] > 0),
        )
    # 每图精简行（去掉 edges 与部分字段，控制 JSON 体积）
    slim = []
    for r in rows:
        slim.append(dict(gi=r["gi"], n=r["n"], m=r["m"], con=int(r["connected"]),
                         nv=r["nvalid"], st=r["nstates"], ns=r["nodes"],
                         s_pos=r["s_pos"], s_zero=r["s_zero"], s_neg=r["s_neg"],
                         d_neg=r["delta_neg"], d_pos=r["delta_pos"],
                         dcps_pos=r["dcps_pos"], maxS=r["maxS"], minS=r["minS"],
                         minD=r["minDelta"], maxD=r["maxDelta"],
                         maxDcPS=r["maxDeltaMinusCPS"],
                         e3=int(r["cross_e3_S_ok"] and r["cross_e3_buck_ok"]),
                         e2=int(r["e2"]["ran"]),
                         e2ok=int(r["e2"]["tri_ok"] == r["e2"]["tri_total"])
                         if r["e2"]["ran"] else None))
    result = dict(agg=agg, by_n=by_n, specimens=specimens, graph_rows=slim)
    path = os.path.join(HERE, "r1518s_scan.json")
    data = {}
    if os.path.exists(path):
        try:
            data = json.load(open(path, encoding="utf-8"))
        except Exception:
            data = {}
    data["scan1_atlas"] = result
    with open(path, "w", encoding="utf-8") as f:
        json.dump(data, f, ensure_ascii=False, indent=1)
    print(json.dumps(agg, indent=1, ensure_ascii=False), flush=True)
    print("specimens:", json.dumps(specimens, ensure_ascii=False)[:600], flush=True)
    print("written:", path, flush=True)


if __name__ == "__main__":
    main()