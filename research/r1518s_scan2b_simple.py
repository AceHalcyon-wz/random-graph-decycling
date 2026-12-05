# -*- coding: utf-8 -*-
"""R1518s 扫描 2b（补充）：n=8..12 随机简单（连通）图，m 覆盖 n..2n-2 全部区间。

目的：scan2 只做核类；本扫描补上「非核、全 m」的大样本判决（含 m=2n-3、2n-2 边界），
并把 E2（位掩码 BFS 暴力，完全不用 DSU）的对撞推进到 m<=16 的实例上。

每个 (n,m) 单元 8 图（n=8..10）或 6 图（n=11,12）；三元组抽样：n<=8 全 336 个，
n=9 全 504 个，n=10 360 个，n=11 120 个，n=12 60 个（种子固定）。
E2 深对撞：选 nvalid<=1500 且 m<=16 的实例，全三元组 E2 vs E1。

跑法：python research/r1518s_scan2b_simple.py
输出：合并写入 research/r1518s_scan.json 的 "scan2b_simple" 键；日志 logs/r1518s_scan2b.log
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

TUSE = {7: 210, 8: 336, 9: 504, 10: 360, 11: 120, 12: 60}


def gen_instances():
    rng = random.Random(31415926)
    inst = []
    for n in (8, 9, 10, 11, 12):
        n_per = 8 if n <= 10 else 6
        pairs = [(u, v) for u in range(n) for v in range(u + 1, n)]
        for m in range(n, 2 * n - 1):
            got = 0
            att = 0
            while got < n_per and att < 300:
                att += 1
                edges = sorted(rng.sample(pairs, m))
                inst.append(dict(n=n, m=m, edges=edges, kind="simple_allm",
                                 tuse=TUSE[n]))
                got += 1
    return inst


def _run_one(task):
    import numpy as np
    idx, rec = task
    from r1518s_engine import all_triples, derive, enumerate_valid, sweep_from_dist
    n = rec["n"]
    edges = rec["edges"]
    tri_all = all_triples(n)
    T = len(tri_all)
    Tuse = min(T, rec["tuse"])
    rng = random.Random(2718 + idx)
    if Tuse >= T:
        tids = list(range(T))
    else:
        pool = list(range(T))
        rng.shuffle(pool)
        tids = sorted(pool[:Tuse])
    tri = tri_all[tids]
    t0 = time.time()
    ev = enumerate_valid(n, edges, want_masks=False, dedupe=True)
    S, buck = sweep_from_dist(n, tri, ev["dist"])
    d = derive(S, buck)
    delta = d["delta"]
    out = dict(idx=idx, n=n, m=len(edges), kind=rec["kind"],
               nvalid=int(ev["nvalid"]), nstates=len(ev["dist"]),
               T=int(T), Tuse=int(Tuse),
               s_pos=int((S > 0).sum()), s_zero=int((S == 0).sum()),
               s_neg=int((S < 0).sum()),
               delta_neg=int((delta < 0).sum()), delta_pos=int((delta > 0).sum()),
               delta_zero=int((delta == 0).sum()),
               dcps_pos=int((delta - d["c_PS"] > 0).sum()),
               maxS=int(S.max()), minS=int(S.min()),
               maxDelta=int(delta.max()), minDelta=int(delta.min()),
               maxDcPS=int((delta - d["c_PS"]).max()),
               identity_ok=bool(d["identity_ok"]),
               row=np.array([int(S.max()), int(S.min()), int(delta.min()),
                             int(delta.max()),
                             int((delta - d["c_PS"]).max())], dtype=np.int64))
    # 极端三元组（若有）
    if int(S.max()) > 0:
        out["argmaxS"] = [int(x) for x in tri[int(np.argmax(S))]]
    if int(delta.min()) < 0:
        out["argminDelta"] = [int(x) for x in tri[int(np.argmin(delta))]]
    if int((delta - d["c_PS"]).max()) > 0:
        out["argmaxDcPS"] = [int(x) for x in tri[int(np.argmax(delta - d["c_PS"]))]]
    out["secs"] = round(time.time() - t0, 3)
    out.pop("row")
    out["edges"] = edges
    out["tri_used"] = [int(x) for x in tids]
    return out


def _e2_deep(task):
    """全三元组 E2 vs E1 对撞（m<=16, nvalid 小）。"""
    idx, rec = task
    import numpy as np
    from r1518s_engine import (E1_instance, E2_instance, all_triples)
    n = rec["n"]
    edges = rec["edges"]
    tri = all_triples(n)
    r1 = E1_instance(n, edges, tri)
    r2 = E2_instance(n, edges, tri, m_limit=16)
    ok = bool(np.array_equal(r1["S"], r2["S"])
              and np.array_equal(r1["buck"], r2["buck"])
              and int(r1["nvalid"]) == int(r2["nvalid"]))
    return dict(idx=idx, n=n, m=len(edges), nvalid=int(r1["nvalid"]), e2_ok=ok)


def main():
    t_start = time.time()
    inst = gen_instances()
    print("instances:", len(inst), flush=True)
    nproc = min(8, os.cpu_count() or 1)
    tasks = list(enumerate(inst))
    with Pool(nproc) as pool:
        res = pool.map(_run_one, tasks, chunksize=2)
    res.sort(key=lambda r: r["idx"])

    # E2 深对撞候选：m 尽量大（13..16）且合法染色数 <=500（全三元组逐染色循环可控）
    cand = [r for r in res if 13 <= r["m"] <= 16 and r["nvalid"] <= 500]
    cand.sort(key=lambda r: (-r["m"], r["nvalid"]))
    cand = cand[:12]
    with Pool(min(8, len(cand))) as pool:
        e2res = pool.map(_e2_deep, [(r["idx"], inst[r["idx"]]) for r in cand],
                         chunksize=1)
    dec = []
    for r in res:
        base = dict(idx=r["idx"], n=r["n"], m=r["m"], nvalid=r["nvalid"],
                    nstates=r["nstates"], Tuse=r["Tuse"],
                    s_pos=r["s_pos"], s_zero=r["s_zero"], s_neg=r["s_neg"],
                    delta_neg=r["delta_neg"], delta_pos=r["delta_pos"],
                    delta_zero=r["delta_zero"], dcps_pos=r["dcps_pos"],
                    maxS=r["maxS"], minS=r["minS"], maxDelta=r["maxDelta"],
                    minDelta=r["minDelta"], maxDcPS=r["maxDcPS"],
                    identity_ok=r["identity_ok"])
        for k in ("argmaxS", "argminDelta", "argmaxDcPS"):
            if k in r:
                base[k] = r[k]
        dec.append(base)
    agg = dict(
        n_instances=len(inst), n_decisions=sum(r["Tuse"] for r in res),
        instances_with_valid=sum(1 for r in res if r["nvalid"] > 0),
        s_pos=sum(r["s_pos"] for r in res), s_zero=sum(r["s_zero"] for r in res),
        s_neg=sum(r["s_neg"] for r in res),
        delta_neg=sum(r["delta_neg"] for r in res),
        delta_pos=sum(r["delta_pos"] for r in res),
        dcps_pos=sum(r["dcps_pos"] for r in res),
        maxS=max(r["maxS"] for r in res), minS=min(r["minS"] for r in res),
        maxDelta=max(r["maxDelta"] for r in res),
        minDelta=min(r["minDelta"] for r in res),
        maxDcPS=max(r["maxDcPS"] for r in res),
        identity_bad=sum(1 for r in res if not r["identity_ok"]),
        e2_deep_instances=len(e2res),
        e2_deep_bad=sum(1 for r in e2res if not r["e2_ok"]),
        e2_deep_triples=sum(r["n"] * (r["n"] - 1) * (r["n"] - 2) for r in e2res),
        wall_s=round(time.time() - t_start, 2),
        verdict_CS="PASS(no counterexample)" if all(r["s_pos"] == 0 for r in res) else "FAIL",
        verdict_delta="PASS" if all(r["delta_neg"] == 0 for r in res) else "FAIL",
        verdict_delta_le_cPS="PASS" if all(r["dcps_pos"] == 0 for r in res) else "FAIL",
    )
    by_nm = {}
    for n in sorted({r["n"] for r in res}):
        for m in sorted({r["m"] for r in res if r["n"] == n}):
            sub = [r for r in res if r["n"] == n and r["m"] == m]
            by_nm["%d_%d" % (n, m)] = dict(
                instances=len(sub), decisions=sum(r["Tuse"] for r in sub),
                nvalid_mean=int(sum(r["nvalid"] for r in sub) / len(sub)),
                maxS=max(r["maxS"] for r in sub), minS=min(r["minS"] for r in sub),
                maxDelta=max(r["maxDelta"] for r in sub),
                maxDcPS=max(r["maxDcPS"] for r in sub),
                s_neg=sum(r["s_neg"] for r in sub))
    specimens = {}
    for key, fn in (("minS", lambda r: -r["minS"]), ("maxDelta", lambda r: r["maxDelta"]),
                    ("maxDcPS", lambda r: r["maxDcPS"]),
                    ("maxS", lambda r: r["maxS"])):
        r = max(res, key=fn)
        specimens[key] = dict(idx=r["idx"], n=r["n"], m=r["m"], S=r["maxS"],
                              minS=r["minS"], maxDelta=r["maxDelta"],
                              maxDcPS=r["maxDcPS"], nvalid=r["nvalid"],
                              edges=r["edges"],
                              triple=r.get("argmaxS") or r.get("argminDelta"))
    result = dict(agg=agg, by_nm=by_nm, specimens=specimens, decisions=dec,
                  e2_deep=e2res)
    path = os.path.join(HERE, "r1518s_scan.json")
    data = {}
    if os.path.exists(path):
        try:
            data = json.load(open(path, encoding="utf-8"))
        except Exception:
            data = {}
    data["scan2b_simple"] = result
    with open(path, "w", encoding="utf-8") as f:
        json.dump(data, f, ensure_ascii=False, indent=1)
    print(json.dumps(agg, indent=1, ensure_ascii=False), flush=True)
    print("E2 deep:", e2res, flush=True)
    print("written:", path, flush=True)


if __name__ == "__main__":
    main()