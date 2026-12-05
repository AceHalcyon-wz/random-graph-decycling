# -*- coding: utf-8 -*-
"""R1518s 补充：E2（位掩码 BFS 暴力，不用 DSU）对撞推进到 m=14,15,16 且 nvalid>0 的实例。

scan2b 里 e2_deep 挑到的 m=15/16 实例恰好 nvalid=0（深稠密图无合法二染），对撞退化为空检查。
本脚本从 scan2b 的判决表里重挑 m∈{14,15,16} 且 nvalid>0 的实例，三元组抽样 240 个，
比较 E1（DFS+DSU）与 E2（掩码+BFS 判森林）的 S、25 桶、nvalid 是否完全一致。

跑法：python research/r1518s_scan2b_e2deep.py
输出：写入 research/r1518s_scan.json 的 "scan2b_e2deep" 键。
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

TRICHECK = 240


def _one(task):
    idx, n, edges, m, nvalid = task
    import numpy as np
    from r1518s_engine import E1_instance, E2_instance, all_triples
    tri_all = all_triples(n)
    T = len(tri_all)
    Tuse = min(T, TRICHECK)
    rng = random.Random(90210 + idx)
    if Tuse >= T:
        tids = list(range(T))
    else:
        tids = sorted(rng.sample(range(T), Tuse))
    tri = tri_all[tids]
    t0 = time.time()
    r1 = E1_instance(n, edges, tri)
    r2 = E2_instance(n, edges, tri, m_limit=16)
    ok = bool(np.array_equal(r1["S"], r2["S"])
              and np.array_equal(r1["buck"], r2["buck"])
              and int(r1["nvalid"]) == int(r2["nvalid"]))
    return dict(idx=idx, n=n, m=m, nvalid=nvalid, Tuse=Tuse,
                e1_nvalid=int(r1["nvalid"]), e2_nvalid=int(r2["nvalid"]),
                e2_ok=ok,
                s_pos=int((r1["S"] > 0).sum()),
                delta_neg=int((r1["buck"][:, 4] - r1["buck"][:, 7]
                               - r1["buck"][:, 16] - r1["buck"][:, 17] < 0).sum()),
                secs=round(time.time() - t0, 2))


def main():
    t0 = time.time()
    # 复用 scan2b 的确定性实例生成
    from r1518s_scan2b_simple import gen_instances
    inst = gen_instances()
    path = os.path.join(HERE, "r1518s_scan.json")
    data = json.load(open(path, encoding="utf-8"))
    dec = data["scan2b_simple"]["decisions"]
    cand = [r for r in dec if r["nvalid"] > 0 and 14 <= r["m"] <= 16]
    cand.sort(key=lambda r: (r["nvalid"], -r["m"]))
    cand = cand[:18]
    tasks = [(r["idx"], r["n"], inst[r["idx"]]["edges"], r["m"], r["nvalid"])
             for r in cand]
    print("e2deep2 instances:", len(tasks), flush=True)
    with Pool(min(8, len(tasks))) as pool:
        res = pool.map(_one, tasks, chunksize=1)
    res.sort(key=lambda r: r["idx"])
    agg = dict(n_instances=len(res),
               n_triple_decisions=sum(r["Tuse"] for r in res),
               e2_ok=sum(1 for r in res if r["e2_ok"]),
               e2_bad=sum(1 for r in res if not r["e2_ok"]),
               s_pos=sum(r["s_pos"] for r in res),
               delta_neg=sum(r["delta_neg"] for r in res),
               m_hist={},
               wall_s=round(time.time() - t0, 2),
               verdict="PASS(E1==E2)" if all(r["e2_ok"] for r in res) else "FAIL")
    for r in res:
        key = str(r["m"])
        agg["m_hist"][key] = agg["m_hist"].get(key, 0) + 1
    data["scan2b_e2deep"] = dict(agg=agg, details=res)
    with open(path, "w", encoding="utf-8") as f:
        json.dump(data, f, ensure_ascii=False, indent=1)
    print(json.dumps(agg, ensure_ascii=False, indent=1), flush=True)
    print("written:", path, flush=True)


if __name__ == "__main__":
    main()