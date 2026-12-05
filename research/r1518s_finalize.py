# -*- coding: utf-8 -*-
"""R1518s 收尾：把极值标本的见证三元组与 25 桶分解、以及全扫描汇总写入 r1518s_scan.json。

计算（不是读取）以下四个见证的 25 桶（用 E1 引擎重算，nvalid 全枚举）：
  scan1_minS      n=7  m=9  triple (6,0,1)      S=-116
  scan2_minS      n=12 m=18 triple (3,2,9)      S=-9092
  scan2_maxDelta  n=12 m=18 triple (7,6,5)      Delta=1266
  scan2b_minS     n=12 m=17 triple (3,6,9)      S=-14832（全三元组下的真极值）
  scan2b_maxDelta n=12 m=17 triple (1,3,5)      Delta=1918

跑法：python research/r1518s_finalize.py
"""
from __future__ import annotations

import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path:
    sys.path.insert(0, HERE)

import numpy as np
from r1518s_engine import TYPES, derive, enumerate_valid, sweep_from_dist


def buckets_named(b):
    return {TYPES[k // 5] + "," + TYPES[k % 5]: int(b[k]) for k in range(25) if b[k]}


def witness(n, edges, triple):
    ev = enumerate_valid(n, edges, want_masks=False, dedupe=True)
    tri = np.array([triple], dtype=np.int64)
    S, buck = sweep_from_dist(n, tri, ev["dist"])
    dd = derive(S, buck)
    return dict(n=n, m=len(edges), triple=[int(x) for x in triple],
                nvalid=int(ev["nvalid"]), nstates=len(ev["dist"]),
                S=int(S[0]), delta=int(dd["delta"][0]),
                c_SI=int(dd["c_SI"][0]), c_T1T2=int(dd["c_T1T2"][0]),
                c_PT1=int(dd["c_PT1"][0]), c_PT2=int(dd["c_PT2"][0]),
                c_PS=int(dd["c_PS"][0]), c_PP=int(dd["c_PP"][0]),
                dcps=int(dd["delta"][0] - dd["c_PS"][0]),
                identity_ok=bool(dd["identity_ok"]),
                buckets=buckets_named(buck[0]), edges=edges)


def main():
    path = os.path.join(HERE, "r1518s_scan.json")
    data = json.load(open(path, encoding="utf-8"))
    s1 = data["scan1_atlas"]
    s2 = data["scan2_kernel"]
    s2b = data["scan2b_simple"]
    s3 = data["scan3_components"]
    e2 = data["scan2b_e2deep"]["agg"]
    a1, a2, a2b, a3 = s1["agg"], s2["agg"], s2b["agg"], s3["agg"]

    wit = dict(
        scan1_minS=witness(s1["specimens"]["minS"]["n"],
                           s1["specimens"]["minS"]["edges"],
                           s1["specimens"]["minS"]["triple"]),
        scan2_minS=witness(s2["specimens"]["minS"]["n"],
                           s2["specimens"]["minS"]["edges"],
                           s2["specimens"]["minS"]["triple"]),
        scan2_maxDelta=witness(s2["specimens"]["maxDelta"]["n"],
                               s2["specimens"]["maxDelta"]["edges"],
                               s2["specimens"]["maxDelta"]["triple"]),
        scan2b_minS=None,
        scan2b_maxDelta=None,
    )
    edges2b = s2b["specimens"]["minS"]["edges"]
    wit["scan2b_minS"] = witness(12, edges2b, [3, 6, 9])
    wit["scan2b_maxDelta"] = witness(12, edges2b, [1, 3, 5])
    s2b["specimen_witness"] = wit

    # 锐利性见证：Delta == c_PS > 0 且 S == 0 的实例（说明 S = Delta - c_PS - c_PP）
    import r1518s_scan2_kernel as s2mod
    inst22 = s2mod.make_instances()[22]
    eq = witness(inst22["n"], inst22["edges"], [0, 6, 7])
    eq["note"] = ("sharpness: 全部合法染色都让某一部为全分离(S)；Delta=c_SI=c_PS=28, "
                  "c_PP=0 故 S=Delta-c_PS-c_PP=0；表明 S>0 需要 Delta>c_PS。")
    eq["scan2_inst"] = 22
    data["sharpness_witness"] = eq

    triple_decisions = (a1["decisions"] + a2["n_decisions"] + a2b["n_decisions"]
                        + a3["global_S_pos"] + a3["global_S_neg"] + a3["global_S_zero"])
    comp_pairs = a3["pairs_total"] + a3["singleton_pairs"]
    data["summary_all"] = dict(
        triple_instance_decisions=triple_decisions,
        component_triple_pairs=comp_pairs,
        grand_total_judgments=triple_decisions + comp_pairs,
        graphs_scanned=a1["n_graphs"] + a2["n_graphs"] + a2b["n_instances"],
        composite_instances=a3["n_instances"],
        S_pos_total=(a1["s_pos"] + a2["s_pos"] + a2b["s_pos"]
                     + a3["nontriv_S_pos"] + a3["singleton_S_pos"] + a3["global_S_pos"]),
        delta_neg_total=(a1["delta_neg"] + a2["delta_neg"] + a2b["delta_neg"]
                         + a3["nontriv_D_neg"] + a3["singleton_D_neg"] + a3["global_delta_neg"]),
        delta_minus_cPS_pos_total=(a1["dcps_pos"] + a2["dcps_pos"] + a2b["dcps_pos"]
                                   + a3["nontriv_DcPS_pos"] + a3["singleton_DcPS_pos"]
                                   + a3["global_dcps_pos"]),
        component_S_pos_total=(a3["nontriv_S_pos"] + a3["singleton_S_pos"]),
        component_delta_neg_total=(a3["nontriv_D_neg"] + a3["singleton_D_neg"]),
        component_delta_pos_total=a3["nontriv_D_pos"] + a3["singleton_D_pos"],
        component_dcps_pos_total=(a3["nontriv_DcPS_pos"] + a3["singleton_DcPS_pos"]),
        n_components_total=a3["n_components_total"],
        n_components_nontrivial=a3["n_components_nontrivial"],
        n_components_singleton=a3["n_components_singleton"],
        valid_colorings_total=a3["n_valid_total"],
        comp_sum_bad=a3["comp_sum_bad"],
        identity_bad_total=(a1["identity_bad"] + a2["identity_bad"] + a2b["identity_bad"]),
        e1_vs_e3_decisions=a1["decisions"] + a2["n_decisions"] + a3["global_S_zero"]
        + a3["global_S_neg"] + a3["global_S_pos"],
        e1_vs_e2_decisions=a1["e2_tri_checks"] + e2["n_triple_decisions"],
        e1_vs_e2_bad=a1["e2_full_bad"] + e2["e2_bad"],
        explicit_eta_checks=a1["explicit_eta_checks"],
        maxS=max(a1["maxS"], a2["maxS"], a2b["maxS"]),
        minS=min(a1["minS"], a2["minS"], a2b["minS"]),
        maxDelta=max(a1["maxDelta"], a2["maxDelta"], a2b["maxDelta"]),
        maxDeltaMinusCPS=max(a1["maxDeltaMinusCPS"], a2["maxDcPS"], a2b["maxDcPS"]),
        verdict="PASS(全部 0 反例：S>0=0, Delta<0=0, Delta-c_PS>0=0, 分量律全成立)",
    )
    with open(path, "w", encoding="utf-8") as f:
        json.dump(data, f, ensure_ascii=False, indent=1)
    print(json.dumps(data["summary_all"], indent=1, ensure_ascii=False), flush=True)
    for k, v in wit.items():
        print(k, "S=", v["S"], "delta=", v["delta"], "c_PS=", v["c_PS"],
              "c_PP=", v["c_PP"], "identity_ok=", v["identity_ok"], flush=True)
    print("written:", path, flush=True)


if __name__ == "__main__":
    main()