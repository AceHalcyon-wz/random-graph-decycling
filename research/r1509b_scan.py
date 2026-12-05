# -*- coding: utf-8 -*-
"""R1509-B: (CS) 的全域普查（简单图 + 多重图）。

判决项：
  (C1) Delta := c_SI - c_PT1 - c_PT2 - c_T1T2 >= 0 ?
  (C2) S = Delta - c_PS - c_PP <= 0 ?（= (CS)）
  (C3) Delta == 0 <=> m >= 2n-4 ?
输出：逐图逐三元组的极值、非零 Delta 的结构清单。
"""
from __future__ import annotations

import itertools
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from r1509a_pp_engine import part_pairs, matrix_from_pairs, stats  # noqa: E402


def scan_simple(maxn=7):
    import networkx as nx
    rows = []
    for G in nx.graph_atlas_g():
        n = G.number_of_nodes()
        if n < 3 or n > maxn or not nx.is_connected(G):
            continue
        E = list(G.edges())
        m = len(E)
        if m > 2 * n - 4:
            continue
        # 重新标号到 0..n-1
        H = nx.convert_node_labels_to_integers(G)
        E = list(H.edges())
        pi = part_pairs(n, E)
        for tri in itertools.combinations(range(n), 3):
            C = matrix_from_pairs(n, pi, *tri)
            st = stats(C)
            rows.append(dict(n=n, m=m, edges=[list(e) for e in E], tri=list(tri), **st))
    return rows


def summarize(rows, tag):
    print(f"\n===== {tag}: {len(rows)} (graph,triple) 判决")
    bad_S = [r for r in rows if r["S"] > 0]
    bad_d = [r for r in rows if r["delta"] < 0]
    print(f"  S>0 : {len(bad_S)}    delta<0 : {len(bad_d)}")
    nz = [r for r in rows if r["delta"] != 0]
    print(f"  delta!=0 : {len(nz)}")
    # 分组：(n,m) -> delta 极值、S 极值
    agg = {}
    for r in rows:
        k = (r["n"], r["m"])
        a = agg.setdefault(k, dict(cnt=0, dmin=10 ** 9, dmax=-10 ** 9, smin=10 ** 9, smax=-10 ** 9,
                                   nz=0, ratio_min=1e9, cP_minus=10 ** 9))
        a["cnt"] += 1
        a["dmin"] = min(a["dmin"], r["delta"])
        a["dmax"] = max(a["dmax"], r["delta"])
        a["smin"] = min(a["smin"], r["S"])
        a["smax"] = max(a["smax"], r["S"])
        a["nz"] += (r["delta"] != 0)
        slack = r["cPS"] + r["cPP"] - r["delta"]
        a["cP_minus"] = min(a["cP_minus"], slack)
        if r["delta"]:
            a["ratio_min"] = min(a["ratio_min"], (r["cPS"] + r["cPP"]) / r["delta"])
    print(f"  {'(n,m)':>9} {'cnt':>6} {'dmin':>5} {'dmax':>5} {'Smin':>6} {'Smax':>5} "
          f"{'#nz':>4} {'min slack':>9} {'min ratio':>9}")
    for k in sorted(agg):
        a = agg[k]
        rr = a["ratio_min"] if a["ratio_min"] < 1e8 else float('nan')
        print(f"  {str(k):>9} {a['cnt']:>6} {a['dmin']:>5} {a['dmax']:>5} {a['smin']:>6} "
              f"{a['smax']:>5} {a['nz']:>4} {a['cP_minus']:>9} {rr:>9.3f}")
    if nz:
        nz.sort(key=lambda r: -r["delta"])
        print("  最大 delta 样本：")
        for r in nz[:6]:
            print("   ", {k: r[k] for k in ("n", "m", "edges", "tri", "delta", "cPS", "cPP", "S")})
    return bad_S, bad_d, nz


if __name__ == "__main__":
    rows = scan_simple(7)
    bad_S, bad_d, nz = summarize(rows, "simple n<=7, m<=2n-4")
    out = Path(__file__).resolve().parent / "r1509b_scan.json"
    out.write_text(json.dumps(dict(nrows=len(rows), badS=len(bad_S), badd=len(bad_d),
                                   nz=len(nz),
                                   worst_S=sorted(rows, key=lambda r: -r["S"])[:10],
                                   worst_delta=sorted(rows, key=lambda r: r["delta"])[:10],
                                   max_delta=sorted(rows, key=lambda r: -r["delta"])[:10]),
                              indent=1), encoding="utf-8")
    print("\nwrote", out)
