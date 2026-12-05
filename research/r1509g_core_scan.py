# -*- coding: utf-8 -*-
"""R1509-G: (CS) 在「核残余」区的判决（min degree >=3）。

残余定义（R1503-B）：核（最小度 >=3）且 2 <= r=m-n+1 <= n-4。
最小实例 = 立方图 n>=10（r=n/2+1 <= n-4 <=> n>=10；n=10 时 r=6=n-4 恰在边界）。
本脚本用 random_regular_graph(3,n) 抽样 n=10,12，逐图算一次划分对分布，
再对全部三元组判决 S<=0 / Delta>=0。
落盘：research/r1509g_core.json
"""
from __future__ import annotations

import itertools
import json
import sys
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from r1509a_pp_engine import part_pairs, matrix_from_pairs, stats  # noqa: E402


def main(ns=(10, 12), seeds=20):
    import networkx as nx
    out = {}
    for n in ns:
        t0 = time.time()
        worst_S = 0
        worst_D = 10 ** 9
        info = None
        cnt = 0
        for seed in range(seeds):
            G = nx.random_regular_graph(3, n, seed=seed)
            E = [tuple(sorted(e)) for e in G.edges()]
            assert len(E) == 3 * n // 2
            pi = part_pairs(n, E)
            for tri in itertools.combinations(range(n), 3):
                st = stats(matrix_from_pairs(n, pi, *tri))
                cnt += 1
                if st["S"] > worst_S:
                    worst_S = st["S"]
                    info = dict(seed=seed, tri=list(tri), st=st)
                worst_D = min(worst_D, st["delta"])
        out[str(n)] = dict(graphs=seeds, triples=cnt, maxS=worst_S, minDelta=worst_D,
                           witness=info, secs=round(time.time() - t0, 1))
        print(f"n={n} cubic: graphs={seeds} triples={cnt} maxS={worst_S} "
              f"minDelta={worst_D} ({out[str(n)]['secs']}s)")
    Path(__file__).resolve().parent.joinpath("r1509g_core.json").write_text(
        json.dumps(out, indent=1), encoding="utf-8")


if __name__ == "__main__":
    main()
