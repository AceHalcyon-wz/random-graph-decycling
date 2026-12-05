# -*- coding: utf-8 -*-
"""R1509-B 补充：$m=2n-4$ 恒等式的定义域扩展（n=8,9，含多重图）。

判据：Delta := c_SI - c_T1T2 - c_T1P - c_T2P == 0 且 S <= 0，在 m=2n-4 上。
样本：每 n 取 60 个图（40% 允许平行边的多重图、60% 简单图），每图 20 个三元组。
落盘：research/r1509b2_m2n4_ext.json
"""
from __future__ import annotations

import itertools
import json
import random
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from r1509a_pp_engine import part_pairs, matrix_from_pairs, stats  # noqa: E402


def run(n, m, graphs=60, ntri=20, seed=424242):
    rng = random.Random(seed)
    pairs = list(itertools.combinations(range(n), 2))
    dmax, dmin, smax, cnt = -10 ** 9, 10 ** 9, -10 ** 9, 0
    wit = None
    for t in range(graphs):
        if rng.random() < 0.4:
            E = [pairs[rng.randrange(len(pairs))] for _ in range(m)]   # 多重图
        else:
            E = rng.sample(pairs, m)                                   # 简单图
        pi = part_pairs(n, E)
        for tri in rng.sample(list(itertools.combinations(range(n), 3)), ntri):
            st = stats(matrix_from_pairs(n, pi, *tri))
            cnt += 1
            if st["delta"] > dmax:
                dmax, wit = st["delta"], dict(graph=t, tri=list(tri), st=st)
            dmin = min(dmin, st["delta"])
            smax = max(smax, st["S"])
    return dict(n=n, m=m, graphs=graphs, judgments=cnt, delta_min=dmin, delta_max=dmax,
                S_max=smax, witness=wit if dmax else None)


def main():
    out = []
    for (n, m) in [(8, 12), (9, 14)]:
        r = run(n, m)
        print(f"n={n} m={m}(=2n-4): judgments={r['judgments']} "
              f"delta in [{r['delta_min']},{r['delta_max']}] maxS={r['S_max']}")
        out.append(r)
    Path(__file__).resolve().parent.joinpath("r1509b2_m2n4_ext.json").write_text(
        json.dumps(out, indent=1), encoding="utf-8")


if __name__ == "__main__":
    main()
