# -*- coding: utf-8 -*-
"""R1509-E 补充：爬升引理在 n=8 的随机抽样判决（atlas 只到 n=7）。

样本：40 个 n=8、m=11（=2n-5）随机图（最小度 >=1），每图随机 8 个三元组；
对每个 (图,三元组) 检验 exists e not in E: S(U+e) >= S(U)。
落盘：research/r1509e2_climb_n8.json
"""
from __future__ import annotations

import itertools
import json
import random
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from r1509a_pp_engine import part_pairs, matrix_from_pairs, stats  # noqa: E402

_CACHE = {}


def S_of(n, E, tri):
    k = (tuple(sorted(E)), tri)
    if k in _CACHE:
        return _CACHE[k]
    v = stats(matrix_from_pairs(n, part_pairs(n, list(E)), tri[0], tri[1], tri[2]))["S"]
    _CACHE[k] = v
    return v


def main(n=8, m=11, graphs=40, ntri=8, seed=777):
    rng = random.Random(seed)
    pairs = list(itertools.combinations(range(n), 2))
    tot = nocl = used = 0
    ex = []
    while used < graphs:
        E = [pairs[rng.randrange(len(pairs))] for _ in range(m)]
        deg = [0] * n
        for u, v in E:
            deg[u] += 1
            deg[v] += 1
        if min(deg) < 1:
            continue
        used += 1
        miss = [e for e in pairs if e not in set(E)]
        for tri in rng.sample(list(itertools.combinations(range(n), 3)), ntri):
            s0 = S_of(n, E, tri)
            best = max(S_of(n, E + [e], tri) for e in miss)
            tot += 1
            if best < s0:
                nocl += 1
                if len(ex) < 5:
                    ex.append(dict(edges=[list(x) for x in E], tri=list(tri), S0=s0, best=best))
    out = dict(n=n, m=m, graphs=used, cases=tot, no_climb=nocl, examples=ex)
    print(f"n={n} m={m}: graphs={used} cases={tot} no-climb={nocl}")
    Path(__file__).resolve().parent.joinpath("r1509e2_climb_n8.json").write_text(
        json.dumps(out, indent=1), encoding="utf-8")


if __name__ == "__main__":
    main()
