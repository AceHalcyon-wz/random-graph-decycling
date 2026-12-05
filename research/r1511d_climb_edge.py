# -*- coding: utf-8 -*-
"""R1511-D: 爬升引理（GAP-61）的候选边判决：S(U+e) >= S(U) 由哪条 e 实现？

GAP-61：forall U (m <= 2n-5) exists e not in E: S(U+e) >= S(U)。自然强化均假
（"两端非终端"版 / 非边平均版 / 2-核内版，见 R1509-E）。本脚本判决"终端对"候选：
  e in {{g,a},{g,b},{a,b}}（可平行）；以及"任一新增边"的存在性上界。
"""
from __future__ import annotations

import itertools
import json
import random
import sys
from collections import Counter
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from r1511a_split_lab import S_buckets, atlas_graphs  # noqa: E402


def S(n, edges, tri):
    if not edges:
        return 0
    s, C, _ = S_buckets(n, edges, *tri)
    return s


def main():
    mode = sys.argv[1] if len(sys.argv) > 1 else "atlas"
    if mode == "atlas":
        maxn = int(sys.argv[2]) if len(sys.argv) > 2 else 6
        stat = Counter()
        tot = 0
        fail_cases = []
        for n, E, G in atlas_graphs(maxn):
            m = len(E)
            if m > 2 * n - 5:
                continue
            Es = set(E)
            for tri in itertools.combinations(range(n), 3):
                g, a, b = tri
                s0 = S(n, E, tri)
                tot += 1
                cands = {"ga": (min(g, a), max(g, a)), "gb": (min(g, b), max(g, b)),
                         "ab": (min(a, b), max(a, b))}
                any_ok = False
                for name, e in cands.items():
                    s1 = S(n, E + [e], tri)
                    if s1 >= s0:
                        stat[name] += 1
                        any_ok = True
                # 全部候选新增边
                allok = False
                for u, v in itertools.combinations(range(n), 2):
                    e = (u, v)
                    if e in Es:
                        continue
                    s1 = S(n, E + [e], tri)
                    if s1 >= s0:
                        allok = True
                        break
                stat["any_terminal_pair"] += any_ok
                stat["any_new_edge"] += allok
                if not allok:
                    fail_cases.append((n, E, tri, s0))
                if not any_ok:
                    stat["no_terminal_pair_ok"] += 1
        print(f"atlas n<={maxn}: {tot} judgments (m<=2n-5)")
        for k, v in sorted(stat.items()):
            print(f"  {k}: {v}/{tot}")
        print("fails (no new edge climbs):", len(fail_cases), fail_cases[:5])
    elif mode == "detail":
        # 对若干具体图打印 S(U) 与加各终端边的变化
        maxn = int(sys.argv[2]) if len(sys.argv) > 2 else 6
        shown = 0
        for n, E, G in atlas_graphs(maxn):
            m = len(E)
            if m > 2 * n - 5:
                continue
            for tri in itertools.combinations(range(n), 3):
                g, a, b = tri
                s0 = S(n, E, tri)
                vals = {}
                for name, e in {"ga": (min(g, a), max(g, a)), "gb": (min(g, b), max(g, b)),
                                "ab": (min(a, b), max(a, b))}.items():
                    vals[name] = S(n, E + [e], tri) - s0
                if shown < 40 and all(v < 0 for v in vals.values()):
                    print(f"n={n} m={m} E={E} tri={tri} S={s0} dS={vals}")
                    shown += 1
        print("shown:", shown)


if __name__ == "__main__":
    main()