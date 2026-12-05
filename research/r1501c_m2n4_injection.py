# -*- coding: utf-8 -*-
"""R1501-C 验证：m = 2n-4 时的显式单射
   (S,I) 染色 (A 三树, B 生成树)  ->  (n-2,n-2) 层负染色
按 g 在商树 C1-C2-C3 中的位置选边 e，验证像为 (P,T1)/(P,T2)/(T1,T2) 且互不相同。
"""
from __future__ import annotations
import itertools
import sys
from collections import Counter, defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from r1500_paths import DSU, typ_edges, eta, enum_colorings  # noqa: E402


def comps_of(n, A):
    d = DSU(n)
    for u, v in A:
        d.union(u, v)
    groups = defaultdict(set)
    for v in range(n):
        groups[d.find(v)].add(v)
    return {frozenset(s) for s in groups.values()}


def building(n, A, B, g, a, b):
    """路径商图（qedges=2）：
       若 C_a-C_b 相邻 -> 移之：A'=P，B' 断开 C_a|C_b，g 与 a 或 b 同侧 -> (P,T1)/(P,T2)。
       否则 g 居中（C_a-C_g-C_b）-> 移 C_g-C_a：A'=T1，B' 断开 -> g~b -> (T1,T2)。
       三角形商图（qedges=3）返回 None（残余）。"""
    comps = list(comps_of(n, A))
    if len(comps) != 3:
        return None
    cid = {}
    for i, C in enumerate(comps):
        for v in C:
            cid[v] = i
    qedges = [(cid[u], cid[v], (u, v)) for (u, v) in B if cid[u] != cid[v]]
    if len(qedges) != 2:
        return None
    ca, cb, cg = cid[a], cid[b], cid[g]
    ab = [qe for qe in qedges if {qe[0], qe[1]} == {ca, cb}]
    if ab:
        e = ab[0][2]; kind = "ab"
    else:
        ga = [qe for qe in qedges if {qe[0], qe[1]} == {cg, ca}]
        if not ga:
            return None
        e = ga[0][2]; kind = "ga"
    return frozenset(A) | {e}, frozenset(B) - {e}, kind


def main():
    cases = []
    C4 = [(0, 1), (1, 2), (2, 3), (3, 0)]
    cases.append(("C4", 4, C4))
    Q3 = [(0, 1), (0, 2), (0, 4), (1, 3), (1, 5), (2, 3), (2, 6), (3, 7), (4, 5), (4, 6), (5, 7), (6, 7)]
    cases.append(("Q3", 8, Q3))
    # K4 加一条悬挂边？ m=2n-4 需 n=5,m=6：K4 减一边 + 顶点?
    cases.append(("K4_e", 4, [(0, 1), (0, 2), (1, 2), (2, 3)]))
    for name, n, E in cases:
        print(f"\n=== {name} n={n} m={len(E)}")
        for tri in itertools.combinations(range(n), 3):
            cols = enum_colorings(n, E, *tri)
            pos = [(A, B) for (A, B, ta, tb) in cols if ta == "S" and tb == "I"]
            if not pos:
                continue
            imgs = []
            bad = 0
            for (A, B) in pos:
                r = building(n, A, B, *tri)
                if r is None:
                    bad += 1
                    continue
                A2, B2, kind = r
                ta2 = typ_edges(n, A2, *tri)
                tb2 = typ_edges(n, B2, *tri)
                imgs.append((A2, B2, ta2, tb2, kind))
            uniq = len({(A2, B2) for (A2, B2, _, _, _) in imgs})
            negok = all(eta(t1, t2) < 0 for (_, _, t1, t2, _) in imgs)
            print(f" tri={tri}: |SI|={len(pos)} built={len(imgs)} bad={bad} uniq={uniq} all_neg={negok} types={dict(Counter((t1,t2) for (_,_,t1,t2,_) in imgs))}")


if __name__ == "__main__":
    main()
