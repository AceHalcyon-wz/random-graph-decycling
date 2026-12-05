# -*- coding: utf-8 -*-
"""R1500-E：split 桶和的"路径吸收"二部匹配判决 + 失败结构诊断。

映射规则（每个 (S,I) 染色至多一个像）：
  三叉分支点 v，臂 Pgv/Pav/Pbv：
    v 与 g 同 A-分量 -> 吸收 Pav（得 T1,T2）
    v 与 a 同分量   -> 吸收 Pbv（得 P,T1）
    v 与 b 同分量   -> 吸收 Pav（得 P,T2）
    v 孤立          -> 吸收 Pav ∪ Pbv（得 P,S）
  路径型（中间终端 x）：
    x=a -> 吸收 Pab（(P,T1)）; x=b -> 吸收 Pab（(P,T2)）; x=g -> 吸收 Pga（(T1,T2)）
"""
from __future__ import annotations
import itertools
import random
import sys
from collections import Counter
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from r1500_paths import (eta, enum_colorings, absorb_path_safe, steiner_info,
                         typ_edges, all_negative_images)  # noqa: E402


def comp_of(n, A, vs):
    p = list(range(n))

    def find(x):
        while p[x] != x:
            p[x] = p[p[x]]
            x = p[x]
        return x
    for u, v in A:
        ru, rv = find(u), find(v)
        if ru != rv:
            p[ru] = rv
    return [find(x) for x in vs]


def apply(A, B, S):
    Sset = set(S)
    return (frozenset(A) | Sset, frozenset(B) - Sset)


def build(n, E, g, a, b):
    cols = enum_colorings(n, E, g, a, b)
    pos = [(A, B) for (A, B, ta, tb) in cols if ta == "S" and tb == "I"]
    neg = {}
    for (A, B, ta, tb) in cols:
        e = eta(ta, tb)
        if e < 0:
            neg[frozenset((A, B))] = e
    diag = Counter()
    adj = []
    miss = []
    for (A, B) in pos:
        imgs_all = all_negative_images(n, A, B, g, a, b)
        if imgs_all:
            adj.append([frozenset(x) for x in imgs_all if frozenset(x) in neg])
        else:
            adj.append([])
        diag["imgs"] += len(imgs_all)
        miss.append((len(imgs_all), 0, "", ""))
        continue
        info = steiner_info(n, E, A, B, g, a, b)
        if info is None:
            diag["no_steiner"] += 1
            adj.append([])
            continue
        kind, v, arms = info
        if kind == "star":
            cg, ca, cb, cv = comp_of(n, A, [g, a, b, v])
            if cv == cg:
                S = absorb_path_safe(n, A, arms["av"], g, a, b); diag["star_v_g"] += 1
            elif cv == ca:
                S = absorb_path_safe(n, A, arms["bv"], g, a, b); diag["star_v_a"] += 1
            elif cv == cb:
                S = absorb_path_safe(n, A, arms["av"], g, a, b); diag["star_v_b"] += 1
            else:
                S1 = absorb_path_safe(n, A, arms["av"], g, a, b)
                A2 = frozenset(set(A) | set(S1))
                S2 = absorb_path(n, A2, arms["bv"], g, a, b)
                S = S1 + S2
                diag["star_v_iso"] += 1
            A2, B2 = apply(A, B, S)
        else:
            if v == a:
                A2, B2 = apply(A, B, absorb_path_safe(n, A, arms["ab"], g, a, b)); diag["path_mid_a"] += 1
            elif v == b:
                A2, B2 = apply(A, B, absorb_path_safe(n, A, arms["ab"], g, a, b)); diag["path_mid_b"] += 1
            else:
                A2, B2 = apply(A, B, absorb_path_safe(n, A, arms["ga"], g, a, b)); diag["path_mid_g"] += 1
        key = frozenset((A2, B2))
        if key in neg:
            adj.append([key])
        else:
            ta2 = typ_edges(n, A2, g, a, b)
            tb2 = typ_edges(n, B2, g, a, b)
            miss.append((kind, v, ta2, tb2))
            adj.append([])
    return pos, neg, adj, diag, miss


def kuhn(pos, neg, adj):
    match = {}
    def try_k(u, vis):
        for key in adj[u]:
            if key in vis:
                continue
            vis.add(key)
            if key not in match or try_k(match[key], vis):
                match[key] = u
                return True
        return False
    cnt = 0
    for u in range(len(pos)):
        if try_k(u, set()):
            cnt += 1
    return cnt


def main():
    rng = random.Random(4242)
    cases = []
    K4 = [(i, j) for i in range(4) for j in range(i + 1, 4)]
    cases.append(("K4", 4, K4))
    cases.append(("C4", 4, [(0, 1), (1, 2), (2, 3), (3, 0)]))
    cases.append(("K33", 6, [(i, 3 + j) for i in range(3) for j in range(3)]))
    Pet = [(0, 1), (1, 2), (2, 3), (3, 4), (4, 0), (0, 5), (1, 6), (2, 7), (3, 8), (4, 9),
           (5, 7), (7, 9), (9, 6), (6, 8), (8, 5)]
    cases.append(("Petersen", 10, Pet))
    for _ in range(10):
        n = rng.choice([5, 6])
        ap = list(itertools.combinations(range(n), 2))
        m = rng.randint(n, min(len(ap), 2 * n - 2))
        cases.append((f"rand{n}", n, rng.sample(ap, m)))
    TOT = Counter()
    for name, n, E in cases:
        tris = list(itertools.combinations(range(n), 3))
        if len(tris) > 4:
            tris = rng.sample(tris, 4)
        for tri in tris:
            pos, neg, adj, diag, miss = build(n, E, *tri)
            if not pos:
                continue
            ik = kuhn(pos, neg, adj)
            TOT["pos"] += len(pos); TOT["neg"] += len(neg); TOT["match"] += ik
            TOT.update(diag)
            status = "OK" if ik == len(pos) else "FAIL"
            print(f"{name} tri={tri}: |pos|={len(pos)} |neg|={len(neg)} match={ik} {status}")
            if ik < len(pos):
                print("    diag:", dict(diag), " miss:", dict(Counter((m[0], m[2], m[3]) for m in miss)))
    print("TOTAL", dict(TOT))


if __name__ == "__main__":
    main()
