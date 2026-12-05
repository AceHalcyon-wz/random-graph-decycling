# -*- coding: utf-8 -*-
"""R1509-E 补充 2：爬升引理的「自然选边规则」否证。

候选规则 R2：e 的两端都非终端，且都在 $U$ 的 2-核内。
判据：对每个 (U;g,a,b)（atlas n<=7、m<=2n-5），若规则给出候选集，
则要求 max_{e in 候选} S(U+e) >= S(U)。统计失败数。
"""
from __future__ import annotations

import collections
import itertools
import json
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


def core2(n, E):
    deg = [0] * n
    adj = [[] for _ in range(n)]
    for u, v in E:
        deg[u] += 1
        deg[v] += 1
        adj[u].append(v)
        adj[v].append(u)
    q = collections.deque([i for i in range(n) if deg[i] < 2])
    inC = [True] * n
    while q:
        x = q.popleft()
        if not inC[x]:
            continue
        inC[x] = False
        for y in adj[x]:
            if inC[y]:
                deg[y] -= 1
                if deg[y] < 2:
                    q.append(y)
    return inC


def main():
    import networkx as nx
    tot = fail_rule = no_climb = 0
    ex = []
    for G in nx.graph_atlas_g():
        n = G.number_of_nodes()
        if n < 4 or n > 7 or not nx.is_connected(G):
            continue
        H = nx.convert_node_labels_to_integers(G)
        E0 = [tuple(sorted(e)) for e in H.edges()]
        m = len(E0)
        if m > 2 * n - 5:
            continue
        inC = core2(n, E0)
        allE = list(itertools.combinations(range(n), 2))
        S0 = set(E0)
        miss = [e for e in allE if e not in S0]
        cand = [e for e in miss if inC[e[0]] and inC[e[1]]]
        for tri in itertools.combinations(range(n), 3):
            s0 = S_of(n, E0, tri)
            tot += 1
            best = max(S_of(n, E0 + [e], tri) for e in miss)
            if best < s0:
                no_climb += 1
                continue
            a = [e for e in cand if e[0] not in tri and e[1] not in tri]
            if not a or max(S_of(n, E0 + [e], tri) for e in a) < s0:
                fail_rule += 1
                if len(ex) < 5:
                    ex.append(dict(n=n, m=m, edges=[list(x) for x in E0], tri=list(tri), S0=s0))
    out = dict(cases=tot, rule2_fail=fail_rule, no_climb=no_climb, examples=ex)
    print(f"cases={tot} rule2_fail={fail_rule} no_climb={no_climb}")
    Path(__file__).resolve().parent.joinpath("r1509e3_predicate.json").write_text(
        json.dumps(out, indent=1), encoding="utf-8")


if __name__ == "__main__":
    main()
