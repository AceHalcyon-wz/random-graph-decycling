# -*- coding: utf-8 -*-
"""
R1490-D 判决实验 —— 逐边局部化猜想：
对任一 U、任一边 e、任一 (A',Abar') 把 U-e 分成两个森林的划分，令
    bracket = [A'+e 森林] * eta(type(A'+e), type(Abar')) + [Abar'+e 森林] * eta(type(A'), type(Abar'+e))
是否有 bracket <= 0？
若成立 => 每一条边都对总和的非正性"逐点负责"，S(U)<=0 无需归纳。
"""
from __future__ import annotations
import random
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from r1490_unicyclic_probe import ctype, eta, is_forest  # noqa: E402


def bracket(n, edges_full, e_idx, g, a, b, mask_without):
    """mask_without 是 U-e 上的 A' 选择（位序按 edges_full 去掉 e_idx 后的局部索引）。"""
    m = len(edges_full)
    others = [edges_full[i] for i in range(m) if i != e_idx]
    A = [others[i] for i in range(len(others)) if mask_without >> i & 1]
    B = [others[i] for i in range(len(others)) if not (mask_without >> i & 1)]
    if not is_forest(n, A) or not is_forest(n, B):
        return None
    e = edges_full[e_idx]
    val = 0
    # e 归 A
    A2 = A + [e]
    if is_forest(n, A2):
        val += eta(ctype(n, A2, g, a, b), ctype(n, B, g, a, b))
    # e 归 Abar
    B2 = B + [e]
    if is_forest(n, B2):
        val += eta(ctype(n, A, g, a, b), ctype(n, B2, g, a, b))
    return val


def rand_multigraph(n, m, rng):
    return [(rng.randrange(n), rng.randrange(n)) for _ in range(m)]


if __name__ == "__main__":
    rng = random.Random(2026)
    bad = []
    tested = 0
    for trial in range(1500):
        n = rng.randint(3, 6)
        m = rng.randint(2, min(10, n * (n - 1)))
        edges = [(u, v) for (u, v) in rand_multigraph(n, m, rng) if u != v]
        if len(edges) < 2:
            continue
        g, a, b = rng.sample(range(n), 3)
        e_idx = rng.randrange(len(edges))
        k = len(edges) - 1
        for mask in range(1 << k):
            val = bracket(n, edges, e_idx, g, a, b, mask)
            if val is None:
                continue
            tested += 1
            if val > 0:
                bad.append((val, n, edges, e_idx, (g, a, b), mask))
    print(f"brackets tested={tested}  positive={len(bad)}")
    for x in bad[:12]:
        print("  POS", x)
