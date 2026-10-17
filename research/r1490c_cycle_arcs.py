# -*- coding: utf-8 -*-
"""R1490-C：纯环 U=C_k 的桶和按弧长三元组 (p,q,r) 的完整读数（找闭式）。"""
from __future__ import annotations
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from r1490_unicyclic_probe import bucket  # noqa: E402

if __name__ == "__main__":
    for k in range(3, 11):
        E = [(i, (i + 1) % k) for i in range(k)]
        seen = set()
        rows = []
        # 终端取 (0, p, p+q)，弧长 (p,q,r)
        for p in range(1, k):
            for q in range(1, k - p):
                r = k - p - q
                if r < 1:
                    continue
                key = tuple(sorted((p, q, r)))
                # 固定标号去看（同一多重集可能因 g 的位置不同而不同），用 key+位置
                tot, legit, _ = bucket(k, E, 0, p, p + q)
                rows.append((p, q, r, tot))
        print(f"--- C_{k} ---")
        for p, q, r, tot in rows:
            print(f"  arcs=({p},{q},{r})  S={tot}")
