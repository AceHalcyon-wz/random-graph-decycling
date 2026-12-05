# -*- coding: utf-8 -*-
"""R1511-F: 加边 {g,a} 的差分表 T(tA,tB) 的符号级推导与数值核验。

delta S = S(U+{g,a}) - S(U)
        = sum_{colorings of U} T(tA,tB)
T = FA*dA + FB*dB + (FA+FB-1)*eta,
  FA = 1[tA in {S,T2,P}]  (g,a 在 A 中不连通 -> e 可入 A)
  FB = 1[tB in {S,T2,P}], dA = eta(f(tA),tB)-eta(tA,tB), dB = eta(tA,f(tB))-eta(tA,tB),
  f = 合并 g,a 后的类型: S->T1, T1->T1, T2->I, P->I, I->I.
本脚本 (1) 打印 T 全表；(2) 在随机图上核验 delta S == sum T*c；(3) 报告负项类型。
"""
from __future__ import annotations

import itertools
import random
import sys
from collections import Counter
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from r1511a_split_lab import S_buckets  # noqa: E402

TYPES = ("S", "T1", "T2", "P", "I")
F = {"S": "T1", "T1": "T1", "T2": "I", "P": "I", "I": "I"}


def eta(ta, tb):
    v = 0
    if ta == "S" and tb == "I":
        v += 1
    if ta == "T1" and tb == "T2":
        v -= 1
    if ta == "P" and tb != "I":
        v -= 1
    return v


def T_table():
    T = {}
    for ta in TYPES:
        for tb in TYPES:
            FA = 1 if ta in ("S", "T2", "P") else 0
            FB = 1 if tb in ("S", "T2", "P") else 0
            dA = eta(F[ta], tb) - eta(ta, tb)
            dB = eta(ta, F[tb]) - eta(ta, tb)
            T[(ta, tb)] = FA * dA + FB * dB + (FA + FB - 1) * eta(ta, tb)
    return T


def main():
    T = T_table()
    print("deltaS coefficient table T(tA,tB):")
    print("      " + "".join(f"{t:>5}" for t in TYPES))
    for ta in TYPES:
        print(f"{ta:>4}  " + "".join(f"{T[(ta, tb)]:>5}" for tb in TYPES))
    neg = [(k, v) for k, v in T.items() if v < 0]
    pos = [(k, v) for k, v in T.items() if v > 0]
    print("negative entries:", neg)
    print("positive entries:", pos)
    # 数值核验：delta S == sum T*c
    rng = random.Random(7)
    bad = 0
    for t in range(80):
        n = rng.choice([5, 6, 7])
        m = rng.randint(n - 1, 2 * n - 2)
        E = sorted({tuple(sorted(rng.sample(range(n), 2))) for _ in range(m)})
        tri = tuple(rng.sample(range(n), 3))
        g, a, b = tri
        s0, C, _ = S_buckets(n, E, g, a, b)
        E1 = sorted(E + [(min(g, a), max(g, a))])
        s1, _, _ = S_buckets(n, E1, g, a, b)
        pred = sum(T[(ta, tb)] * C[ta][tb] for ta in TYPES for tb in TYPES)
        if pred != s1 - s0:
            bad += 1
            print("MISMATCH", n, E, tri, s0, s1, pred)
    print("table validation mismatches:", bad)


if __name__ == "__main__":
    main()