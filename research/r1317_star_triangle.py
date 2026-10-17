# -*- coding: utf-8 -*-
"""
R1317 — 森林多项式的**星-三角（Y–Δ）变换**（带显式修正项）。

算子级推导（R1314 的类向量转移机制）：对三腿星 z★{x,y,z}（腿权 a,b,c，A:=a+b+c），
与"在 x,y,z 上并联一个有效三角"（边权 p'=ab/(1+A), q'=bc/(1+A), r'=ac/(1+A)）
的转移算子逐矩阵元比对：
  σ=1^3 行：1^3 项 (1+A) ✓；2+1 三项 ab,bc,ac ✓；**3 项差 ← 星给 abc，三角给 abc·A/(1+A)**
  σ=2+1 行：完全一致（自身 1+A；3 项 (a+b)c）
  σ=3   行：完全一致（1+A）
⟹ T_star = (1+A)·T_triangle + K·E(1^3→3)，K = abc/(1+A)。

故（对任意 H，含 x,y,z；⊕ 表示并联加入该三条边，若已有边则权重相加）：
  Z(H + w★{x,y,z}) = (1+A)·Z(H ⊕ Δ(p',q',r')) + K·S,
  S := Σ_{F 森林 of H : x,y,z 三两在不同分量} w(F).

推论（Δ 侧）：若 T=V(e)∪V(f) 与 {x,y,z} 不交，则星的合并不改变 T-划分 ⟹
四类权和（¬X,¬Y,BAD,all）**各自**满足同一分解，S_C := Σ_{σ: T-部∈C, 三腿部=1^3} ω_σ。
"""
from __future__ import annotations

import json
import random
import sys
import time
from fractions import Fraction
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from research.r1314_cone_hub import DSU, _out   # noqa: E402


def Z_sum(nV, edges, weights, one, restrict=None):
    """restrict: None 或 callable(dsu) -> bool（额外筛选，用于 S 项）。"""
    dsu = DSU(nV)
    m = len(edges)
    tot = one * 0

    def rec(i, w):
        nonlocal tot
        if i == m:
            if restrict is None or restrict(dsu):
                tot = tot + w
            return
        rec(i + 1, w)
        u, v = edges[i]
        if dsu.find(u) != dsu.find(v):
            s = dsu.snap()
            dsu.union(u, v)
            rec(i + 1, w * weights[i])
            dsu.rest(s)

    rec(0, one)
    return tot


def sep_pred(C):
    xs, ys, zs = C

    def f(dsu):
        a, b, c = dsu.find(xs), dsu.find(ys), dsu.find(zs)
        return a != b and b != c and a != c
    return f


def check_instance(nV, edges, W, C, legs):
    """返回 (lhs, rhs, ok)。"""
    a, b, c = legs
    A = a + b + c
    K = a * b * c / (1 + A)
    p = a * b / (1 + A)
    q = b * c / (1 + A)
    r = a * c / (1 + A)
    one = Fraction(1)

    # lhs: H + w★C
    z = nV
    e1 = list(edges) + [(z, C[0]), (z, C[1]), (z, C[2])]
    w1 = list(W) + [a, b, c]
    lhs = Z_sum(nV + 1, e1, w1, one)

    # rhs: (1+A)·Z(H ⊕ Δ) + K·S
    xs, ys, zs = C
    e2 = list(edges) + [(min(xs, ys), max(xs, ys)),
                        (min(ys, zs), max(ys, zs)),
                        (min(xs, zs), max(xs, zs))]
    w2 = list(W) + [p, q, r]
    Ztri = Z_sum(nV, e2, w2, one)
    S = Z_sum(nV, edges, W, one, restrict=sep_pred(C))
    rhs = (1 + A) * Ztri + K * S
    return lhs, rhs, lhs == rhs


def mode_check(ninst=300, seed=0, maxm=9):
    rng = random.Random(seed)
    bad = []
    n = 0
    t0 = time.time()
    for it in range(ninst):
        nV = rng.randint(4, 8)
        pool = [(i, j) for i in range(nV) for j in range(i + 1, nV)]
        m = rng.randint(1, min(maxm, len(pool)))
        edges = rng.sample(pool, m)
        W = [Fraction(rng.randint(1, 9), rng.randint(1, 9)) *
             Fraction(10) ** rng.choice([-2, -1, 0, 1, 2])
             for _ in edges]
        C = rng.sample(range(nV), 3)
        legs = [Fraction(rng.randint(1, 9), rng.randint(1, 9)) *
                Fraction(10) ** rng.choice([-2, -1, 0, 1, 2])
                for _ in range(3)]
        lhs, rhs, ok = check_instance(nV, edges, W, C, legs)
        n += 1
        if not ok:
            bad.append({'edges': [list(e) for e in edges],
                        'w': [str(x) for x in W], 'C': C,
                        'legs': [str(x) for x in legs],
                        'lhs': str(lhs), 'rhs': str(rhs)})
            print('  MISMATCH', bad[-1], flush=True)
        if (it + 1) % 50 == 0:
            print(f'  [{it+1}/{ninst}] {time.time()-t0:.0f}s', flush=True)
    rep = {'n': n, 'mismatch': len(bad), 'bad': bad[:5]}
    print(json.dumps({'n': n, 'mismatch': len(bad)}))
    _out(f'r1317_startri_s{seed}.json', rep)
    return rep


def main():
    mode = sys.argv[1] if len(sys.argv) > 1 else 'check'
    if mode == 'check':
        mode_check(int(sys.argv[2]) if len(sys.argv) > 2 else 300,
                   int(sys.argv[3]) if len(sys.argv) > 3 else 0)
    else:
        print('unknown', mode)


if __name__ == '__main__':
    main()
