# -*- coding: utf-8 -*-
"""
R1490-H：纯环 U=C_k 的 27 项符号闭式（sympy 精确）。
弧长 p,q,r（g→a 不经 b、a→b 不经 g、b→g 不经 a）。
状态：每弧 ∈ {A, B, S}，权 1,1,(2^ell-2)。
型判据（合法染色 = 非单色，弧被拆开时两侧都不连通）：
  x = [p⊆A] ∨ ([q⊆A] ∧ [r⊆A])，y = [r⊆A] ∨ ([p⊆A]∧[q⊆A])，z = [q⊆A] ∨ ([p⊆A]∧[r⊆A])
  （B 侧同式；A 侧与 B 侧共用同一状态向量：A/B/S）
猜想：Sigma = -(2^p-2)(2^r-2).
"""
from __future__ import annotations
import itertools
import sympy as sp

P, Q, R = sp.symbols('P Q R', nonnegative=True)   # 拆开权 = 2^ell - 2


def typ(pa, qa, ra):
    x = pa or (qa and ra)
    y = ra or (pa and qa)
    z = qa or (pa and ra)
    if x and y:
        return "I"
    if x:
        return "T1"
    if y:
        return "T2"
    if z:
        return "P"
    return "S"


def eta(ta, tb):
    return (1 if ta == "S" else 0) * (1 if tb == "I" else 0) \
        - (1 if ta == "T1" else 0) * (1 if tb == "T2" else 0) \
        - (1 if ta == "P" else 0) * (1 - (1 if tb == "I" else 0))


def total():
    tot = sp.Integer(0)
    rows = []
    for st in itertools.product("ABS", repeat=3):
        w = sp.Integer(1)
        for s, sym in zip(st, (P, Q, R)):
            if s == "S":
                w *= sym
        pa, qa, ra = (s == "A" for s in st)
        pb, qb, rb = (s == "B" for s in st)
        tA, tB = typ(pa, qa, ra), typ(pb, qb, rb)
        e = eta(tA, tB)
        tot += w * e
        if e or "S" in st:
            rows.append(("".join(st), tA, tB, e, sp.factor(w)))
    return sp.expand(tot), rows


if __name__ == "__main__":
    tot, rows = total()
    print("非零项：")
    for r in rows:
        if r[3]:
            print("  ", r)
    print("Sigma =", sp.factor(tot))
    print("是否为 -P*R :", sp.simplify(tot + P * R) == 0)
