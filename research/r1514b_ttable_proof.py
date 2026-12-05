# -*- coding: utf-8 -*-
"""R1514-B: 25 类 T-表的精确代数核验（终端边恒等式 (I1)/(I2) 的机器证明）。

框架：U 上每个合法二染 c 类型 (tA,tB)。往 U 加一条终端边 e：
  Delta := S(U+e) - S(U) = sum_c T(c),
  T(c) = FA*eta(fA(c),tB) + FB*eta(tA,fB(c)) - eta(tA,tB),
  FA = 1[端点未在 A 中连通]，fX = 在颜色 X 中合并端点后的类型。

关键点（本脚本的新增内容）：T-表恒等式只能在**可实现桶向量**上成立，而桶向量满足
颜色交换对称 c_XY = c_YX（A<->B 双射给出）。故恒等式应模去 span{e_(X,Y) - e_(Y,X)} 核验。

断言：
  (I1a) e={g,a}: sum T = -S  (mod 色交换对称)  =>  S(U+{g,a}) = 0
  (I1b) e={g,b}: 同
  (I2)  e={a,b}: sum T = -c_SS - 2c_SP - S  (mod 对称)  =>  S(U+{ab}) = -c_SS-2c_SP <= 0
"""
from __future__ import annotations

import sys

TYPES = ("S", "T1", "T2", "P", "I")
BITS = {"S": (0, 0, 0), "T1": (1, 0, 0), "T2": (0, 1, 0), "P": (0, 0, 1), "I": (1, 1, 1)}


def eta(ta, tb):
    v = 0
    if ta == "S" and tb == "I":
        v += 1
    if ta == "T1" and tb == "T2":
        v -= 1
    if ta == "P" and tb != "I":
        v -= 1
    return v


def fuse(t, pair):
    """pair 的两个端点加入连通集后做三元传递闭包，返回新类型。pair in {(0,1),(0,2),(1,2)}."""
    x, y, z = BITS[t]
    conn = {(i, i) for i in range(3)}
    for (u, v), bit in zip(((0, 1), (0, 2), (1, 2)), (x, y, z)):
        if bit:
            conn.add((u, v))
            conn.add((v, u))
    conn.add(pair)
    conn.add((pair[1], pair[0]))
    changed = True
    while changed:
        changed = False
        for i in range(3):
            for j in range(3):
                for k in range(3):
                    if (i, j) in conn and (j, k) in conn and (i, k) not in conn:
                        conn.add((i, k))
                        changed = True
    X, Y, Z = int((0, 1) in conn), int((0, 2) in conn), int((1, 2) in conn)
    for name, bits in BITS.items():
        if bits == (X, Y, Z):
            return name
    raise ValueError((X, Y, Z))


IDX = {(0, 1): 0, (0, 2): 1, (1, 2): 2}


def table(pair):
    p = tuple(sorted(pair))
    T = {}
    for ta in TYPES:
        for tb in TYPES:
            FA = 1 if not BITS[ta][IDX[p]] else 0
            FB = 1 if not BITS[tb][IDX[p]] else 0
            val = 0
            if FA:
                val += eta(fuse(ta, p), tb)
            if FB:
                val += eta(ta, fuse(tb, p))
            T[(ta, tb)] = val - eta(ta, tb)
    return T


def S_coeff():
    c = {(ta, tb): 0 for ta in TYPES for tb in TYPES}
    c[("S", "I")] += 1
    c[("T1", "T2")] -= 1
    for tb in TYPES:
        if tb != "I":
            c[("P", tb)] -= 1
    return c


def check(name, T, target, verbose=False):
    """可实现桶向量满足 c_XY = c_YX（颜色交换双射）。
    故恒等式只需模去这些约束：差值矩阵 d_XY = T_XY - target_XY 必须**反对称**（对角 0）。"""
    diff = {k: T[k] - target[k] for k in T}
    bad = {}
    for ta in TYPES:
        for tb in TYPES:
            if diff[(ta, tb)] + diff[(tb, ta)] != 0:
                bad[(ta, tb)] = diff[(ta, tb)] + diff[(tb, ta)]
    print(f"{name}: symmetric-part nonzero = {bad if bad else 'none'}")
    if verbose:
        print("   diff:", {k: v for k, v in diff.items() if v != 0})
    return not bad


def main():
    S = S_coeff()
    negS = {k: -v for k, v in S.items()}
    print("== T-table e={g,a} ==")
    Tga = table((0, 1))
    for ta in TYPES:
        print("  ", ta, [Tga[(ta, tb)] for tb in TYPES])
    ok1 = check("I1a (e=ga): sumT == -S", Tga, negS)
    print("== T-table e={g,b} ==")
    Tgb = table((0, 2))
    for ta in TYPES:
        print("  ", ta, [Tgb[(ta, tb)] for tb in TYPES])
    ok2 = check("I1b (e=gb): sumT == -S", Tgb, negS)
    print("== T-table e={a,b} ==")
    Tab = table((1, 2))
    for ta in TYPES:
        print("  ", ta, [Tab[(ta, tb)] for tb in TYPES])
    tgt = {k: -S[k] for k in S}
    tgt[("S", "S")] -= 1
    tgt[("S", "P")] -= 2
    ok3 = check("I2 (e=ab): sumT == -cSS-2cSP-S", Tab, tgt)
    # 反事实检验：若忽略颜色交换对称，三条断言应全假（证明该对称不可省）
    raw_bad = 0
    for T, target in ((Tga, negS), (Tgb, negS), (Tab, tgt)):
        if any(T[k] != target[k] for k in T):
            raw_bad += 1
    print("raw (ignoring colour-swap symmetry) failures:", raw_bad, "/3  (expect 3)")
    allok = ok1 and ok2 and ok3 and raw_bad == 3
    print("VERDICT:", "PASS - all three identities hold modulo colour-swap symmetry"
          if allok else "FAIL")
    sys.exit(0 if allok else 1)


if __name__ == "__main__":
    main()