# -*- coding: utf-8 -*-
"""
R1489 — 纯 split（E_2=∅）+ U 为森林：逐 ν 桶和的 27 项符号闭式。

设定
----
U 是森林，三标记 g,a,b。Y ⊆ U 为连接三者的极小子树，分支点 c，三臂
    e_a = Q_ca, e_b = Q_cb, e_g = Q_cg   （长度 ℓ_a, ℓ_b, ℓ_g > 0）
U 是森林 ⟹ 两两间路唯一 ⟹ g,a,b 的连通性只由三条臂是否整体落在 A 中决定：
    α = [e_a ⊆ A],  β = [e_b ⊆ A],  γ = [e_g ⊆ A]
    x := [g~_A a] = α∧γ,  y := [g~_A b] = β∧γ,  z := [a~_A b] = α∧β
撇号 = 对 Ā = U\A。U\Y 的边不影响三者连通性 ⟹ 只贡献常数因子 2^{|U|-|Y|}。

臂状态：每臂 ∈ {A, Ā, S}（全在 A / 全在 Ā / 被拆开），权重
    w(A)=w(Ā)=1,  w(S) = 2^ℓ - 2 =: p / q / r  （≥0）
⟹ 桶和 = 2^{|U|-|Y|} · Σ_{27 状态} w_a w_b w_g · η(状态)，
    η = σ(A)·ι(Ā) − τ_1(A)·τ_2(Ā) − π(A)·(1−ι(Ā))
    其中 σ=¬x∧¬y∧¬z, τ_1=x∧¬y, τ_2=y∧¬x, π=z∧¬x, ι=x∧y （Ā 侧同式）。

用法: python research/r1489_puresplit_forest.py
"""
from __future__ import annotations
import sys, itertools, json
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import sympy as sp

p, q, r = sp.symbols('p q r', nonnegative=True)   # 2^ℓ_a−2, 2^ℓ_b−2, 2^ℓ_g−2


def class_of(x, y, z):
    """返回 (σ, τ1, τ2, π, ι) 的 0/1 元组。合法型：000,100,010,001,111。"""
    i = 1 if (x and y) else 0
    t1 = 1 if (x and not y) else 0
    t2 = 1 if (y and not x) else 0
    pi = 1 if (z and not x) else 0
    s = 1 if (not x and not y and not z) else 0
    return s, t1, t2, pi, i


def state_vals(u_a, u_b, u_g, side):
    """side='A' 给 (α,β,γ)；side='B' 给 (α',β',γ')。"""
    out = []
    for u in (u_a, u_b, u_g):
        if u == 'A':
            out.append(1 if side == 'A' else 0)
        elif u == 'B':
            out.append(0 if side == 'A' else 1)
        else:  # 'S' 拆开
            out.append(0)
    return tuple(out)


def weight(u, sym):
    return sym if u == 'S' else sp.Integer(1)


def total():
    tot = sp.Integer(0)
    rows = []
    for ua, ub, ug in itertools.product('ABS', repeat=3):
        al, be, ga = state_vals(ua, ub, ug, 'A')
        ap, bp, gp = state_vals(ua, ub, ug, 'B')
        x = al and ga
        y = be and ga
        z = al and be
        xp = ap and gp
        yp = bp and gp
        s, t1, t2, pi, i = class_of(bool(x), bool(y), bool(z))
        sp_, t1p, t2p, pip, ip = class_of(bool(xp), bool(yp), bool(ap and bp))
        eta = s * ip - t1 * t2p - pi * (1 - ip)
        w = weight(ua, p) * weight(ub, q) * weight(ug, r)
        tot += sp.expand(w * eta)
        rows.append((''.join((ua, ub, ug)), int(eta), str(w)))
    return sp.expand(tot), rows


if __name__ == "__main__":
    tot, rows = total()
    print("27 项 η 值：")
    for nm, e, w in rows:
        if e or 'S' in nm:
            print(f"   {nm}: eta={e:+d}  w={w}")
    print("\n桶和 Σ w·η =", sp.factor(tot))
    # 非负性检查：p,q,r ≥ 0 上是否 ≤ 0
    print("化简:", sp.simplify(tot))
    # 采样验证
    import random
    rng = random.Random(0)
    bad = 0
    for _ in range(2000):
        v = {p: rng.randint(0, 60), q: rng.randint(0, 60), r: rng.randint(0, 60)}
        if tot.subs(v) > 0:
            bad += 1
    print("随机采样 (p,q,r ∈ [0,60]) 中 Σ>0 的次数 =", bad)
