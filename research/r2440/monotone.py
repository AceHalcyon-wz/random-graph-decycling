# -*- coding: utf-8 -*-
"""R2440：T_c 在加边下的单调性检验（值级与系数级）"""
import itertools
import json
import os
import random
from fractions import Fraction as F

OUT = os.path.join("decycling_results", "finiten", "r2440_monotone.json")


def poly_classes(n, edges, u, v, w):
    """返回五个类计数多项式（系数列表，index=度数）"""
    m = len(edges)
    deg = m
    poly = [[F(0)] * (deg + 1) for _ in range(5)]
    parent = list(range(n))
    size = [1] * n

    def find(x):
        while parent[x] != x:
            x = parent[x]
        return x

    def cls():
        cu, cv, cw = find(u), find(v), find(w)
        if cu == cv == cw:
            return 4
        if cu == cv:
            return 1
        if cv == cw:
            return 2
        if cu == cw:
            return 3
        return 0

    def dfs(i, k):
        if i == m:
            poly[cls()][k] += F(1)
            return
        dfs(i + 1, k)
        a, b = edges[i]
        ra, rb = find(a), find(b)
        if ra != rb:
            if size[ra] < size[rb]:
                ra, rb = rb, ra
            parent[rb] = ra
            size[ra] += size[rb]
            dfs(i + 1, k + 1)
            parent[rb] = rb
            size[ra] -= size[rb]

    dfs(0, 0)
    return poly


def Tc_poly(n, edges, u, v, w):
    p = poly_classes(n, edges, u, v, w)
    Z1, A, B, C, E = p
    d = max(len(x) for x in p)
    out = [F(0)] * (2 * d)
    def conv(x, y):
        r = [F(0)] * (len(x) + len(y) - 1)
        for i, a in enumerate(x):
            if a:
                for j, b in enumerate(y):
                    if b:
                        r[i + j] += a * b
        return r
    t1 = conv([a + c for a, c in zip(A, C)], [b + c for b, c in zip(B, C)])
    # -n*(e-c) = -Z1*E + Z1*C
    t2 = conv(Z1, E)
    t3 = conv(Z1, C)
    L = max(len(t1), len(t2), len(t3))
    out = [F(0)] * L
    for i in range(L):
        out[i] = (t1[i] if i < len(t1) else 0) - (t2[i] if i < len(t2) else 0) + (t3[i] if i < len(t3) else 0)
    while out and out[-1] == 0:
        out.pop()
    return out


def main():
    rng = random.Random(20261202)
    rows = []
    mono_val = 0
    mono_coef = 0
    viol_val = []
    viol_coef = []
    for trial in range(400):
        n = rng.choice([4, 5, 6])
        pairs = list(itertools.combinations(range(n), 2))
        m = rng.randint(3, min(len(pairs) - 1, 11))
        es = rng.sample(pairs, m)
        rest = [p for p in pairs if p not in es]
        if not rest:
            continue
        add = rng.choice(rest)
        u, v, w = rng.sample(range(n), 3)
        p0 = Tc_poly(n, es, u, v, w)
        p1 = Tc_poly(n, es + [add], u, v, w)
        L = max(len(p0), len(p1))
        diff = [(p1[i] if i < len(p1) else F(0)) - (p0[i] if i < len(p0) else F(0)) for i in range(L)]
        val0 = sum((p0[i] if i < len(p0) else F(0)) * (2 ** i) for i in range(L))
        val1 = sum((p1[i] if i < len(p1) else F(0)) * (2 ** i) for i in range(L))
        rows.append({"n": n, "edges": es, "add": add, "triple": [u, v, w],
                     "Tc0_coeffs": [str(x) for x in p0], "Tc1_coeffs": [str(x) for x in p1],
                     "diff_coeffs": [str(x) for x in diff],
                     "t2_Tc0": str(val0), "t2_Tc1": str(val1)})
        if val1 >= val0:
            mono_val += 1
        else:
            viol_val.append(rows[-1])
        if all(x >= 0 for x in diff):
            mono_coef += 1
        else:
            viol_coef.append(rows[-1])
    res = {"trials": len(rows), "monotone_value": mono_val, "monotone_coeff": mono_coef,
           "viol_value": len(viol_val), "viol_coeff": len(viol_coef),
           "viol_value_examples": viol_val[:3],
           "viol_coeff_examples": viol_coef[:3]}
    os.makedirs(os.path.dirname(OUT), exist_ok=True)
    with open(OUT, "w", encoding="utf-8") as f:
        json.dump(res, f, ensure_ascii=False, indent=1)
    print(json.dumps({"trials": res["trials"], "mono_val": mono_val, "mono_coef": mono_coef,
                      "viol_val": len(viol_val), "viol_coef": len(viol_coef)}, ensure_ascii=False))
    for ex in viol_val[:2]:
        print("VALVIOL", ex["n"], ex["edges"], ex["add"], ex["triple"], ex["t2_Tc0"], ex["t2_Tc1"])
    for ex in viol_coef[:2]:
        print("COEFVIOL", ex["n"], ex["edges"], ex["add"], ex["triple"], ex["diff_coeffs"])


if __name__ == "__main__":
    main()
