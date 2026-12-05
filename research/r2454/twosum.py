# -*- coding: utf-8 -*-
"""R2454: 二和的分拆格传递公式 (5 点 = {u,v,w,x,y}, Bell(5)=52 态).
tau(H) = sum_{pi,sigma} N_H(pi,sigma) Phi(cl pi, cl sigma),
二和 alpha = beta U_{xy} gamma:  N_alpha = N_beta * N_gamma  (分拆格 join 卷积).
"""
import sys
import os
import json
import itertools

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "r2442"))
from onesum_shell import forests, find, PHI  # noqa

IDX = {(0, 0, 0): 0, (1, 0, 0): 1, (0, 1, 0): 2, (0, 0, 1): 3, (1, 1, 1): 4}


def canon(lab):
    m = {}
    out = []
    for x in lab:
        if x not in m:
            m[x] = len(m)
        out.append(m[x])
    return tuple(out)


def join(p, q):
    n = len(p)
    par = list(range(n))

    def f(x):
        while par[x] != x:
            x = par[x]
        return x

    for lab in (p, q):
        for i in range(n):
            for j in range(i + 1, n):
                if lab[i] == lab[j]:
                    ri, rj = f(i), f(j)
                    if ri != rj:
                        par[ri] = rj
    return canon([f(i) for i in range(n)])


def cls_of_part(pi):
    # 点序 (u,v,w,x,y) = (0,1,2,3,4)
    uv = pi[0] == pi[1]
    vw = pi[1] == pi[2]
    uw = pi[0] == pi[2]
    if uv and vw:
        return 4
    return IDX[(1 if uv else 0, 1 if vw else 0, 1 if uw else 0)]


def N_table(E, tm, xy, nvert):
    """返回 {(part_F, part_G): count}, 点序 (u,v,w,x,y)."""
    pts = list(tm) + list(xy)
    n = max([max(f) for f in E] + pts) + 1
    tabs = forests(E, n)
    cls = {}
    for (mask, pc, par) in tabs:
        cls[mask] = canon([find(par, p) for p in pts])
    full = (1 << len(E)) - 1
    out = {}
    for m1, p1 in cls.items():
        m2 = full ^ m1
        if m2 in cls:
            out[(p1, cls[m2])] = out.get((p1, cls[m2]), 0) + 1
    return out


def tau_from_N(N):
    tot = 0
    for (p, s), c in N.items():
        tot += c * PHI[cls_of_part(p)][cls_of_part(s)]
    return tot


def tau_direct(E, tm):
    n = max([max(f) for f in E] + list(tm)) + 1
    cls = {}
    for (mask, pc, par) in forests(E, n):
        u, v, w = tm
        cu, cv, cw = find(par, u), find(par, v), find(par, w)
        cls[mask] = IDX[(1 if cu == cv else 0, 1 if cv == cw else 0, 1 if cu == cw else 0)]
    full = (1 << len(E)) - 1
    return sum(PHI[c1][cls[m2]] for m1, c1 in cls.items() if (m2 := full ^ m1) in cls)


def conv(Nb, Ng, xy):
    out = {}
    for (p1, s1), c1 in Nb.items():
        for (p2, s2), c2 in Ng.items():
            # 林性不可跨 2-割分解: 两侧同时连 x-y 会成圈, 须剔除
            if p1[3] == p1[4] and p2[3] == p2[4]:
                continue
            if s1[3] == s1[4] and s2[3] == s2[4]:
                continue
            key = (join(p1, p2), join(s1, s2))
            out[key] = out.get(key, 0) + c1 * c2
    return out


def main():
    rep = {"cases": 0, "fail": 0, "rows": [], "max_states": 0}
    # theta(2,2,2): p=0,q=5,mids 1,2,3; beta=path p-1-q, gamma=其余两路
    beta = [(0, 1), (1, 5)]
    gamma = [(0, 2), (2, 5), (0, 3), (3, 5)]
    for tm in itertools.permutations([0, 1, 2, 3, 5], 3):
        Nb = N_table(beta, tm, (0, 5), 6)
        Ng = N_table(gamma, tm, (0, 5), 6)
        Nc = conv(Nb, Ng, (0, 5))
        t_form = tau_from_N(Nc)
        t_direct = tau_direct(beta + gamma, tm)
        rep["cases"] += 1
        rep["max_states"] = max(rep["max_states"], len(Nc))
        if t_form != t_direct:
            rep["fail"] += 1
            rep["rows"].append({"tm": list(tm), "form": t_form, "direct": t_direct})
    d = os.path.join(HERE, "..", "..", "decycling_results", "finiten")
    with open(os.path.join(d, "r2454_twosum.json"), "w", encoding="utf-8") as f:
        json.dump(rep, f, ensure_ascii=False, indent=1)
    print(json.dumps({k: rep[k] for k in ["cases", "fail", "max_states"]}, ensure_ascii=False))
    print(json.dumps(rep["rows"][:4], ensure_ascii=False)[:600])


if __name__ == "__main__":
    main()
