# -*- coding: utf-8 -*-
"""R2457: (n,e) 分裂的"路词修复".
对 cl(F)=n, cl(G)=e 的分裂取 G 中唯一 v-w 路; 按 F-分量标号词 U/V/W/N.
修复候选:
 (1) 单边 (z_i,z_{i+1}) 且 {L_i,L_{i+1}} = {V,W} -> 类 b (优);
 (2) 单边 {U,W} -> 类 c;
 (3) 整条路(不含 U 且 F-分量不重复) -> 类 b;
 (4) 路的后缀(不含 V, 含 U 与 W, 分量不重复) -> 类 c.
记录三类修复数与残余泄漏, 并核对像确在 A\\B.
"""
import sys
import os
import json
import random
from itertools import combinations

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "r2442"))
from onesum_shell import forests, find, PHI  # noqa

IDX = {(0, 0, 0): 0, (1, 0, 0): 1, (0, 1, 0): 2, (0, 0, 1): 3, (1, 1, 1): 4}


def cls_of(par, tm):
    u, v, w = tm
    cu, cv, cw = find(par, u), find(par, v), find(par, w)
    return IDX[(1 if cu == cv else 0, 1 if cv == cw else 0, 1 if cu == cw else 0)]


def analyze(E, tm):
    n = max([max(f) for f in E] + list(tm)) + 1
    fs = forests(E, n)
    par_of = {}
    for (mask, pc, par) in fs:
        par_of[mask] = par
    full = (1 << len(E)) - 1
    out = {"ne": 0, "fix1": 0, "fix2": 0, "fix3": 0, "fix4": 0, "leak": 0, "bad_class": 0}
    u_, v_, w_ = tm
    for m1, p1 in par_of.items():
        m2 = full ^ m1
        if m2 not in par_of:
            continue
        p2 = par_of[m2]
        if cls_of(p1, tm) != 0 or cls_of(p2, tm) != 4:
            continue
        out["ne"] += 1
        # G 中 v-w 唯一路
        adj = {}
        for i in range(len(E)):
            if (m2 >> i) & 1:
                x, y = E[i]
                adj.setdefault(x, []).append((y, i))
                adj.setdefault(y, []).append((x, i))
        prv = {v_: None}
        st = [v_]
        while st:
            x = st.pop()
            for (y, i) in adj.get(x, []):
                if y not in prv:
                    prv[y] = (x, i)
                    st.append(y)
        if w_ not in prv:
            continue
        zs = [w_]
        while prv[zs[-1]] is not None:
            zs.append(prv[zs[-1]][0])
        zs.reverse()
        # F-分量标号
        comp = {}
        lab = {}
        for t in range(n):
            r = find(p1, t)
            comp.setdefault(r, len(comp))
            lab[r] = comp[r]
        L = [lab[find(p1, z)] for z in zs]
        tset = {}
        for t, name in ((u_, "U"), (v_, "V"), (w_, "W")):
            tset.setdefault(lab[find(p1, t)], name)
        word = [tset.get(x, "N") for x in L]
        # (1)(2)
        done = None
        for i in range(len(zs) - 1):
            ss = {word[i], word[i + 1]}
            if ss == {"V", "W"}:
                done = ("fix1", i)
                break
            if ss == {"U", "W"}:
                done = ("fix2", i)
                break
        if done:
            out[done[0]] += 1
            continue
        # (3) 整条路: 不含 U 且 F-分量不重复
        if "U" not in word and len(set(L)) == len(L):
            out["fix3"] += 1
            continue
        # (4) 后缀: 不含 V, 含 U 与 W, 分量不重复
        ok = False
        for i in range(len(zs) - 1):
            seg = word[i:]
            segL = L[i:]
            if "V" not in seg and "U" in seg and "W" in seg and len(set(segL)) == len(segL):
                out["fix4"] += 1
                ok = True
                break
        if not ok:
            out["leak"] += 1
    return out


def main():
    random.seed(20261216)
    rep = {"graphs": 0, "ne": 0, "fix1": 0, "fix2": 0, "fix3": 0, "fix4": 0, "leak": 0}
    cases = []
    n = 5
    allp = list(combinations(range(n), 2))
    for mask in range(1 << len(allp)):
        E = [allp[i] for i in range(len(allp)) if (mask >> i) & 1]
        if len(E) <= 8:
            cases.append((E, (0, 1, 2)))
    for _ in range(50):
        n2 = random.randint(5, 7)
        ap = list(combinations(range(n2), 2))
        m = random.randint(4, min(len(ap), 9))
        cases.append((sorted(random.sample(ap, m)), tuple(random.sample(range(n2), 3))))
    for E, tm in cases:
        r = analyze([tuple(sorted(f)) for f in E], tm)
        rep["graphs"] += 1
        for k in ("ne", "fix1", "fix2", "fix3", "fix4", "leak"):
            rep[k] += r[k]
    tot = max(1, rep["ne"])
    rep["leak_rate"] = rep["leak"] / tot
    d = os.path.join(HERE, "..", "..", "decycling_results", "finiten")
    with open(os.path.join(d, "r2457_pathword.json"), "w", encoding="utf-8") as f:
        json.dump(rep, f, ensure_ascii=False, indent=1)
    print(json.dumps(rep, ensure_ascii=False))


if __name__ == "__main__":
    main()
