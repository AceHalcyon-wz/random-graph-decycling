# -*- coding: utf-8 -*-
"""R1515-C：桶分解恒等式与经验不等式 (A) Δ≥0、(B) Δ≤c_PS 的判决（高效版）。

做法：每图枚举合法 2-染色一次（缓存 find 表），再对全部有序三元组求桶。
域：n=3,4,5 全简单图 + 全有序三元组；n=6 随机图抽样。
"""
from __future__ import annotations

import itertools
import json
import random
from pathlib import Path

ROOT = Path(r"D:\Users\15272\Desktop\AI4MATH")


class DSU:
    __slots__ = ("p",)

    def __init__(self, n):
        self.p = list(range(n))

    def find(self, x):
        p = self.p
        while p[x] != x:
            p[x] = p[p[x]]
            x = p[x]
        return x

    def union(self, x, y):
        rx, ry = self.find(x), self.find(y)
        if rx == ry:
            return False
        self.p[ry] = rx
        return True


def valid_colorings(n, E):
    m = len(E)
    out = []
    for mask in range(1 << m):
        dA, dB = DSU(n), DSU(n)
        ok = True
        for i, (u, w) in enumerate(E):
            if (mask >> i) & 1:
                if not dA.union(u, w):
                    ok = False
                    break
            else:
                if not dB.union(u, w):
                    ok = False
                    break
        if not ok:
            continue
        out.append((tuple(dA.find(x) for x in range(n)), tuple(dB.find(x) for x in range(n))))
    return out


def ttype(f, g, a, b):
    x = f[g] == f[a]
    y = f[g] == f[b]
    z = f[a] == f[b]
    if x and y:
        return 2
    if x:
        return 1
    if y:
        return 3
    if z:
        return 4
    return 0


ETA = {(0, 2): 1, (1, 3): -1, (4, 0): -1, (4, 1): -1, (4, 3): -1, (4, 4): -1}


def buckets_all(valid, triples):
    res = {}
    for (g, a, b) in triples:
        C = [[0] * 5 for _ in range(5)]
        for fA, fB in valid:
            C[ttype(fA, g, a, b)][ttype(fB, g, a, b)] += 1
        cSI, cT1T2 = C[0][2], C[1][3]
        cPS, cPT1, cPT2, cPP = C[4][0], C[4][1], C[4][3], C[4][4]
        cSS, cSP = C[0][0], C[0][4]
        delta = cSI - cT1T2 - cPT1 - cPT2
        S = delta - cPS - cPP
        res[(g, a, b)] = dict(S=S, delta=delta, cPS=cPS, cPP=cPP, cSS=cSS, cSP=cSP,
                              cSI=cSI, cT1T2=cT1T2, cPT1=cPT1, cPT2=cPT2)
    return res


def all_simple_graphs(n):
    pairs = list(itertools.combinations(range(n), 2))
    for mask in range(1 << len(pairs)):
        yield [pairs[i] for i in range(len(pairs)) if (mask >> i) & 1]


def main():
    rng = random.Random(99)
    out = {"count": 0, "graphs": 0, "A_viol": [], "B_viol": [], "CS_viol": [],
           "by_kind": {}, "identity_bad": []}
    cases = []
    for n in (3, 4, 5):
        for E in all_simple_graphs(n):
            cases.append((n, E))
    for m in range(0, 11):
        for _ in range(12):
            pairs = list(itertools.combinations(range(6), 2))
            E = rng.sample(pairs, m)
            cases.append((6, E))
    for n, E in cases:
        Est = set((min(u, w), max(u, w)) for (u, w) in E)
        valid = valid_colorings(n, E)
        triples = list(itertools.permutations(range(n), 3))
        res = buckets_all(valid, triples)
        out["graphs"] += 1
        for t, d in res.items():
            g, a, b = t
            out["count"] += 1
            kind = []
            if (min(g, a), max(g, a)) in Est:
                kind.append("ga")
            if (min(g, b), max(g, b)) in Est:
                kind.append("gb")
            if (min(a, b), max(a, b)) in Est:
                kind.append("ab")
            key = "+".join(kind) if kind else "none"
            bk = out["by_kind"].setdefault(key, {"n": 0, "A_viol": 0, "B_viol": 0,
                                                 "CS_viol": 0, "max_delta": None,
                                                 "max_S_plus_cPP": None, "max_delta_minus_cPS": None})
            bk["n"] += 1
            if d["delta"] < 0:
                bk["A_viol"] += 1
                out["A_viol"].append({"n": n, "E": E, "t": t, **d})
            if d["delta"] > d["cPS"]:
                bk["B_viol"] += 1
                out["B_viol"].append({"n": n, "E": E, "t": t, **d})
            if d["S"] > 0:
                bk["CS_viol"] += 1
                out["CS_viol"].append({"n": n, "E": E, "t": t, **d})
            md = d["delta"]
            ms = d["S"] + d["cPP"]
            mq = d["delta"] - d["cPS"]
            bk["max_delta"] = md if bk["max_delta"] is None else max(bk["max_delta"], md)
            bk["max_S_plus_cPP"] = ms if bk["max_S_plus_cPP"] is None else max(bk["max_S_plus_cPP"], ms)
            bk["max_delta_minus_cPS"] = mq if bk["max_delta_minus_cPS"] is None else max(bk["max_delta_minus_cPS"], mq)
            if kind and set(kind) <= {"ga", "gb"} and "ab" not in kind:
                if not (d["S"] == 0 and d["cPS"] == 0 and d["cPP"] == 0 and d["delta"] == 0):
                    out["identity_bad"].append({"which": "ga/gb", "n": n, "E": E, "t": t, **d})
            if kind == ["ab"]:
                Ec = [(u, w) for (u, w) in E if not (min(u, w) == min(a, b) and max(u, w) == max(a, b))]
                vc = valid_colorings(n, Ec)
                res2 = buckets_all(vc, [(g, a, b)])[(g, a, b)]
                pred = -res2["cSS"] - 2 * res2["cSP"]
                if d["S"] != pred or d["delta"] != 0 or d["cPS"] != res2["cSS"] or d["cPP"] != 2 * res2["cSP"]:
                    out["identity_bad"].append({"which": "ab-bucket", "n": n, "E": E, "t": t, **d,
                                                "pred_S": pred, "res2": res2})
    (ROOT / "research" / "r1515c_csprime.json").write_text(json.dumps(out, indent=1, ensure_ascii=False), encoding="utf-8")
    print("graphs", out["graphs"], "verdicts", out["count"])
    print("A_viol", len(out["A_viol"]), "B_viol", len(out["B_viol"]), "CS_viol", len(out["CS_viol"]),
          "identity_bad", len(out["identity_bad"]))
    for k, v in sorted(out["by_kind"].items()):
        print(k, v)
    if out["A_viol"]:
        print("A example:", out["A_viol"][:2])
    if out["B_viol"]:
        print("B example:", out["B_viol"][:2])


if __name__ == "__main__":
    main()