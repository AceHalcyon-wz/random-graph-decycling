# -*- coding: utf-8 -*-
"""R1292e: 例外族证书的因式分解实验 (K_{4,2} 完成, K_{4,3} 形态记录).

K_{4,2}+e0 的证书 (本轮完成):
  Delta = w_{02} * w_{13} * F * G,  其中
    F = w_{04}w_{25}(1+w_{04})(1+w_{25}) + w_{05}w_{24}(1+w_{05})(1+w_{24})
        - 2*w_{04}w_{05}w_{24}w_{25}   (K4 对边型 AM-GM 因子, R1212-B 同型, > 0)
    G = 同型 (对 A-点对 {2,3})
  => Delta > 0 (所有正权重).  这是第一个"例外结构"的完整显式证书.

K_{4,3}+e0: Delta = w_{02} * w_{13} * H, H 不可约 (sympy), 数千项含负项;
  其正性证书为下一弧任务.

用法: python research/r1292e_cert_factor.py   落盘 finiten/r1292e_cert_factor.json
"""
import itertools
import json
import sys
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from decycling.paths import out  # noqa: E402

import sympy as sp


def forests_g(n, edges):
    m = len(edges)
    out = []
    for sz in range(0, n):
        for comb in itertools.combinations(range(m), sz):
            par = list(range(n))

            def find(x):
                while par[x] != x:
                    x = par[x]
                return x

            ok = True
            for i in comb:
                u, v = edges[i]
                ru, rv = find(u), find(v)
                if ru == rv:
                    ok = False
                    break
                par[ru] = rv
            if ok:
                out.append(comb)
    return out


def delta_and_factor(n, EB, e2, f2, tag):
    """EB: bipartite spokes; e2=(0,2) style edge, f2= ab edge. Returns dict."""
    E = EB + [e2, f2]
    m = len(E)
    t0 = time.time()
    fl = forests_g(n, E)
    w = sp.symbols('w0:%d' % m, positive=True)
    Z = {(x, y): sp.Integer(0) for x in (0, 1) for y in (0, 1)}
    ie = E.index(e2)
    if_ = E.index(f2)
    for comb in fl:
        ww = sp.Integer(1)
        for i in comb:
            ww *= w[i]
        Z[(1 if ie in comb else 0, 1 if if_ in comb else 0)] += ww
    Delta = sp.expand(Z[(1, 0)] * Z[(0, 1)] - Z[(0, 0)] * Z[(1, 1)])
    terms = len(sp.Poly(Delta, *w).terms())
    fact = sp.factor(Delta)
    nfac = sp.factor_list(Delta)
    return {"tag": tag, "m": m, "forests": len(fl), "terms": terms,
            "expand_check": bool(sp.expand(fact - Delta) == 0),
            "factor_list_len": len(nfac[1]),
            "factor_list": [(str(f)[:300], len(str(f)), int(mul))
                            for f, mul in nfac[1]],
            "elapsed_s": round(time.time() - t0, 1)}


def main():
    # K_{4,2}:  A={0..3}, B={4,5}
    n1 = 6
    EB1 = [(i, j) for i in range(4) for j in (4, 5)]
    r1 = delta_and_factor(n1, EB1, (0, 2), (1, 3), "K_{4,2}+e0")
    print("K42:", r1["terms"], "terms, factor_list_len:", r1["factor_list_len"], flush=True)
    for fs, fl_, mul in r1["factor_list"]:
        print("   factor x%d (len %d): %s" % (mul, fl_, fs[:200]), flush=True)

    # K_{4,3}: A={0..3}, B={4,5,6}
    n2 = 7
    EB2 = [(i, j) for i in range(4) for j in (4, 5, 6)]
    r2 = delta_and_factor(n2, EB2, (0, 2), (1, 3), "K_{4,3}+e0")
    print("K43:", r2["terms"], "terms, factor_list_len:", r2["factor_list_len"], flush=True)
    for fs, fl_, mul in r2["factor_list"]:
        print("   factor x%d (len %d): %s" % (mul, fl_, fs[:200]), flush=True)

    data = {"K42": r1, "K43": r2}
    p = out("finiten", "r1292e_cert_factor.json")
    with open(p, "w", encoding="utf-8") as fh:
        json.dump(data, fh, ensure_ascii=False, indent=1)
    print("saved:", p, flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
