# -*- coding: utf-8 -*-
"""R1295: star-sign law scan.

Law candidate (R1295-A): for any (multi)graph N, distinguished edge e, terminals
(a,b), any vertex subset T and any positive weights x_v, adding a new vertex z
joined to every v in T gives

    sign X(N + z-star_T, e; a,b) == sign X(N, e; a,b)      (when X(N) != 0).

Special cases already PROVED:
  |T|=1         : pendant edge, X multiplies by (1+x)^2  (R1291-type / measured).
  T={a,b}       : R1294-A  (factor (1+x+y)^2).
  T={u,v}       : R1294-B  (factor (1+x+y)^2).
Special case CONJECTURED (R1294-D): T={u,v,a,b}.
If the law holds, R1294-D follows; this scan hunts counterexamples on many
graphs: K_{4,2}+e0 (several weight sets), random n=6/7, trees, stars, theta
graphs, with extreme weights included.

Landed: finiten/r1295_star_sign.json
"""
import itertools
import json
import random
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from decycling.paths import out  # noqa: E402


def X_int(nv, edges, e_idx, a, b):
    m = len(edges)
    A1 = B0 = A0 = B1 = 0
    for mask in range(1 << m):
        par = list(range(nv))

        def find(x):
            while par[x] != x:
                x = par[x]
            return x

        ok = True
        for i in range(m):
            if mask >> i & 1:
                pu, pv, _w = edges[i]
                ru, rv = find(pu), find(pv)
                if ru == rv:
                    ok = False
                    break
                par[ru] = rv
        if not ok:
            continue
        w = 1
        for i in range(m):
            if mask >> i & 1:
                w *= edges[i][2]
        eps = (mask >> e_idx) & 1
        conn = (find(a) == find(b))
        if eps:
            if conn: B1 += w
            else: A1 += w
        else:
            if conn: B0 += w
            else: A0 += w
    return A1 * B0 - A0 * B1


def scan(nv, edges, e_idx, a, b, wts, label, max_T_bits=None, random_T=None, rng=None):
    X0 = X_int(nv, edges, e_idx, a, b)
    Ts = []
    allT = list(itertools.chain.from_iterable(
        itertools.combinations(range(nv), k) for k in range(1, nv + 1)))
    if random_T is None:
        Ts = allT
    else:
        Ts = [T for T in allT if len(T) <= 3] + (rng.sample([T for T in allT if len(T) >= 4],
                                                            min(random_T, len([T for T in allT if len(T) >= 4]))))
    fails = []
    for T in Ts:
        if max_T_bits is not None and len(T) > max_T_bits:
            continue
        z = nv
        e2 = list(edges) + [(z, t, wts[i % len(wts)]) for i, t in enumerate(T)]
        X2 = X_int(nv + 1, e2, e_idx, a, b)
        if X0 != 0 and X2 != 0 and (X2 > 0) != (X0 > 0):
            fails.append(list(T))
    return {"label": label, "X0": X0, "n_T": len(Ts), "fails": fails}


def main():
    rng = random.Random(12950)
    out_rows = []
    total = fails = 0

    # 1) K_{4,2}+e0, several weight sets
    for wset, wts in enumerate(([1, 1, 1, 1], [2, 1, 3, 2], [7, 1, 1, 1], [1, 5, 2, 3])):
        EN = [(0, 2, 2), (0, 4, 3), (1, 4, 1), (2, 4, 4), (3, 4, 2),
              (0, 5, 2), (1, 5, 3), (2, 5, 1), (3, 5, 4)]
        if wset == 0:
            EN = [(u, v, 1) for u, v, _ in EN]
        r = scan(6, EN, 0, 1, 3, wts, "K42e0_ws%d" % wset)
        out_rows.append(r)
        total += r["n_T"]; fails += len(r["fails"])

    # 2) randoms n=6 (all T)
    for rep in range(5):
        nv = 6
        edges = [(0, 2, rng.randint(1, 4))]
        es = {(0, 2)}
        while len(edges) < rng.randint(8, 10):
            u = rng.randrange(nv); v = rng.randrange(nv)
            if u == v: continue
            key = (min(u, v), max(u, v))
            if key in es: continue
            es.add(key)
            edges.append((u, v, rng.choice([1, 2, 3, 5, 1000])))
        r = scan(nv, edges, 0, 1, 3, [rng.choice([1, 2, 3, 999983]) for _ in range(4)],
                 "rnd6_%d" % rep)
        out_rows.append(r)
        total += r["n_T"]; fails += len(r["fails"])

    # 3) randoms n=7 (T sampling: all |T|<=3 + 24 random larger)
    for rep in range(3):
        nv = 7
        edges = [(0, 2, rng.randint(1, 3))]
        es = {(0, 2)}
        while len(edges) < 9:
            u = rng.randrange(nv); v = rng.randrange(nv)
            if u == v: continue
            key = (min(u, v), max(u, v))
            if key in es: continue
            es.add(key)
            edges.append((u, v, rng.choice([1, 2, 4, 7])))
        r = scan(nv, edges, 0, 1, 3, [1, 2, 1, 3], "rnd7_%d" % rep, random_T=24, rng=rng)
        out_rows.append(r)
        total += r["n_T"]; fails += len(r["fails"])

    # 4) structured: tree, star, theta(2,2,2) on 5 vertices + terminal/e adj
    tests = []
    tests.append(("path5", 5, [(0, 1, 2), (1, 2, 3), (2, 3, 1), (3, 4, 2)], 0, 2, 4))
    tests.append(("star4", 5, [(0, 1, 2), (0, 2, 3), (0, 3, 1), (0, 4, 2)], 1, 2, 3))
    tests.append(("theta222", 5, [(0, 1, 1), (1, 2, 1), (2, 0, 1), (0, 3, 1), (3, 4, 1), (4, 1, 1),
                                  (0, 4, 1), (2, 3, 1)], 0, 1, 2))
    for name, nv, edges, ei, a, b in tests:
        r = scan(nv, edges, ei, a, b, [1, 2, 3, 1], name)
        out_rows.append(r)
        total += r["n_T"]; fails += len(r["fails"])

    print("star-sign scan: total T-tests = %d ; sign-failures = %d" % (total, fails), flush=True)
    for r in out_rows:
        if r["fails"]:
            print("  FAIL:", r["label"], r["fails"], flush=True)
    fn = out("finiten", "r1295_star_sign.json")
    with open(fn, "w", encoding="utf-8") as fh:
        json.dump({"total": total, "fails": fails, "rows": out_rows}, fh, ensure_ascii=False, indent=1)
    print("saved:", fn, flush=True)


if __name__ == "__main__":
    main()
