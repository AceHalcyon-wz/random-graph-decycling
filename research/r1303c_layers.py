# -*- coding: utf-8 -*-
"""R1303c: layer sequences A1/A0/E1/E0 and the degree-<=|T| collapse.

Definitions (T subset of V(N), star weights x):
  For each forest F of N and each LEGAL transversal S (<=1 T-vertex per F-component):
    contributions to layer sequences by i=|S|, eps=[e in F], and conn = [ta~tb(F+S)]:
      A1_i : eps=1, NOT conn (disc)
      A0_i : eps=0, NOT conn
      E1_i : eps=1 (any conn)
      E0_i : eps=0 (any conn)
    (weights w(F)*prod x0(S))
  B0_i = E0_i - A0_i (eps=0, conn), B1_i = E1_i - A1_i (eps=1, conn).

IDENTITY A (this arc, two lines):  X'(t) = A1(t)*E0(t) - A0(t)*E1(t)
  because A1*(E0-A0) - A0*(E1-A1) = A1*E0 - A0*E1  (the A1*A0 terms cancel
  in the convolution because convolution commutes) -- check coefficientwise.

Checks across bases:
  (1) coefficientwise: C_m = sum_{i+j=m}(A1_i*B0_j - A0_i*B1_j)
                        == sum_{i+j=m}(A1_i*E0_j - A0_i*E1_j)   [identity A]
  (2) degree collapse: is C_m == 0 for all m > deg_max (observed 4 for
      T={u,v,a,b})?  Report per-config max nonzero m.
  (3) record layer sequences for the tightest configs.

Landed: finiten/r1303c_layers.json
"""
import json
import random
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from decycling.paths import out  # noqa: E402


def _find(par, x):
    while par[x] != x:
        x = par[x]
    return x


def layers(nv, edges, ei, ta, tb, T, x0):
    m = len(edges)
    kT = len(T)
    A1 = [0] * 6
    A0 = [0] * 6
    E1 = [0] * 6
    E0 = [0] * 6
    B1 = [0] * 6
    B0 = [0] * 6
    for mask in range(1 << m):
        par = list(range(nv))
        ok = True
        w = 1
        for i in range(m):
            if mask >> i & 1:
                u, v, ww = edges[i]
                ru, rv = _find(par, u), _find(par, v)
                if ru == rv:
                    ok = False
                    break
                par[ru] = rv
                w *= ww
        if not ok:
            continue
        eps = (mask >> ei) & 1
        p = (_find(par, ta) == _find(par, tb))
        troot = [_find(par, t) for t in T]
        rt_a = _find(par, ta)
        rt_b = _find(par, tb)
        for Smask in range(1 << kT):
            roots = [troot[k] for k in range(kT) if Smask >> k & 1]
            if len(set(roots)) != len(roots):
                continue
            ws = 1
            for k in range(kT):
                if Smask >> k & 1:
                    ws *= x0[k]
            i = bin(Smask).count("1")
            if p:
                conn2 = True
            else:
                a_hit = any((Smask >> k & 1) and (troot[k] == rt_a) for k in range(kT))
                b_hit = any((Smask >> k & 1) and (troot[k] == rt_b) for k in range(kT))
                conn2 = a_hit and b_hit
            if eps == 1:
                E1[i] += w * ws
                if conn2:
                    B1[i] += w * ws
                else:
                    A1[i] += w * ws
            else:
                E0[i] += w * ws
                if conn2:
                    B0[i] += w * ws
                else:
                    A0[i] += w * ws
    return A1, A0, E1, E0, B1, B0


def conv(C, D, m):
    return sum(C[i] * D[m - i] for i in range(max(0, m - 5), min(5, m) + 1)
               if 0 <= m - i <= 5)


def probe(nv, edges, ei, ta, tb, T, x0, stats, tag="", record=None):
    A1, A0, E1, E0, B1, B0 = layers(nv, edges, ei, ta, tb, T, x0)
    # C_m two ways
    Cm_a = {}
    Cm_b = {}
    for m in range(0, 12):
        Cm_a[m] = sum(A1[i] * B0[m - i] - A0[i] * B1[m - i]
                      for i in range(0, m + 1) if i <= 5 and 0 <= m - i <= 5)
        Cm_b[m] = sum(A1[i] * E0[m - i] - A0[i] * E1[m - i]
                      for i in range(0, m + 1) if i <= 5 and 0 <= m - i <= 5)
    stats["n"] += 1
    okA = all(Cm_a[m] == Cm_b[m] for m in range(0, 12))
    if not okA:
        stats["identityA_fail"] += 1
        print("IDENT-A FAIL", tag, Cm_a, Cm_b, flush=True)
    # max nonzero m (up to 10)
    maxm = max([m for m in range(0, 11) if Cm_b[m] != 0] + [0])
    stats["deg_hist"][str(maxm)] = stats["deg_hist"].get(str(maxm), 0) + 1
    if x0 and any(x != 0 for x in x0):
        stats["deg_pos"] += 1 if maxm > 0 else 0
        # sign statistics on all high coefficients (m>=1) for four-point T:
        if len(T) == 4:
            for m in range(1, 5):
                if Cm_b[m] > 0:
                    stats["posC_%d" % m] = stats["posC_%d" % m] + 1
                if Cm_b[m] < 0:
                    stats["negC_%d" % m] = stats["negC_%d" % m] + 1
    if record is not None:
        record.append({"tag": tag, "nv": nv, "edges": edges, "ei": ei,
                       "ta": ta, "tb": tb, "T": list(T), "x0": list(x0),
                       "A1": A1, "A0": A0, "E1": E1, "E0": E0,
                       "B1": B1, "B0": B0, "Cm": Cm_b})
    return Cm_b


def main():
    rng = random.Random(13035)
    stats = {"n": 0, "identityA_fail": 0, "deg_hist": {}, "deg_pos": 0,
             "posC_1": 0, "posC_2": 0, "posC_3": 0, "posC_4": 0,
             "negC_1": 0, "negC_2": 0, "negC_3": 0, "negC_4": 0}
    record = []
    # K_{4,2}/K_{4,3} bases
    for m in (2, 3):
        EN = [(0, 2)]
        for h in range(m):
            for i in range(4):
                EN.append((i, 4 + h))
        for wt in range(3):
            wts = [1] * len(EN) if wt == 0 else [rng.choice([1, 2, 3, 5, 8]) for _ in EN]
            E = [(u, v, w) for (u, v), w in zip(EN, wts)]
            for _ in range(6):
                x0 = [rng.choice([1, 2, 3, 5]) for _ in range(4)]
                probe(4 + m, E, 0, 1, 3, (0, 1, 2, 3), x0, stats, tag="K4m",
                      record=record if len(record) < 8 else None)
    print("K4m done:", stats["n"], flush=True)
    # general 4-subsets on K_{4,2} to see degree behaviour
    EN = [(0, 2)]
    for h in range(2):
        for i in range(4):
            EN.append((i, 4 + h))
    E = [(u, v, rng.choice([1, 2, 3])) for (u, v) in EN]
    for _ in range(20):
        T = tuple(sorted(rng.sample(range(6), 4)))
        x0 = [rng.choice([1, 2, 3]) for _ in range(4)]
        probe(6, E, 0, 1, 3, T, x0, stats, tag="K42-Tgen")
    # random nets
    for rep in range(200):
        nv = rng.choice([5, 6, 6, 7])
        maxe = min(nv * (nv - 1) // 2, 9)
        ne = rng.randint(nv - 1, maxe)
        allp = [(u, v) for u in range(nv) for v in range(u + 1, nv)]
        rng.shuffle(allp)
        edges = allp[:ne]
        par = list(range(nv))

        def f(x):
            while par[x] != x:
                x = par[x]
            return x
        for (u, v) in edges:
            par[f(u)] = f(v)
        if len({f(i) for i in range(nv)}) != 1:
            continue
        E = [(u, v, rng.choice([1, 2, 3])) for (u, v) in edges]
        ei = rng.randrange(ne)
        ta, tb = rng.sample(range(nv), 2)
        u, v = edges[ei]
        T = tuple(sorted({u, v, ta, tb}))
        if len(T) < 4:
            continue
        x0 = [rng.choice([1, 2, 3]) for _ in range(4)]
        probe(nv, E, ei, ta, tb, T, x0, stats, tag="rnd")
    print("all done:", stats["n"], flush=True)
    print(json.dumps(stats, ensure_ascii=False), flush=True)
    fn = out("finiten", "r1303c_layers.json")
    with open(fn, "w", encoding="utf-8") as fh:
        json.dump({"stats": stats, "records": record[:6]}, fh,
                  ensure_ascii=False, indent=1)
    print("saved:", fn, flush=True)


if __name__ == "__main__":
    main()
