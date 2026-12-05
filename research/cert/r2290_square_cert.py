"""R2290b: exact multivariate 'square + positive remainder' certificate gate.

For a graph G and two DISJOINT edges e=(u,v), f=(a,b), put H = G-{e,f} and
classify every forest F of H by the connectivity pattern of the four terminals:

  XY   : u~v and a~b
  Xo   : u~v and a!/~b
  Yo   : u!/~v and a~b
  D1   : u!/~v, a!/~b,  u~a and v~b      (crossing pairing 1)
  D2   : u!/~v, a!/~b,  u~b and v~a      (crossing pairing 2)
  BAD  : u!/~v, a!/~b,  no crossing pairing

With Z_P the multivariate forest generating polynomial of class P (integer
coefficients), the ghost-edge / Rayleigh difference of the arboreal gas is

  N = Z_{u!/~v} Z_{a!/~b} - Z_H Z_BAD
    = (Z_D1 - Z_D2)^2 + R,
  R = Z_Xo Z_Yo + Z_D (Z_Xo + Z_Yo + Z_BAD) + 4 Z_D1 Z_D2 - Z_XY Z_BAD.

(R1191-A / R1192-A / R1193-A of the project, here lifted to MULTIVARIATE
general edge weights and exact integer coefficients.)

If R has no negative coefficient then N is a Wagner sum-of-squares
certificate (one genuine square plus a monomialwise-nonnegative remainder),
hence Kahn's pairwise negative correlation holds for that edge pair at ALL
positive weights.  This script tests that statement exactly on a gate.

Output: research/cert/r2290_square_cert.json
"""
import json
import os
from itertools import combinations

HERE = os.path.dirname(os.path.abspath(__file__))

CLASSES = ("XY", "Xo", "Yo", "D1", "D2", "BAD")


def class_gfs(edges, nv, terminals, masks=None):
    """edges: list of (u,v), no self loops; terminals (u,v,a,b) distinct."""
    m = len(edges)
    u, v, a, b = terminals
    if masks is None:
        masks = []
        parent = list(range(nv))
        for mask in range(1 << m):
            ok = True
            for j in range(nv):
                parent[j] = j
            for i, (x, y) in enumerate(edges):
                if not (mask >> i) & 1:
                    continue
                if x == y:
                    ok = False
                    break
                p, q = x, y
                while parent[p] != p:
                    p = parent[p]
                while parent[q] != q:
                    q = parent[q]
                if p == q:
                    ok = False
                    break
                parent[p] = q
            if ok:
                masks.append(mask)
    gf = {c: {} for c in CLASSES}
    for mask in masks:
        parent = list(range(nv))
        for i, (x, y) in enumerate(edges):
            if (mask >> i) & 1:
                p, q = x, y
                while parent[p] != p:
                    p = parent[p]
                while parent[q] != q:
                    q = parent[q]
                if p != q:
                    parent[p] = q

        def root(x):
            while parent[x] != x:
                x = parent[x]
            return x

        X = root(u) == root(v)
        Y = root(a) == root(b)
        if X and Y:
            cls = "XY"
        elif X:
            cls = "Xo"
        elif Y:
            cls = "Yo"
        else:
            c1 = root(u) == root(a) and root(v) == root(b)
            c2 = root(u) == root(b) and root(v) == root(a)
            if c1 and c2:
                cls = "XY"  # all four connected (can only happen if X,Y true)
            elif c1:
                cls = "D1"
            elif c2:
                cls = "D2"
            else:
                cls = "BAD"
        key = tuple((mask >> i) & 1 for i in range(m))
        gf[cls][key] = gf[cls].get(key, 0) + 1
    return gf


def pmul(p, q, m):
    r = {}
    for ka, ca in p.items():
        for kb, cb in q.items():
            k = tuple(ka[i] + kb[i] for i in range(m))
            r[k] = r.get(k, 0) + ca * cb
    return {k: c for k, c in r.items() if c}


def padd(*ps):
    r = {}
    for p in ps:
        for k, c in p.items():
            r[k] = r.get(k, 0) + c
    return {k: c for k, c in r.items() if c}


def pscale(p, s):
    return {k: c * s for k, c in p.items() if c * s}


def certificate(gf, m):
    Z = padd(*[gf[c] for c in CLASSES])
    ZD = padd(gf["D1"], gf["D2"])
    ZB = gf["BAD"]
    A = padd(gf["Yo"], ZD, ZB)       # Z_{u!/~v}
    B = padd(gf["Xo"], ZD, ZB)       # Z_{a!/~b}
    N = padd(pmul(A, B, m), pscale(pmul(Z, ZB, m), -1))
    X = padd(gf["D1"], pscale(gf["D2"], -1))
    sq = pmul(X, X, m)
    R = padd(N, pscale(sq, -1))
    # independent closed form of R (R1193-A)
    R2 = padd(pmul(gf["Xo"], gf["Yo"], m),
              pmul(ZD, padd(gf["Xo"], gf["Yo"], ZB), m),
              pscale(pmul(gf["D1"], gf["D2"], m), 4),
              pscale(pmul(gf["XY"], ZB, m), -1))
    return {"N": N, "R": R, "R2": R2, "sq": sq, "Z": Z, "X": X}


def stats(p):
    vals = list(p.values())
    negs = [(k, c) for k, c in p.items() if c < 0]
    return {"terms": len(vals), "min": min(vals) if vals else 0,
            "nneg": len(negs), "neg_sample": [[list(k), c] for k, c in negs[:3]]}


def simple_graphs(n):
    all_e = list(combinations(range(n), 2))
    for mask in range(1 << len(all_e)):
        yield [all_e[i] for i in range(len(all_e)) if (mask >> i) & 1]


def named():
    K = lambda n: list(combinations(range(n), 2))
    d = {}
    d["K4"] = K(4)
    d["K5"] = K(5)
    d["K6"] = K(6)
    d["K33"] = [(i, 3 + j) for i in range(3) for j in range(3)]
    d["W5"] = ([(0, i) for i in range(1, 6)] +
               [(i, i + 1) for i in range(1, 5)] + [(5, 1)])
    d["W6"] = ([(0, i) for i in range(1, 7)] +
               [(i, i + 1) for i in range(1, 6)] + [(6, 1)])
    d["Q3"] = [(0, 1), (1, 3), (3, 2), (2, 0), (4, 5), (5, 7), (7, 6), (6, 4),
               (0, 4), (1, 5), (2, 6), (3, 7)]
    d["prism"] = ([(i, (i + 1) % 3) for i in range(3)] +
                  [(3 + i, 3 + (i + 1) % 3) for i in range(3)] +
                  [(i, 3 + i) for i in range(3)])
    d["octa"] = [(i, j) for i in range(6) for j in range(i + 1, 6)
                 if (i, j) not in {(0, 3), (1, 4), (2, 5)}]
    d["Petersen"] = ([(i, (i + 1) % 5) for i in range(5)] +
                     [(5 + i, 5 + (i + 2) % 5) for i in range(5)] +
                     [(i, 5 + i) for i in range(5)])
    d["K34"] = [(i, 3 + j) for i in range(3) for j in range(4)]
    d["diamond2"] = ([(0, 1), (0, 2), (1, 2), (1, 3), (2, 3),
                      (3, 4), (3, 5), (4, 5)])
    return d


def process(name, edges, nv, max_m=15):
    m = len(edges)
    if m < 4 or m > max_m:
        return None
    out = {"name": name, "n": nv, "m": m, "pairs": 0,
           "R_negative_pairs": 0, "R2_negative_pairs": 0,
           "N_negative_pairs": 0, "identity_ok": 0, "identity_fail": 0,
           "bad": []}
    for e, f in combinations(range(m), 2):
        u, v = edges[e]
        a, b = edges[f]
        if len({u, v, a, b}) != 4:
            continue
        H = [edges[i] for i in range(m) if i not in (e, f)]
        gf = class_gfs(H, nv, (u, v, a, b))
        cert = certificate(gf, m - 2)
        N, R, R2 = cert["N"], cert["R"], cert["R2"]
        # R and R2 must agree as polynomials
        same = (R == R2)
        out["identity_ok" if same else "identity_fail"] += 1
        out["pairs"] += 1
        nN = sum(1 for c in N.values() if c < 0)
        nR = sum(1 for c in R.values() if c < 0)
        nR2 = sum(1 for c in R2.values() if c < 0)
        out["N_negative_pairs"] += int(nN > 0)
        out["R_negative_pairs"] += int(nR > 0)
        out["R2_negative_pairs"] += int(nR2 > 0)
        if nR > 0 or not same:
            out["bad"].append({"e": e, "f": f, "identity": same,
                               "N": stats(N), "R": stats(R), "R2": stats(R2)})
    return out


def main():
    todo = []
    for n in (4, 5):
        for i, E in enumerate(simple_graphs(n)):
            if len(E) > 10:
                continue
            todo.append((f"G{n}_{i}", [tuple(x) for x in E], n))
    for name, E in named().items():
        todo.append((name, E, max(max(x) for x in [max(e) for e in E]) + 1))
    print("graphs:", len(todo), flush=True)
    res = []
    for i, (name, E, nv) in enumerate(todo):
        r = process(name, E, nv)
        if r:
            res.append(r)
        if i % 200 == 0:
            print("done", i, flush=True)
    summary = {"graphs": len(res),
               "disjoint_pairs": sum(r["pairs"] for r in res),
               "identity_ok": sum(r["identity_ok"] for r in res),
               "identity_fail": sum(r["identity_fail"] for r in res),
               "N_with_negative_monomials": sum(r["N_negative_pairs"] for r in res),
               "R_with_negative_monomials": sum(r["R_negative_pairs"] for r in res),
               "R2_with_negative_monomials": sum(r["R2_negative_pairs"] for r in res),
               "bad_graphs": [{"name": r["name"], "pairs": r["pairs"],
                               "R_neg": r["R_negative_pairs"],
                               "first": r["bad"][:2]} for r in res if r["bad"]][:20]}
    out = os.path.join(HERE, "r2290_square_cert.json")
    with open(out, "w", encoding="utf-8") as fh:
        json.dump({"summary": summary, "detail": res}, fh, ensure_ascii=False, indent=1)
    print(json.dumps(summary, ensure_ascii=False), flush=True)


if __name__ == "__main__":
    main()
