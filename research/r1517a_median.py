# -*- coding: utf-8 -*-
"""R1517a: extremal-layer flip structure at m = 2n-4.

Object: multigraph U, terminals g,a,b. Valid 2-colorings (A,B) both forests.
At m=2n-4 every coloring has c(A)+c(B)=4 (R1516-C).
Flips:
  FWD  (S,I) -> (2,2): move e in B to A, requires endpoints of e in different A-comps.
  BWD  (2,2) -> (S,I): move e in A to B, requires endpoints of e in different B-comps.
Count classes, edges, and test whether the flip bipartite graph is a perfect matching
per class (would give c_SI = c_bad via a bijection).
"""
import random, json, sys

TYPES = ("S", "T1", "T2", "P", "I")


class DSU:
    __slots__ = ("p", "sz")

    def __init__(self, n):
        self.p = list(range(n))
        self.sz = [1] * n

    def find(self, x):
        p = self.p
        while p[x] != x:
            x = p[x]
        return x

    def union(self, x, y):
        p, sz = self.p, self.sz
        rx, ry = self.find(x), self.find(y)
        if rx == ry:
            return False
        if sz[rx] < sz[ry]:
            rx, ry = ry, rx
        p[ry] = rx
        sz[rx] += sz[ry]
        return True


def ttype(n, edges, mask, g, a, b):
    """type of color class given by mask over edge list; returns (type, comps) or None if cyclic."""
    d = DSU(n)
    for i, (u, v) in enumerate(edges):
        if mask >> i & 1:
            if not d.union(u, v):
                return None
    # terminals connectivity
    rg, ra, rb = d.find(g), d.find(a), d.find(b)
    x = rg == ra
    y = rg == rb
    z = ra == rb
    if x and y:
        t = "I"
    elif x:
        t = "T1"
    elif y:
        t = "T2"
    elif z:
        t = "P"
    else:
        t = "S"
    comps = len({d.find(v) for v in range(n)})
    return t, comps


def comp_of(n, edges, mask):
    d = DSU(n)
    for i, (u, v) in enumerate(edges):
        if mask >> i & 1:
            d.union(u, v)
    return d, [d.find(v) for v in range(n)]


def enumerate_colorings(n, edges):
    """return list of maskA over valid colorings (both classes forests)."""
    m = len(edges)
    out = []
    for mask in range(1 << m):
        # A = mask, B = complement
        dA = DSU(n)
        ok = True
        for i, (u, v) in enumerate(edges):
            if mask >> i & 1:
                if not dA.union(u, v):
                    ok = False
                    break
        if not ok:
            continue
        dB = DSU(n)
        for i, (u, v) in enumerate(edges):
            if not (mask >> i & 1):
                if not dB.union(u, v):
                    ok = False
                    break
        if not ok:
            continue
        out.append(mask)
    return out


def kind(mask, n, edges, g, a, b):
    dA = DSU(n)
    for i, (u, v) in enumerate(edges):
        if mask >> i & 1:
            dA.union(u, v)
    dB = DSU(n)
    for i, (u, v) in enumerate(edges):
        if not (mask >> i & 1):
            dB.union(u, v)
    def t(d):
        rg, ra, rb = d.find(g), d.find(a), d.find(b)
        x, y, z = rg == ra, rg == rb, ra == rb
        if x and y:
            return "I"
        if x:
            return "T1"
        if y:
            return "T2"
        if z:
            return "P"
        return "S"
    cA = len({dA.find(v) for v in range(n)})
    cB = len({dB.find(v) for v in range(n)})
    return t(dA), cA, t(dB), cB


def eta(tA, tB):
    if tA == "S" and tB == "I":
        return 1
    if tA == "T1" and tB == "T2":
        return -1
    if tA == "P" and tB != "I":
        return -1
    return 0


def analyze(n, edges, g=0, a=1, b=2, verbose=False):
    valid = enumerate_colorings(n, edges)
    cls = {}
    si = []
    bad = []
    P = {"S": 0, "T1": 1, "T2": 2, "P": 3, "I": 4}
    C = [[0] * 5 for _ in range(5)]
    for mask in valid:
        tA, cA, tB, cB = kind(mask, n, edges, g, a, b)
        C[P[tA]][P[tB]] += 1
        cls[(tA, tB)] = cls.get((tA, tB), 0) + 1
        if eta(tA, tB):
            if tA == "S":
                si.append(mask)
            else:
                bad.append(mask)
    S = 0
    for mask in valid:
        tA, cA, tB, cB = kind(mask, n, edges, g, a, b)
        S += eta(tA, tB)
    # forward edges from SI
    fwd = {}
    for mask in si:
        tA, cA, dB, cB = None, None, None, None
        tAk, cAk, tBk, cBk = kind(mask, n, edges, g, a, b)
        # per-edge forward move
        for i, (u, v) in enumerate(edges):
            if mask >> i & 1:
                continue  # e must be in B
            # check endpoints in different A comps
            dA, roots = comp_of(n, edges, mask)
            if dA.find(u) == dA.find(v):
                continue
            newA = mask | (1 << i)
            newB = mask & ~(1 << i)
            tA2, cA2, tB2, cB2 = kind(newA, n, edges, g, a, b)
            fwd[(tA2, tB2)] = fwd.get((tA2, tB2), 0) + 1
    # backward edges from bad
    bwd = {}
    for mask in bad:
        for i, (u, v) in enumerate(edges):
            if not (mask >> i & 1):
                continue  # e must be in A
            dB, roots = comp_of(n, edges, ~mask & ((1 << len(edges)) - 1))
            if dB.find(u) == dB.find(v):
                continue
            newA = mask & ~(1 << i)
            tA2, cA2, tB2, cB2 = kind(newA, n, edges, g, a, b)
            bwd[(tA2, tB2)] = bwd.get((tA2, tB2), 0) + 1
    return dict(C=C, cls={f"{k[0]},{k[1]}": v for k, v in cls.items()}, S=S,
                nSI=len(si), nbad=len(bad), fwd={f"{k[0]},{k[1]}": v for k, v in fwd.items()},
                bwd={f"{k[0]},{k[1]}": v for k, v in bwd.items()})


def rand_graph(n, m, rng, multichance=0.0):
    edges = []
    for _ in range(m):
        u = rng.randrange(n)
        v = rng.randrange(n - 1)
        if v >= u:
            v += 1
        edges.append((u, v))
    return edges


def main():
    rng = random.Random(20261023)
    res = []
    for n in (6, 7, 8):
        m = 2 * n - 4
        for trial in range(6):
            E = rand_graph(n, m, rng)
            r = analyze(n, E, 0, 1, 2)
            r["n"] = n
            r["m"] = m
            r["E"] = E
            res.append(r)
            print(n, m, "S=", r["S"], "SI", r["nSI"], "bad", r["nbad"], "fwd", r["fwd"], "bwd", r["bwd"], flush=True)
            for k, v in r["cls"].items():
                if eta(*k.split(",")):
                    pass
    tot = dict(SI=sum(r["nSI"] for r in res), bad=sum(r["nbad"] for r in res))
    print("TOTAL", tot)
    # aggregate forward-target counts and backward-target counts
    F = {}
    B = {}
    for r in res:
        for k, v in r["fwd"].items():
            F[k] = F.get(k, 0) + v
        for k, v in r["bwd"].items():
            B[k] = B.get(k, 0) + v
    print("FWD targets", F)
    print("BWD targets", B)
    json.dump(res, open("research/r1517a_median.json", "w"), indent=1)


if __name__ == "__main__":
    main()