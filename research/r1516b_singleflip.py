# -*- coding: utf-8 -*-
"""R1516-B probe: is there an injection bad -> SI via ONE edge-flip A->B ?

Left = bad colorings {(T1,T2),(P,T1),(P,T2)}; right = (S,I) colorings.
Edge bad--SI iff exists edge e in A such that A-{e}, B+{e} is exactly that SI coloring.
Checks: (a) every bad has >=1 SI neighbor? (b) max matching saturates all bad?
"""
import json, random, time

def all_types(n, E, g, a, b):
    m = len(E)
    out = [None] * (1 << m)
    for mask in range(1 << m):
        pa = list(range(n)); pb = list(range(n)); ok = True
        for i in range(m):
            u, v = E[i]
            p = pa if (mask >> i) & 1 else pb
            x = u
            while p[x] != x: p[x] = p[p[x]]; x = p[x]
            y = v
            while p[y] != y: p[y] = p[p[y]]; y = p[y]
            if x == y:
                ok = False; break
            p[x] = y
        if not ok: continue
        def conn(p, x, y):
            while p[x] != x: p[x] = p[p[x]]; x = p[x]
            while p[y] != y: p[y] = p[p[y]]; y = p[y]
            return x == y
        # rebuild DSUs (they are already final here)
        xa = conn(pa, g, a); ya = conn(pa, g, b); za = conn(pa, a, b)
        xb = conn(pb, g, a); yb = conn(pb, g, b); zb = conn(pb, a, b)
        tA = "I" if (xa and ya) else ("T1" if xa else ("T2" if ya else ("P" if za else "S")))
        tB = "I" if (xb and yb) else ("T1" if xb else ("T2" if yb else ("P" if zb else "S")))
        out[mask] = (tA, tB)
    return out

def maxmatch(adj, nleft):
    matchR = {}
    def try_kuhn(v, seen):
        for r in adj[v]:
            if r in seen: continue
            seen.add(r)
            if r not in matchR or try_kuhn(matchR[r], seen):
                matchR[r] = v
                return True
        return False
    res = 0
    for v in range(nleft):
        if try_kuhn(v, set()):
            res += 1
    return res

def case(n, E, g, a, b):
    tc = all_types(n, E, g, a, b)
    bad, si = [], []
    for mask, tp in enumerate(tc):
        if tp is None: continue
        if tp in (("T1", "T2"), ("P", "T1"), ("P", "T2")):
            bad.append(mask)
        elif tp == ("S", "I"):
            si.append(mask)
    sidx = {m: i for i, m in enumerate(si)}
    m = len(E)
    adj = []
    lonely = 0
    for mask in bad:
        nb = set()
        for e in range(m):
            if (mask >> e) & 1:
                m2 = mask & ~(1 << e)
                if tc[m2] == ("S", "I"):
                    nb.add(sidx[m2])
        if not nb:
            lonely += 1
        adj.append(sorted(nb))
    mm = maxmatch(adj, len(bad)) if bad else 0
    return {"n": n, "E": E, "trip": (g, a, b), "nbad": len(bad), "nsi": len(si),
            "lonely": lonely, "maxmatch": mm, "delta": len(si) - len(bad)}

def main():
    random.seed(1516)
    stats = {"cases": 0, "lonely_cases": 0, "match_fail": 0, "delta_neg": 0, "examples": []}
    def proc(n, E, trip):
        r = case(n, E, *trip)
        stats["cases"] += 1
        if r["delta"] < 0: stats["delta_neg"] += 1
        if r["lonely"]:
            stats["lonely_cases"] += 1
            if len(stats["examples"]) < 6: stats["examples"].append(("lonely", r))
        if r["nbad"] and r["maxmatch"] < r["nbad"]:
            stats["match_fail"] += 1
            if len(stats["examples"]) < 6: stats["examples"].append(("matchfail", r))
        return r
    n = 5
    poss = [(i, j) for i in range(n) for j in range(i + 1, n)]
    for mask in range(1 << len(poss)):
        E = [poss[i] for i in range(len(poss)) if (mask >> i) & 1]
        if not (3 <= len(E) <= 9): continue
        proc(n, E, (0, 1, 2))
    for n in (6, 7):
        poss = [(i, j) for i in range(n) for j in range(i + 1, n)]
        for _ in range(150):
            mm = random.randint(4, min(10, len(poss)))
            E = random.sample(poss, mm)
            proc(n, E, tuple(random.sample(range(n), 3)))
    print(json.dumps(stats, ensure_ascii=False, indent=1))
    for tag, r in stats["examples"]:
        print(tag, r)

if __name__ == "__main__":
    t0 = time.time(); main(); print("time %.1fs" % (time.time() - t0))