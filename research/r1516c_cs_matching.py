# -*- coding: utf-8 -*-
"""R1516-C probe: matching injection (S,I) -> {negative classes} by moving ONE B-edge into A.

Negative classes: (T1,T2),(P,T1),(P,T2),(P,S),(P,P)   [the five -1 terms of S]
Checks: (a) matching saturating all (S,I) colorings? (b) canonical rules:
  R_g  : B-path g->a, edge incident to g (first edge)
  R_a  : B-path g->a, edge incident to a (last edge)
  R_b  : B-path g->b, edge incident to b (last edge)
  R_ab : B-path a->b, edge incident to b (last edge)
for each rule record image class in negative set or not.
"""
import json, random, time

NEG = {("T1", "T2"), ("P", "T1"), ("P", "T2"), ("P", "S"), ("P", "P")}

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
        xa = conn(pa, g, a); ya = conn(pa, g, b); za = conn(pa, a, b)
        xb = conn(pb, g, a); yb = conn(pb, g, b); zb = conn(pb, a, b)
        tA = "I" if (xa and ya) else ("T1" if xa else ("T2" if ya else ("P" if za else "S")))
        tB = "I" if (xb and yb) else ("T1" if xb else ("T2" if yb else ("P" if zb else "S")))
        out[mask] = (tA, tB)
    return out

def path_edges(n, E, mask, s, t):
    adj = [[] for _ in range(n)]
    for i, (u, v) in enumerate(E):
        if (mask >> i) & 1:
            adj[u].append((v, i)); adj[v].append((u, i))
    par = {s: (None, None)}; stack = [s]
    while stack:
        u = stack.pop()
        for v, ei in adj[u]:
            if v not in par:
                par[v] = (u, ei); stack.append(v)
    if t not in par: return None
    seq = []; cur = t
    while cur != s:
        pu, ei = par[cur]; seq.append(ei); cur = pu
    seq.reverse(); return seq

def maxmatch(adj, nleft):
    matchR = {}
    def k(v, seen):
        for r in adj[v]:
            if r in seen: continue
            seen.add(r)
            if r not in matchR or k(matchR[r], seen):
                matchR[r] = v; return True
        return False
    return sum(1 for v in range(nleft) if k(v, set()))

def case(n, E, g, a, b):
    tc = all_types(n, E, g, a, b)
    si, neg = [], []
    for mask, tp in enumerate(tc):
        if tp is None: continue
        if tp == ("S", "I"): si.append(mask)
        elif tp in NEG: neg.append(mask)
    nidx = {m: i for i, m in enumerate(neg)}
    m = len(E)
    adj = []
    lonely = 0
    for mask in si:
        nb = set()
        for e in range(m):
            if not ((mask >> e) & 1):
                m2 = mask | (1 << e)
                tp2 = tc[m2]
                if tp2 in NEG:
                    nb.add(nidx[m2])
        if not nb: lonely += 1
        adj.append(sorted(nb))
    mm = maxmatch(adj, len(si)) if si else 0
    res = {"n": n, "E": E, "trip": (g, a, b), "nsi": len(si), "nneg": len(neg),
           "lonely": lonely, "maxmatch": mm, "sat": (len(si) == 0 or mm == len(si)), "rules": {}}
    # canonical rules
    rules = {
        "R_g": (g, a, "first"),
        "R_a": (g, a, "last"),
        "R_b": (g, b, "last"),
        "R_ab": (a, b, "last"),
    }
    for rname, (s, t, which) in rules.items():
        okc = 0; tot = 0; classes = {}
        full = (1 << m) - 1
        for mask in si:
            pe = path_edges(n, E, full & ~mask, s, t)   # path in B (complement) = s..t
            # path_edges uses bits set = A; need B path => build with complement
            if pe is None:
                tot += 1; continue
            tot += 1
            e = pe[0] if which == "first" else pe[-1]
            m2 = mask | (1 << e)
            tp2 = tc[m2]
            classes[tp2] = classes.get(tp2, 0) + 1
            if tp2 in NEG: okc += 1
        res["rules"][rname] = {"ok": okc, "tot": tot, "classes": {str(k): v for k, v in classes.items()}}
    return res

def main():
    random.seed(1516)
    stats = {"cases": 0, "unsat": 0, "lonely_cases": 0, "rules": {}, "examples": []}
    def proc(n, E, trip):
        # only terminal-free graphs (CS-R domain); skip terminal-terminal edges
        g, a, b = trip
        tset = {g, a, b}
        if any((u in tset and v in tset) for (u, v) in E):
            return None
        # B-path: complement mask, so call path helper on complement
        tc_case = case(n, E, *trip)
        stats["cases"] += 1
        if not tc_case["sat"]:
            stats["unsat"] += 1
            if len(stats["examples"]) < 5: stats["examples"].append(tc_case)
        if tc_case["lonely"]:
            stats["lonely_cases"] += 1
        for r, v in tc_case["rules"].items():
            d = stats["rules"].setdefault(r, {"ok": 0, "tot": 0})
            d["ok"] += v["ok"]; d["tot"] += v["tot"]
        return tc_case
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
    print("SUMMARY:")
    print(json.dumps({k: v for k, v in stats.items() if k != "examples"}, ensure_ascii=False, indent=1))
    for r in stats["examples"]:
        print("UNSAT", r)

if __name__ == "__main__":
    t0 = time.time(); main(); print("time %.1fs" % (time.time() - t0))