# -*- coding: utf-8 -*-
"""R1516-A probe: canonical injections for Delta >= 0 (Delta = c_SI - c_T1T2 - c_PT1 - c_PT2).

For each bad coloring (tA,tB) in {(T1,T2),(P,T1),(P,T2)} we try to move ONE edge of the
A-path joining the A-pair into B, making B = I and A = S (an (S,I) coloring).
Two canonical rules: E1 = edge incident to the terminal missing from B's connection,
                   E2 = edge incident to its partner.
Checks: image type == (S,I); injectivity (all images distinct); counts.
"""
import json, random, time, sys

TYPES = ("S", "T1", "T2", "P", "I")

def types_of_colorings(n, E, g, a, b):
    """Return list over all masks (A = mask over edge indices) of type or None (not 2-forest)."""
    m = len(E)
    out = [None] * (1 << m)
    for mask in range(1 << m):
        # A edges = bits set; B edges = bits clear. Both must be forests.
        pa = list(range(n)); pb = list(range(n))
        ok = True
        for i in range(m):
            u, v = E[i]
            if (mask >> i) & 1:
                pa = pa  # A
                ru = u
                while pa[ru] != ru: ru = pa[ru]
                # path compression
                x = u
                while pa[x] != x:
                    pa[x] = pa[pa[x]]; x = pa[x]
                ru = x
                x = v
                while pa[x] != x:
                    pa[x] = pa[pa[x]]; x = pa[x]
                rv = x
                if ru == rv:
                    ok = False; break
                pa[ru] = rv
            else:
                x = u
                while pb[x] != x:
                    pb[x] = pb[pb[x]]; x = pb[x]
                ru = x
                x = v
                while pb[x] != x:
                    pb[x] = pb[pb[x]]; x = pb[x]
                rv = x
                if ru == rv:
                    ok = False; break
                pb[ru] = rv
        if not ok:
            continue
        # connectivity among terminals in A and B (use DSU results)
        def conn(p, x, y):
            while p[x] != x:
                p[x] = p[p[x]]; x = p[x]
            while p[y] != y:
                p[y] = p[p[y]]; y = p[y]
            return x == y
        pa2 = list(range(n)); pb2 = list(range(n))
        for i in range(m):
            u, v = E[i]
            tgt = pa2 if (mask >> i) & 1 else pb2
            x = u
            while tgt[x] != x: tgt[x] = tgt[tgt[x]]; x = tgt[x]
            y = v
            while tgt[y] != y: tgt[y] = tgt[tgt[y]]; y = tgt[y]
            if x != y: tgt[x] = y
        xa = conn(pa2, g, a); ya = conn(pa2, g, b); za = conn(pa2, a, b)
        xb = conn(pb2, g, a); yb = conn(pb2, g, b); zb = conn(pb2, a, b)
        tA = "I" if (xa and ya) else ("T1" if xa else ("T2" if ya else ("P" if za else "S")))
        tB = "I" if (xb and yb) else ("T1" if xb else ("T2" if yb else ("P" if zb else "S")))
        out[mask] = (tA, tB)
    return out

def path_edges(n, E, mask, s, t):
    """Edges (as edge indices) of the unique A-path s->t if connected; else None."""
    adj = [[] for _ in range(n)]
    m = len(E)
    for i in range(m):
        if (mask >> i) & 1:
            u, v = E[i]
            adj[u].append((v, i)); adj[v].append((u, i))
    par = {s: (None, None)}
    stack = [s]
    while stack:
        u = stack.pop()
        for v, ei in adj[u]:
            if v not in par:
                par[v] = (u, ei)
                stack.append(v)
    if t not in par:
        return None
    seq = []
    cur = t
    while cur != s:
        pu, ei = par[cur]
        seq.append(ei)
        cur = pu
    seq.reverse()
    return seq  # edge indices from s to t

def run_case(n, E, g, a, b, rules):
    tc = types_of_colorings(n, E, g, a, b)
    cnt = {}
    bad = []
    for mask, tp in enumerate(tc):
        if tp is not None:
            cnt[tp] = cnt.get(tp, 0) + 1
            if tp in (("T1", "T2"), ("P", "T1"), ("P", "T2")):
                bad.append(mask)
    cSI = cnt.get(("S", "I"), 0)
    cbad = len(bad)
    delta = cSI - cbad
    res = {"n": n, "m": len(E), "g": g, "a": a, "b": b, "cSI": cSI, "cbad": cbad, "delta": delta, "rules": {}}
    # A-joined pair and the terminal missing from B, per bad class
    spec = {("T1", "T2"): (g, a, a), ("P", "T1"): (a, b, b), ("P", "T2"): (a, b, a)}
    for rname, which in rules.items():
        good = True
        images = []
        for mask in bad:
            tA, tB = tc[mask]
            p, q, miss = spec[(tA, tB)]
            pe = path_edges(n, E, mask, p, q)
            assert pe, "path missing"
            e = pe[-1] if which == "E1" else pe[0]   # E1: incident to q(=missing side), E2: incident to p
            m2 = mask & ~(1 << e)
            tp2 = tc[m2]
            if tp2 != ("S", "I"):
                good = False
                res["rules"][rname] = {"valid": False, "injective": False,
                                       "bad_image": {"mask": mask, "img_type": tp2, "edge": e}}
                break
            images.append(m2)
        if good:
            inj = len(set(images)) == len(images)
            res["rules"][rname] = {"valid": True, "injective": inj, "nbad": len(bad), "ndistinct": len(set(images))}
    return res, tc

def main():
    random.seed(1516)
    rules = {"E1": "E1", "E2": "E2"}
    out = {"cases": 0, "violations_delta": [], "rule_stats": {r: {"valid": 0, "injective": 0, "invalid": 0, "noninj": 0} for r in rules},
           "worst": [], "nontrivial": 0}
    def process(n, E, trip):
        nonlocal_out = None
        g, a, b = trip
        res, tc = run_case(n, E, g, a, b, rules)
        out["cases"] += 1
        if res["delta"] < 0:
            out["violations_delta"].append(res)
        if res["delta"] > 0:
            out["nontrivial"] += 1
        for r in rules:
            rr = res["rules"].get(r)
            if rr is None:
                out["rule_stats"][r]["invalid"] += 1
            else:
                out["rule_stats"][r]["valid"] += 1
                if rr["injective"]:
                    out["rule_stats"][r]["injective"] += 1
                else:
                    out["rule_stats"][r]["noninj"] += 1
                    out["worst"].append({"case": {"n": n, "E": E, "trip": trip}, "rule": r, "info": rr})
        return res
    # all simple graphs n=5, triple (0,1,2)
    n = 5
    poss = [(i, j) for i in range(n) for j in range(i + 1, n)]
    for mask in range(1 << len(poss)):
        E = [poss[i] for i in range(len(poss)) if (mask >> i) & 1]
        if len(E) < 3 or len(E) > 8:
            continue
        process(n, E, (0, 1, 2))
    # random n=6,7 graphs, m<=9, random triples
    for n in (6, 7):
        poss = [(i, j) for i in range(n) for j in range(i + 1, n)]
        for _ in range(120):
            m = random.randint(4, min(9, len(poss)))
            E = random.sample(poss, m)
            trip = tuple(random.sample(range(n), 3))
            process(n, E, trip)
    # summary
    print(json.dumps({k: v for k, v in out.items() if k not in ("worst",)}, ensure_ascii=False, indent=1))
    print("worst_noninj:", len(out["worst"]))
    for w in out["worst"][:5]:
        print("W", w)
    with open("research/r1516a_delta_injection.json", "w", encoding="utf-8") as f:
        json.dump(out, f, ensure_ascii=False)

if __name__ == "__main__":
    t0 = time.time()
    main()
    print("time %.1fs" % (time.time() - t0))