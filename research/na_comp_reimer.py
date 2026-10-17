"""
R1208 : Reimer/BK under down-set conditioning, and whether it lands the compensation
inequality.

LEMMA R1208-A (conditional Reimer).  Let nu be a product measure on 2^E, let F be a
DOWN-SET (e.g. the forests = independent sets of a matroid), mu = nu(.|F).  For increasing
events X,Y:
        mu(X [] Y)  <=  mu(X) mu(Y),
where [] is disjoint occurrence in E.  Proof: if w in F and w = a+b with a |- X, b |- Y,
a^b=0, then a,b in F (down-set), so a |- X∩F and b |- Y∩F, i.e.
   (X[]Y) ∩ F  subset  (X∩F)[](Y∩F) ;
Reimer's theorem (all events, product measure) then gives
   nu((X∩F)[](Y∩F)) <= nu(X∩F) nu(Y∩F),
divide by nu(F)^2.  []
COROLLARY R1208-B.   Cov_mu(X,Y) <= mu[X ∩ Y ∩ (X[]Y)^c].
For the arboreal gas X=[u<->v], Y=[a<->b] the witnesses in a forest are UNIQUE paths, so
   Cov <= mu[P_uv(F) and P_ab(F) share at least one edge].
THE QUESTION: is  mu[overlap] <= mu[D]  (D = crossing class, u~a&v~b or u~b&v~a with
u=/~v, a=/~b)?  If yes, then combined with  N/Z^2 = mu[D] - Cov(X,Y)  this PROVES the
compensation inequality.  TESTED HERE.
Also tested: the weaker but always-true chain  Cov <= mu[overlap]  (gate for R1208-B)
and whether Cov <= mu[D] itself holds (equivalent to N>=0).
"""
import sys, itertools, random
from collections import defaultdict

from na_comp_rayleigh import trim, all_simple, rand_multi, pmul, psub


def classify(nv, edges, u, v, a, b, tval=None):
    """enumerate forests; return dict of needed aggregates (as polys in t if tval None)"""
    m = len(edges)
    e0 = [x[0] for x in edges]; e1 = [x[1] for x in edges]
    agg = defaultdict(int)   # key -> value (either count*1 with layer index, or value at t)
    layers = defaultdict(lambda: defaultdict(int))

    for mask in range(1 << m):
        p = list(range(nv))
        par = {i: None for i in range(m)}

        def f(x):
            while p[x] != x:
                p[x] = p[p[x]]; x = p[x]
            return x
        chosen = []
        ok = True
        for q in range(m):
            if (mask >> q) & 1:
                ra, rb = f(e0[q]), f(e1[q])
                if ra == rb:
                    ok = False; break
                p[ra] = rb
                chosen.append(q)
        if not ok:
            continue
        sz = len(chosen)
        w = (tval ** sz) if tval is not None else sz
        Xc = f(u) == f(v)
        Yc = f(a) == f(b)
        # classes
        if Xc and Yc:
            cls = "XY"
            ov = path_overlap(edges, chosen, e0, e1, u, v, a, b)
            key = "XY_overlap" if ov else "XY_disjoint"
        elif Xc:
            cls = "Xo"; key = "Xo"
        elif Yc:
            cls = "Yo"; key = "Yo"
        else:
            c1 = (f(u) == f(a)) and (f(v) == f(b))
            c2 = (f(u) == f(b)) and (f(v) == f(a))
            key = "D" if (c1 or c2) else "BAD"
        agg[key] += w
        agg["Z"] += w
        agg["notX"] += (0 if Xc else w)
        agg["notY"] += (0 if Yc else w)
        layers[sz][key] += 1
    return agg, layers


def path_overlap(edges, chosen, e0, e1, u, v, a, b):
    """in the forest (edge list `chosen`), do the unique u-v and a-b paths share an edge?"""
    if u == v or a == b:
        return False
    adj = defaultdict(list)
    for q in chosen:
        adj[e0[q]].append((e1[q], q)); adj[e1[q]].append((e0[q], q))

    def path(s, tgt):
        st = [(s, -1, ())]; seen = {s}
        while st:
            node, pe, es = st.pop()
            if node == tgt:
                return es
            for nb, q in adj[node]:
                if nb not in seen:
                    seen.add(nb); st.append((nb, q, es + (q,)))
        return None
    P1 = path(u, v); P2 = path(a, b)
    if P1 is None or P2 is None:
        return False
    return bool(set(P1) & set(P2))


def run(rng, ntrial=120, with_poly=True):
    nCovLeOverlap = 0; nOverlapLeD = 0; nTot = 0; viol_ov = 0; viol_od = 0; viol_N = 0
    ex_od = []; ex_ov = []
    for _ in range(ntrial):
        nv = rng.choice([4, 5, 6])
        m = rng.randint(2, 7)
        G = rand_multi(nv, m, rng)
        quads = [(x, y, z, w) for x in range(nv) for y in range(nv) for z in range(nv)
                 for w in range(nv) if len({x, y, z, w}) == 4][:6]
        for (u, v, a, b) in quads:
            for tv in [0.3, 1.0, 2.0, 7.0, 100.0, 5000.0]:
                agg, _ = classify(nv, G, u, v, a, b, tval=tv)
                Z = agg["Z"]; nTot += 1
                muXY = agg["XY"]/Z; muX = (agg["XY"]+agg["Xo"])/Z; muY = (agg["XY"]+agg["Yo"])/Z
                cov = muXY - muX*muY
                ovl = agg["XY_overlap"]/Z
                mD = agg["D"]/Z
                if cov > ovl + 1e-12:
                    viol_ov += 1
                    if len(ex_ov) < 3: ex_ov.append((nv, G, (u, v, a, b), tv, cov, ovl))
                if ovl > mD + 1e-12:
                    viol_od += 1
                    if len(ex_od) < 6: ex_od.append((nv, G, (u, v, a, b), tv, round(ovl, 8), round(mD, 8)))
                N = (agg["notX"]/Z)*(agg["notY"]/Z) - (agg["BAD"]/Z)
                if N < -1e-15:
                    viol_N += 1
    print(f"R1208 tests: {nTot} (graph,quad,t) evaluations")
    print(f"  gate  Cov(X,Y) <= mu[overlap]        : {viol_ov} violations  (must be 0)")
    print(f"  step  mu[overlap] <= mu[D]           : {viol_od} violations")
    print(f"  target N>=0                          : {viol_N} violations")
    for r in ex_ov[:3]:
        print("   Cov>overlap:", r)
    for r in ex_od[:6]:
        print("   overlap>D:", r)
    return viol_od == 0


if __name__ == "__main__":
    rng = random.Random(2026)
    run(rng)
