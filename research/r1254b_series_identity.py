"""
R1254b (v2). Exact verification of the DEGREE-2 SUPPRESSION IDENTITY for Delta_ef,
with per-edge-INDEX weights (parallel edges handled correctly).

G has a degree-2 vertex v with neighbours a,b; x = w(av), y = w(vb),
R = G - {av,vb}, h = the new edge (a,b).  Two-terminal series reduction:
    Z_G = c * Z_{R+h[weight lam]},   c = 1 + x + y,   lam = x*y/c,
which re-derives the R1228 effective-edge constants (x=y=t: c=1+2t, lam=t^2/(1+2t)).
Consequently (four-corner identity, e,f NOT in {av,vb}, D-116):
    Delta_G(e,f) = c^2 * Delta_{R+h}(e,f)|_{w_h = x*y/c}
                 = (1+x+y)^2*D0 + x*y*(1+x+y)*B + x^2*y^2*D1,
    D0 = Delta_R(e,f)   (h deleted),  D1 = Delta_{(R+h)/h}(e,f)   (h contracted),
    B  = Delta_{R+h}(e,f)|_{w_h=1} - D0 - D1.
All arithmetic in exact Fractions.  ASCII only (D-79).
"""
import sys
from fractions import Fraction
import random
sys.path.insert(0, '.')


def delta_num(n, edges, wlist, ie, jf):
    """Z_10*Z_01 - Z_00*Z_11 with per-index weights; e,f carry weight 1 (excluded)."""
    m = len(edges)
    parent = list(range(n))
    Z = {0: Fraction(0), 1: Fraction(0), 2: Fraction(0), 3: Fraction(0)}

    def find(t):
        while parent[t] != t:
            t = parent[t]
        return t

    def rec(i, cls, acc):
        if i == m:
            Z[cls] += acc
            return
        rec(i + 1, cls, acc)
        a, b = edges[i]
        ra, rb = find(a), find(b)
        if ra != rb:
            parent[rb] = ra
            if i == ie:
                rec(i + 1, cls | 1, acc)
            elif i == jf:
                rec(i + 1, cls | 2, acc)
            else:
                rec(i + 1, cls, acc * wlist[i])
            parent[rb] = rb

    rec(0, 0, Fraction(1))
    return Z[1] * Z[2] - Z[0] * Z[3]


def contract_tags(n, edges, wlist, htag):
    """Contract the edge with tag htag; return (n_new, edges_new, wlist_new, tag_new)."""
    a, b = edges[htag]
    parent = list(range(n))

    def find(t):
        while parent[t] != t:
            t = parent[t]
        return t

    ra, rb = find(a), find(b)
    parent[rb] = ra
    roots, newlab = {}, []
    for v in range(n):
        r = find(v)
        if r not in roots:
            roots[r] = len(roots)
        newlab.append(roots[r])
    ne, nw, nt = [], [], []
    for i, (p, q) in enumerate(edges):
        if i == htag:
            continue
        x, y = newlab[p], newlab[q]
        if x == y:
            continue          # loop -> dropped
        ne.append((x, y)); nw.append(wlist[i]); nt.append(i)
    return len(roots), ne, nw, nt


def check_case(name, n, edges, v, e, f, wlist):
    inc = [i for i, g in enumerate(edges) if v in g]
    if len(inc) != 2:
        print("  %-14s SKIP (deg(v)=%d)" % (name, len(inc)), flush=True)
        return None
    iav, ivb = inc
    a = [t for t in edges[iav] if t != v][0]
    b = [t for t in edges[ivb] if t != v][0]
    x = wlist[iav]; y = wlist[ivb]
    keep = [i for i in range(len(edges)) if i != iav and i != ivb]
    R = [edges[i] for i in keep]
    wR = [wlist[i] for i in keep]
    ie_orig = edges.index(e); jf_orig = edges.index(f)
    if ie_orig not in keep or jf_orig not in keep:
        print("  %-14s SKIP (e or f is incident to v)" % name, flush=True)
        return None
    ieR = keep.index(ie_orig); jfR = keep.index(jf_orig)
    D0 = delta_num(n, R, wR, ieR, jfR)
    # R + h  (h is its own edge index = len(R))
    Rh = R + [(a, b)]
    wh = wR + [Fraction(1)]
    D_mid = delta_num(n, Rh, wh, ieR, jfR)
    nC, eC, wC, tC = contract_tags(n, Rh, wh, len(R))
    if ieR not in tC or jfR not in tC:
        print("  %-14s SKIP (e or f becomes a loop after contracting h)" % name,
              flush=True)
        return None
    ieC = tC.index(ieR); jfC = tC.index(jfR)
    D1 = delta_num(nC, eC, wC, ieC, jfC)
    B = D_mid - D0 - D1
    rhs = (1 + x + y) ** 2 * D0 + x * y * (1 + x + y) * B + x ** 2 * y ** 2 * D1
    lhs = delta_num(n, edges, wlist, ie_orig, jf_orig)
    ok = (lhs == rhs)
    print("  %-14s v=%d a=%d b=%d e=%s f=%s  LHS=%s RHS=%s  %s"
          % (name, v, a, b, e, f, lhs, rhs, "OK" if ok else "MISMATCH"), flush=True)
    return ok


def main():
    rng = random.Random(20261011)
    cases = []
    cases.append(("C4", 4, [(0, 1), (1, 2), (2, 3), (3, 0)], 1, (2, 3), (3, 0)))
    dia = [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3)]
    cases.append(("diamond", 4, dia, 3, (0, 2), (1, 2)))
    L3 = [(0, 1), (1, 2), (3, 4), (4, 5), (0, 3), (1, 4), (2, 5)]
    cases.append(("L3", 6, L3, 0, (2, 5), (1, 2)))
    # theta(2,2,2) : hubs 0,1 with three length-2 paths
    th = [(0, 1), (0, 4), (4, 1), (0, 5), (5, 1)]
    cases.append(("theta122", 6, th, 4, (0, 5), (5, 1)))
    cases.append(("C5", 5, [(i, (i + 1) % 5) for i in range(5)], 1, (2, 3), (3, 4)))
    K23 = [(i, 2 + j) for i in range(2) for j in range(3)]
    cases.append(("K23", 5, K23, 2, (0, 3), (1, 4)))
    # C6
    cases.append(("C6", 6, [(i, (i + 1) % 6) for i in range(6)], 1, (3, 4), (4, 5)))
    # K4  (all pairs: take v with degree 2 impossible -> SKIP expected)
    K4 = [(i, j) for i in range(4) for j in range(i + 1, 4)]
    cases.append(("K4", 4, K4, 0, (1, 2), (2, 3)))
    good = 0; tot = 0
    for (name, n, edges, v, e, f) in cases:
        wlist = [Fraction(rng.randint(1, 7), rng.randint(1, 5)) for _ in edges]
        r = check_case(name, n, edges, v, e, f, wlist)
        if r is not None:
            tot += 1
            good += 1 if r else 0
    print("IDENTITY: %d/%d cases verified exactly" % (good, tot), flush=True)

    # ---- randomized cases on simple connected graphs with a degree-2 vertex ----
    import random as _rnd
    rng2 = _rnd.Random(20261012)
    rgood = rtot = 0
    tries = 0
    while rtot < 80 and tries < 4000:
        tries += 1
        n = rng2.randint(5, 9)
        es = set()
        for a in range(n):
            for b in range(a + 1, n):
                if rng2.random() < 0.35:
                    es.add((a, b))
        if not es:
            continue
        # connectivity
        adj = {i: set() for i in range(n)}
        for (a, b) in es:
            adj[a].add(b); adj[b].add(a)
        seen = {0}; st = [0]
        while st:
            u = st.pop()
            for w in adj[u]:
                if w not in seen:
                    seen.add(w); st.append(w)
        if len(seen) != n:
            continue
        edges = sorted(es)
        deg2 = [v for v in range(n) if len(adj[v]) == 2]
        if not deg2:
            continue
        v = rng2.choice(deg2)
        inc = [g for g in edges if v in g]
        keep = [g for g in edges if g not in inc]
        if len(keep) < 2:
            continue
        e, f = rng2.sample(keep, 2)
        wlist = [Fraction(rng2.randint(1, 7), rng2.randint(1, 5)) for _ in edges]
        r = None
        import io, contextlib
        buf = io.StringIO()
        with contextlib.redirect_stdout(buf):
            r = check_case("rand n=%d" % n, n, edges, v, e, f, wlist)
        if r is None:
            continue
        rtot += 1
        rgood += 1 if r else 0
        if not r:
            print("RANDOM MISMATCH n=%d v=%d e=%s f=%s edges=%s" % (n, v, e, f, edges))
    print("RANDOM IDENTITY: %d/%d cases verified exactly (tries=%d)"
          % (rgood, rtot, tries), flush=True)


if __name__ == "__main__":
    main()
