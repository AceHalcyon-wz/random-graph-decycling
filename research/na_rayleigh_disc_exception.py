"""
R1215-C : does the DISCRIMINANT induction survive the known exception family?

Doc status (R1203 / R1204 / GAP-44):
   N(H) = N(H-g) + t*Phi(g) + t^2*N(H/g)          (exact, zero mismatch)
   the naive induction needs "exists g with Phi(g) >= 0", and the ONLY graphs
   where no such g exists are the tight family  C4 / K4^- with ALTERNATING
   terminals (+ multiple edges), where Phi(g) = t(1-t)(1+2t) < 0 for t > 1
   (and t = w = e^{beta*} > 1 is exactly the relevant regime)
   ==> GAP-44 declared deletion-contraction induction dead.

This file shows the naive test was the WRONG test.  A quadratic
   a + t*b + t^2*c  with a,c >= 0 is >= 0 for all t>0  iff  b >= -2 sqrt(a c).
So the correct inductive hypothesis is the DISCRIMINANT bound
   (DISC)      Phi(g) >= -2*sqrt( N(H-g) * N(H/g) )
which is strictly weaker than Phi(g) >= 0.

Here (DISC) is decided EXACTLY (sympy, univariate in t, all t>0) on the whole
known exception family.
"""
import itertools, sys, json
import sympy as sp

sys.setrecursionlimit(100000)
t = sp.Symbol('t', positive=True)


# ---------------------------------------------------------------- forest machinery
def forests(edges, nv):
    out = []
    for mask in range(1 << len(edges)):
        p = list(range(nv))
        def find(x):
            while p[x] != x:
                p[x] = p[p[x]]; x = p[x]
            return x
        ok = True
        for i in range(len(edges)):
            if (mask >> i) & 1:
                a, b = edges[i]; ra, rb = find(a), find(b)
                if ra == rb:
                    ok = False; break
                p[ra] = rb
        if ok:
            out.append(frozenset(i for i in range(len(edges)) if (mask >> i) & 1))
    return out


def comp(edges, nv, F):
    p = list(range(nv))
    def find(x):
        while p[x] != x:
            p[x] = p[p[x]]; x = p[x]
        return x
    for i in F:
        a, b = edges[i]; p[find(a)] = find(b)
    return [find(v) for v in range(nv)]


def N_of(nv, edges, u, v, a, b):
    """N(H;u,v,a,b) at uniform weight t  =  Z_notX*Z_notY - Z_11*Z  (= Delta_ef)."""
    Z = ZX = ZY = Z11 = sp.Integer(0)
    for F in forests(edges, nv):
        cm = comp(edges, nv, F)
        X = (cm[u] == cm[v])          # u<->v ; if u==v this is trivially True
        Y = (cm[a] == cm[b])
        w = t ** len(F)
        Z += w
        if not X:
            ZX += w
        if not Y:
            ZY += w
        if (not X) and (not Y):
            # BAD iff adding BOTH ghost edges keeps acyclicity
            # add (u,v): merges C_u,C_v.  then a,b connected?
            gu, gv, ga, gb = cm[u], cm[v], cm[a], cm[b]
            merged = (ga == gu and gb == gv) or (ga == gv and gb == gu)
            if not merged:
                Z11 += w
    return sp.expand(ZX * ZY - Z11 * Z)


# ---------------------------------------------------------------- minors
def delete(edges, g):
    return [e for i, e in enumerate(edges) if i != g]


def contract(nv, edges, g):
    x, y = edges[g]
    rep = {v: v for v in range(nv)}
    def find(v):
        while rep[v] != v:
            rep[v] = rep[rep[v]]; v = rep[v]
        return v
    rep[find(y)] = find(x)
    lab = {}
    newedges = []
    for i, (p, q) in enumerate(edges):
        if i == g:
            continue
        pp, qq = find(p), find(q)
        if pp == qq:
            continue                      # loop: never in a forest, drop
        newedges.append((pp, qq))
    for v in sorted({find(v) for v in range(nv)}):
        lab[v] = len(lab)
    return len(lab), [(lab[p], lab[q]) for p, q in newedges], \
        {v: lab[find(v)] for v in range(nv)}


# ---------------------------------------------------------------- exact (DISC) decision
def disc_ok(P):
    """exact: is P(t) >= 0 for all t > 0 ?  P is a univariate poly in t."""
    P = sp.expand(P)
    if P == 0:
        return True, "identically 0"
    cs = sp.Poly(P, t).all_coeffs()
    if all(c >= 0 for c in cs):
        return True, "all coefficients >= 0"
    try:
        rts = [r for r in sp.real_roots(sp.Poly(P, t)) if r > 0]
    except Exception:
        rts = None
    if rts is None:
        import numpy as _np
        vals = [float(P.subs(t, float(x))) for x in _np.exp(_np.linspace(-8, 8, 400))]
        return (min(vals) >= -1e-9), "numeric sign check on 400 log-spaced t"
    if not rts:
        # no positive real root -> constant sign on t>0; test a point
        return (P.subs(t, 1) > 0), "no positive real root; sign at t=1 = %s" % sp.sign(P.subs(t, 1))
    return False, "positive real roots: %s" % rts


def analyse(name, nv, edges, u, v, a, b):
    N = N_of(nv, edges, u, v, a, b)
    print("\n%s : N(t) = %s" % (name, N), flush=True)
    allgood = True
    for g in range(len(edges)):
        E0 = delete(edges, g)
        n0 = N_of(nv, E0, u, v, a, b)
        nv1, E1, mp = contract(nv, edges, g)
        n1 = N_of(nv1, E1, mp[u], mp[v], mp[a], mp[b])
        Phi = sp.expand(sp.cancel((N - n0 - t ** 2 * n1) / t))
        ok_rec = sp.expand(N - (n0 + t * Phi + t ** 2 * n1)) == 0
        naive = sp.expand(Phi)
        naive_ok, why_n = disc_ok(naive)
        Q = sp.expand(4 * n0 * n1 - Phi ** 2)
        disc_okay, why_d = disc_ok(Q)
        allgood &= (ok_rec and disc_okay)
        print("   g=%d %-9s | recurrence exact:%-5s | naive Phi>=0 for all t>0: %-5s (%s)"
              % (g, str(edges[g]), ok_rec, naive_ok, why_n), flush=True)
        print("        Phi = %s" % (Phi,), flush=True)
        print("        (DISC) 4*N(H-g)*N(H/g) - Phi^2 >= 0 for all t>0 : %-5s (%s)"
              % (disc_okay, why_d), flush=True)
    print("   ==> %s : discriminant induction %s" %
          (name, "SURVIVES every edge" if allgood else "FAILS somewhere"), flush=True)
    return allgood


def main():
    res = {}
    print("=" * 84, flush=True)
    print("R1215-C  exact (DISC) decision on the GAP-44 exception family (uniform weight t)", flush=True)
    print("=" * 84, flush=True)

    # C4 with ALTERNATING terminals  u,a,v,b around the cycle
    C4 = [(0, 1), (1, 2), (2, 3), (3, 0)]
    res['C4-alt(u,a,v,b)'] = analyse("C4 alternating terminals (u,a,v,b)", 4, C4, 0, 2, 1, 3)
    # C4 with ADJACENT terminals
    res['C4-adj(u,v,a,b)'] = analyse("C4 adjacent terminals (u,v,a,b)", 4, C4, 0, 1, 2, 3)

    # K4 minus an edge, alternating terminals
    K4m = [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3)]
    res['K4^-alt'] = analyse("K4-e alternating (u,a,v,b)", 4, K4m, 0, 2, 1, 3)

    # C4 with a doubled edge (multiple-edge variant)
    C4d = [(0, 1), (1, 2), (2, 3), (3, 0), (0, 1)]
    res['C4-alt+doubled'] = analyse("C4 alternating + doubled edge", 4, C4d, 0, 2, 1, 3)

    # C6 alternating-ish
    C6 = [(0, 1), (1, 2), (2, 3), (3, 4), (4, 5), (5, 0)]
    res['C6-alt'] = analyse("C6 terminals (0,3)/(1,4)", 6, C6, 0, 3, 1, 4)

    # K4 full, opposite pair of terminals
    K4 = [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)]
    res['K4-alt'] = analyse("K4 alternating (0,2)/(1,3)", 4, K4, 0, 2, 1, 3)

    print("\n" + "=" * 84, flush=True)
    print("SUMMARY:", flush=True)
    for k, v in res.items():
        print("   %-22s discriminant induction survives: %s" % (k, v), flush=True)
    json.dump({k: bool(v) for k, v in res.items()},
              open('research/r1215c_exception.json', 'w'), indent=1)
    print("wrote research/r1215c_exception.json", flush=True)


if __name__ == '__main__':
    main()
