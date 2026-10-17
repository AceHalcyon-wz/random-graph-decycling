"""
R1212-E : the SHARP form of the (L)-core.

Exact identities derived by hand and verified here (sympy, symbolic, exact):

  H = G - e - f,  e = (u,v),  f = (r,s),  mu = forest measure on H with weights w
  X = [u<->v in F],  Y = [r<->s in F]
  D    = not X and not Y
  CROSS = D and "adding BOTH ghosts creates a cycle"
        = { F in D : exactly one of r,s lies in C_u and the other in C_v }
        (C_x = the F-component of x)
  BAD  = D \ CROSS  ==  {F : F+e+f still acyclic}   ->  Z_11 = Z*mu(BAD)

  (1)  Z_10 = Z*mu(not X) = Z_Xo + Z_D      Z_01 = Z_Yo + Z_D      Z_00 = Z
  (2)  Z_D = Z_CROSS + Z_11                  (partition of D)
  (3)  Cov(X,Y) = mu(XY)*mu(D) - mu(Xo)*mu(Yo)
       ==> Z^2 Cov = Z_XY*Z_D - Z_Xo*Z_Yo
  (4)  Delta_ef = Z*Z_CROSS - (Z_XY*Z_D - Z_Xo*Z_Yo)
       ==> Delta >= 0  <=>  Cov(X,Y) <= mu(CROSS)

NEW TARGET (strictly stronger than (4), and with *disjoint* source classes):
  (S)   Z_XY * Z_D  <=  Z * Z_CROSS
which is exactly the existence of a weight-preserving injection
        XY x D  ->  CROSS x All
(S) => (4) because Z_Xo*Z_Yo >= 0.

This file decides (S) coefficientwise and valuewise on a graph family.
NOTE the doc's older claim "(L) <= ALR Conj 7.1 (Cov >= 0)" is WRONG IN SIGN:
Cov >= 0 is the *negative* term of (4).  What is needed is Cov <= mu(CROSS).
"""
import itertools, json, sys
import numpy as np
import sympy as sp
import networkx as nx
from scipy.optimize import minimize

sys.setrecursionlimit(100000)


def comp_map(nv, F, edges):
    p = list(range(nv))
    def f(x):
        while p[x] != x:
            p[x] = p[p[x]]; x = p[x]
        return x
    for i in F:
        a, b = edges[i]; p[f(a)] = f(b)
    return [f(v) for v in range(nv)]


def forests_on(nv, edges, idxs):
    out = []
    for k in range(len(idxs) + 1):
        for S in itertools.combinations(idxs, k):
            p = list(range(nv))
            def f(x):
                while p[x] != x:
                    p[x] = p[p[x]]; x = p[x]
                return x
            ok = True
            for i in S:
                a, b = edges[i]; ra, rb = f(a), f(b)
                if ra == rb:
                    ok = False; break
                p[ra] = rb
            if ok:
                out.append(frozenset(S))
    return out


def classes(nv, edges, ie, iff):
    """returns (sym, dict of exact polynomials Z, Z_XY, Z_Xo, Z_Yo, Z_D, Z_C, Z_11)"""
    u, v = edges[ie]; r, s = edges[iff]
    rest = [i for i in range(len(edges)) if i not in (ie, iff)]
    sym = sp.symbols('x0:%d' % len(rest))
    pos = {j: k for k, j in enumerate(rest)}
    FH = forests_on(nv, edges, rest)

    def mono(F):
        t = sp.Integer(1)
        for j in F:
            t *= sym[pos[j]]
        return t

    Z = ZXY = ZXo = ZYo = ZD = ZC = Z11 = sp.Integer(0)
    for F in FH:
        cm = comp_map(nv, F, edges)
        X = (cm[u] == cm[v]); Y = (cm[r] == cm[s])
        t = mono(F)
        Z += t
        if X and Y:
            ZXY += t
        elif X:
            ZXo += t
        elif Y:
            ZYo += t
        else:
            ZD += t
            # crossing?  add e then f creates a cycle  <=>  r,s in different
            # members of {C_u, C_v}
            cross = ((cm[r] == cm[u] and cm[s] == cm[v]) or
                     (cm[r] == cm[v] and cm[s] == cm[u]))
            if cross:
                ZC += t
            else:
                Z11 += t
    return sym, dict(Z=sp.expand(Z), ZXY=sp.expand(ZXY), ZXo=sp.expand(ZXo),
                     ZYo=sp.expand(ZYo), ZD=sp.expand(ZD), ZC=sp.expand(ZC),
                     Z11=sp.expand(Z11))


def check(nv, edges, ie, iff, label, report=None):
    sym, C = classes(nv, edges, ie, iff)
    # identity (4): Delta = Z*ZC - (ZXY*ZD - ZXo*ZYo)
    Delta_from_corners = None
    ident = sp.expand(C['Z'] * C['ZC'] - (C['ZXY'] * C['ZD'] - C['ZXo'] * C['ZYo'])
                      - (C['ZXo'] + C['ZD']) * (C['ZYo'] + C['ZD'])
                      + C['Z'] * C['Z11'])
    # partition identity Z = ZXY+ZXo+ZYo+ZD ; ZD = ZC+Z11
    part = sp.expand(C['Z'] - C['ZXY'] - C['ZXo'] - C['ZYo'] - C['ZD'])
    part2 = sp.expand(C['ZD'] - C['ZC'] - C['Z11'])
    # target (S)
    S = sp.expand(C['Z'] * C['ZC'] - C['ZXY'] * C['ZD'])
    ok_idents = (ident == 0 and part == 0 and part2 == 0)
    if S == 0:
        sc, minc = 'S==0 (equality)', sp.Integer(0)
    else:
        cs = sp.Poly(S, *sym).coeffs()
        minc = min(cs)
        sc = 'COEFF-PROVED' if minc >= 0 else 'coeff-neg(%d)' % sum(1 for c in cs if c < 0)
    # value level for (S)
    violS = None
    if minc < 0:
        n = len(sym)
        mons = np.array(list(sp.Poly(S, *sym).as_dict().keys()), dtype=np.int64).reshape(-1, n)
        co = np.array([float(v) for v in sp.Poly(S, *sym).as_dict().values()])
        def ev(th):
            thc = np.clip(th, -20, 20)
            ex = mons @ thc
            if ex.max() > 600:
                return 1e300
            return float(co @ np.exp(ex))
        rng = np.random.default_rng(abs(hash(label)) % 10000)
        best = ev(np.zeros(n))
        for _ in range(60):
            rr = minimize(ev, rng.normal(0, 4, n), method='Nelder-Mead',
                          options={'maxiter': 3000, 'xatol': 1e-11, 'fatol': 1e-16})
            if np.isfinite(rr.fun):
                best = min(best, float(rr.fun))
            if best < -1e-8:
                break
        violS = best
    rec = dict(label=label, identities_hold=ok_idents, S_status=sc,
               S_min_coeff=int(minc), S_value_min=(None if violS is None else float(violS)))
    if report is not None:
        report.append(rec)
    return rec


def unlabeled_connected(nv):
    E = list(itertools.combinations(range(nv), 2))
    reps = []; gxs = []
    for mask in range(1 << len(E)):
        edges = [E[i] for i in range(len(E)) if (mask >> i) & 1]
        if len(edges) < nv - 1:
            continue
        G = nx.Graph(); G.add_nodes_from(range(nv)); G.add_edges_from(edges)
        if not nx.is_connected(G):
            continue
        if any(nx.is_isomorphic(G, H) for H in gxs):
            continue
        gxs.append(G); reps.append(edges)
    return reps


def main():
    rep = []
    print("=" * 78, flush=True)
    print("R1212-E  Delta = Z*Z_CROSS - (Z_XY*Z_D - Z_Xo*Z_Yo) ;  target (S): Z_XY*Z_D <= Z*Z_CROSS",
          flush=True)
    print("=" * 78, flush=True)

    named = [("K4 opp", 4, [(0,1),(0,2),(0,3),(1,2),(1,3),(2,3)], 0, 5),
             ("K4 adj", 4, [(0,1),(0,2),(0,3),(1,2),(1,3),(2,3)], 0, 1),
             ("C5", 5, [(0,1),(1,2),(2,3),(3,4),(4,0)], 0, 2),
             ("C6 opp", 6, [(0,1),(1,2),(2,3),(3,4),(4,5),(5,0)], 0, 3),
             ("W4", 4, [(0,1),(0,2),(0,3),(1,2),(2,3),(3,1)], 0, 3),
             ("K5", 5, [(i,j) for i in range(5) for j in range(i+1,5)], 0, 9),
             ("K33", 6, [(i,3+j) for i in range(3) for j in range(3)], 0, 8),
             ("K23", 5, [(0,2),(0,3),(0,4),(1,2),(1,3),(1,4)], 0, 5),
             ("petersen", 10, [(0,1),(1,2),(2,3),(3,4),(4,0),(0,5),(1,6),(2,7),(3,8),(4,9),
                               (5,7),(7,9),(9,6),(6,8),(8,5)], 0, 5)]
    print("\n[1] named graphs", flush=True)
    for lab, nv, edges, ie, iff in named:
        try:
            r = check(nv, edges, ie, iff, lab, rep)
            print("   %-10s identities=%-5s (S): %-16s mincoeff=%-5s valuemin=%s"
                  % (lab, r['identities_hold'], r['S_status'], r['S_min_coeff'],
                     r['S_value_min']), flush=True)
        except Exception as ex:
            print("   %-10s SKIPPED (%s)" % (lab, ex), flush=True)

    print("\n[2] all unlabeled connected graphs nv=4,5 x all edge pairs", flush=True)
    tot = coefp = coefn = valneg = idbad = 0
    worstv = 0.0; wlab = None
    for nv in (4, 5):
        for gi, edges in enumerate(unlabeled_connected(nv)):
            m = len(edges)
            if m < 2:
                continue
            for ie, iff in itertools.combinations(range(m), 2):
                lab = "nv%d_g%d_%d_%d" % (nv, gi, ie, iff)
                r = check(nv, edges, ie, iff, lab, rep)
                tot += 1
                if not r['identities_hold']:
                    idbad += 1
                if r['S_status'] == 'COEFF-PROVED' or r['S_status'].startswith('S==0'):
                    coefp += 1
                else:
                    coefn += 1
                    if r['S_value_min'] is not None:
                        if r['S_value_min'] < worstv:
                            worstv = r['S_value_min']; wlab = lab
                        if r['S_value_min'] < -1e-8:
                            valneg += 1
        print("   nv=%d cumulative: pairs=%d identities_bad=%d (S)coeff-proved=%d "
              "(S)coeff-neg=%d of which value-negative=%d worst=%.4e"
              % (nv, tot, idbad, coefp, coefn, valneg, worstv), flush=True)

    out = dict(total_pairs=tot, identities_bad=idbad, S_coeff_proved=coefp,
               S_coeff_neg=coefn, S_value_neg=valneg, worst_value=worstv,
               worst_label=wlab, records=rep)
    with open('research/r1212e_sharp.json', 'w') as fh:
        json.dump(out, fh, indent=1, default=str)
    print("\nSUMMARY: pairs=%d  identities_bad=%d" % (tot, idbad), flush=True)
    print("  (S) proved coefficientwise : %d" % coefp, flush=True)
    print("  (S) coefficient-negative   : %d   of which VALUE-negative: %d"
          % (coefn, valneg), flush=True)
    print("  worst (S) value            : %.6e  (%s)" % (worstv, wlab), flush=True)
    print("wrote research/r1212e_sharp.json", flush=True)


if __name__ == '__main__':
    main()
