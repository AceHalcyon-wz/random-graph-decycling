"""
R1240 : IS THE ARBOREAL GAS A FERROMAGNETIC (FKG) MEASURE IN THE
        CARDINALITY-VARIABLE (GRAND CANONICAL) ENSEMBLE?

WHY THIS MATTERS (the high-dimensional borrow from the OpenAI/math survey)
-------------------------------------------------------------------------
The OpenAI/math USF paper (family 231) consumes, as an input, the fact that
the USF is a *strongly Rayleigh* process and then concludes via Lemma 6.1 that
Sigma_j |dp_i/dh_j| <= 2 p_i (1-p_i) <= 1/2.  The Rayleigh input is exactly the
BBL 2009 (JAMS 22:521) theorem: bases of a REGULAR MATROID are Rayleigh.
Its engine is the Choe-Oxley-Suri-Yan / Mihail-Vazirani machinery, which needs
(a) matroid bases, and (b) the FOREST DEGREE p_F = 1 (a forest of a graph has
NO cycles, so prod_C |C| over its components is trivially 1).

The project's (L)-core (R1207 = compensation inequality) needs Rayleigh for the
forest polynomial Z_F = sum over FORESTS with weight prod_e w_e.  R1187-A
already recorded that Z_F is NOT real-stable.  This script tests the sharper,
*decisive* question: is the forest law positively associated at all?

THE CLASSICAL CRITERION (Semple-Welsh / Grimmett-Winkler)
---------------------------------------------------------
For a measure mu on 2^E given by mu(S) prop w(S), the FKG lattice condition
(equivalently: positive association / the measure is "ferromagnetic") is

    mu(S) mu(T)  <=  mu(S u T) mu(S ^ T)          for all S,T on the lattice.

Equivalently, for A,B DISJOINT and i,j in E\(A u B), the "Petersen" ratios
    f(z) := Z(z+1_A+1_B) Z(z) - Z(z+1_A) Z(z+1_B) >= 0
for all z.  Writing Z as a polynomial and taking leading/rational forms, the
cleanest hand-checkable criterion for two SINGLE elements e,f is

    D_ef := (d_e Z)(d_f Z) - Z (d_e d_f Z)   <=  0    (for FKG / positive assoc.)

which is EXACTLY the NEGATION of the project's Rayleigh requirement
    Delta_ef = (d_e Z)(d_f Z) - Z d_e d_f Z  >=  0    (Kahn / negative assoc.)

So: the forest polynomial cannot be both.  Delta_ef >= 0 <=> edges are
NEGATIVELY associated <=> the measure is *antiferromagnetic* in the edge-spin
representation.  And the general theory (Semple-Welsh, Holley, Preston) says
the FKG lattice condition requires a "positive" (attractive) interaction.

HYPOTHESIS TO TEST: Z_F is NOT a positive-association (FKG) polynomial, i.e.
Delta_ef = Z10*Z01 - Z00*Z11 takes BOTH SIGNS over the positive orthant for
some graph -- equivalently Z_F is not a "ferromagnetic" edge model.  If so,
EVERY FKG-based machine (FKG, BK/Reimer, Holley, monotone coupling) is
STRUCTURALLY unable to prove the (L)-core, matching the R1208-B no-go.
"""
import itertools, json
import numpy as np
import sympy as sp
import networkx as nx

sys_rec = 100000


# ------------------------------------------------------------------ forests
def is_forest(nv, edges, idx):
    par = list(range(nv))
    def f(x):
        while par[x] != x:
            par[x] = par[par[x]]; x = par[x]
        return x
    for i in idx:
        a, b = edges[i]; ra, rb = f(a), f(b)
        if ra == rb:
            return False
        par[ra] = rb
    return True


def Zpoly(nv, edges, sym='w'):
    m = len(edges)
    w = sp.symbols('%s0:%d' % (sym, m))
    Z = sp.Integer(0)
    for k in range(m + 1):
        for S in itertools.combinations(range(m), k):
            if is_forest(nv, edges, S):
                t = sp.Integer(1)
                for i in S:
                    t *= w[i]
                Z += t
    return w, sp.expand(Z)


def delta_of(w, Z, e, f):
    return sp.expand(sp.diff(Z, w[e]) * sp.diff(Z, w[f]) - Z * sp.diff(Z, w[e], w[f]))


# ------------------------------------------------------------------ graphs
GRAPHS = {
    'K2 (single edge)':       (2, [(0, 1)]),
    'P3 (path 2 edges)':      (3, [(0, 1), (1, 2)]),
    'P4 (path 3 edges)':      (4, [(0, 1), (1, 2), (2, 3)]),
    'C3 (triangle)':          (3, [(0, 1), (1, 2), (2, 0)]),
    'C4':                     (4, [(0, 1), (1, 2), (2, 3), (3, 0)]),
    'C5':                     (5, [(0, 1), (1, 2), (2, 3), (3, 4), (4, 0)]),
    'K4':                     (4, [(0,1),(0,2),(0,3),(1,2),(1,3),(2,3)]),
    'K4+pendant':             (5, [(0,1),(0,2),(0,3),(1,2),(1,3),(2,3),(3,4)]),
    'theta(1,2,2)':           (4, [(0,1),(1,2),(2,3),(0,3),(0,2)]),
    'K2,3':                   (5, [(0,2),(0,3),(0,4),(1,2),(1,3),(1,4)]),
    'diamond (K4-e)':         (4, [(0,1),(0,2),(1,2),(1,3),(2,3)]),
    'two triangles @ edge':   (5, [(0,1),(1,2),(2,0),(0,3),(3,4),(4,0)]),
    'two K4 glued @ edge':    (6, [(0,1),(0,2),(0,3),(1,2),(1,3),(2,3),
                                   (0,4),(0,5),(1,4),(1,5),(4,5)]),
}


def sign_analysis(name, nv, edges, npts=6000, seed=3):
    w, Z = Zpoly(nv, edges)
    m = len(w)
    rec = {'name': name, 'nv': nv, 'm': m, 'pairs': {}}
    rng = np.random.default_rng(seed)
    for e, f in itertools.combinations(range(m), 2):
        D = delta_of(w, Z, e, f)
        if D.is_zero:
            continue
        fn = sp.lambdify(w, D, 'numpy')
        mn, mx = float('inf'), float('-inf')
        for _ in range(npts):
            th = rng.uniform(-6, 6, m)
            ww = np.exp(th)
            try:
                v = float(fn(*ww))
            except Exception:
                continue
            if not np.isfinite(v):
                continue
            mn = min(mn, v); mx = max(mx, v)
        # exact test at the all-equal point w=1
        v1 = float(D.subs({wi: 1 for wi in w}))
        rec['pairs']['%d-%d' % (e, f)] = {
            'min': mn, 'max': mx,
            'both_signs': (mn < -1e-9 and mx > 1e-9),
            'at_w1': v1,
            'neg_at_w1': v1 < -1e-12,
        }
    rec['any_both_signs'] = any(p['both_signs'] for p in rec['pairs'].values())
    rec['any_neg_at_w1'] = any(p['neg_at_w1'] for p in rec['pairs'].values())
    return rec


def main():
    print("=" * 78)
    print("R1240  Delta_ef = (d_e Z)(d_f Z) - Z d_e d_f Z  for the FOREST polynomial")
    print("       Delta >= 0  <=>  Kahn / NEGATIVE association (what (L) NEEDS)")
    print("       Delta <= 0  <=>  FKG / POSITIVE association (ferromagnetic)")
    print("       Both signs  ==>  neither FKG nor NA machine applies")
    print("=" * 78)
    out = {}
    print("\n%-24s %-5s %-8s %-10s %-9s %-9s" %
          ("graph", "m", "#pairs", "w=1 sign", "min D", "max D"))
    print("-" * 78)
    for name, (nv, edges) in GRAPHS.items():
        r = sign_analysis(name, nv, edges)
        ps = r['pairs']
        if not ps:
            print("%-24s %-5d %-8d  (all Delta identically 0)" % (name, r['m'], 0))
        else:
            w1 = set(p['at_w1'] for p in ps.values())
            w1s = ("all>0" if all(v > 1e-12 for v in w1) else
                   "all<0" if all(v < -1e-12 for v in w1) else "MIXED")
            mn = min(p['min'] for p in ps.values())
            mx = max(p['max'] for p in ps.values())
            print("%-24s %-5d %-8d %-10s %+9.4e %+9.4e%s" %
                  (name, r['m'], len(ps), w1s, mn, mx,
                   "   <== BOTH SIGNS" if r['any_both_signs'] else ""))
        out[name] = r

    print("\n" + "=" * 78)
    print("EXACT rational test at the UNIFORM point w=1 (all edge weights equal):")
    print("This is precisely the SUBCRITICAL regime of the arboreal gas")
    print("(uniform forest measure = the t->1 slice of the project's uniform gauge).")
    print("=" * 78)
    for name, (nv, edges) in [('K4', GRAPHS['K4']), ('diamond', GRAPHS['diamond (K4-e)']),
                              ('C4', GRAPHS['C4']), ('theta(1,2,2)', GRAPHS['theta(1,2,2)'])]:
        w, Z = Zpoly(nv, edges)
        print("\n  %s :  Z = %s" % (name, Z))
        for e, f in itertools.combinations(range(len(w)), 2):
            D = delta_of(w, Z, e, f)
            if D.is_zero:
                continue
            v1 = sp.simplify(D.subs({wi: 1 for wi in w}))
            print("     e=%s f=%s :  Delta(w=1) = %s" %
                  (edges[e], edges[f], v1))

    with open('research/r1240_ferromagnetic_criterion.json', 'w') as fh:
        json.dump(out, fh, indent=1, default=str)
    n_both = sum(1 for r in out.values() if r['any_both_signs'])
    print("\n% summary: %d/%d graphs show BOTH SIGNS in Delta_ef" % (n_both, len(out)))
    print("wrote research/r1240_ferromagnetic_criterion.json")


if __name__ == '__main__':
    main()
