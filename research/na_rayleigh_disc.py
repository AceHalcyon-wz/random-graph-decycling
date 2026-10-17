"""
R1215 : the CORRECT inductive invariant for Rayleigh along deletion-contraction.

For a graph G and three distinct edges e,f,g, the Rayleigh difference is at most
quadratic in w_g, and deletion-contraction in g gives EXACTLY

    Delta_ef(G)  =  Delta_0  +  w_g * Psi  +  w_g^2 * Delta_1
    Delta_0 = Delta_ef(G \ g)      (coefficient of w_g^0)
    Delta_1 = Delta_ef(G / g)      (coefficient of w_g^2)
    Psi     = B1*C0 + B0*C1 - A1*D0 - A0*D1   (the "mixing term", GAP-44)

GAP-44 declared induction dead because Psi has NEGATIVE COEFFICIENTS.
That is the wrong test:  a + b x + c x^2 >= 0 for all x>0 with a,c >= 0 holds iff
b >= -2 sqrt(ac).  So the correct inductive hypothesis is the DISCRIMINANT bound

    (DISC)      Psi^2  <=  4 * Delta_0 * Delta_1        (only needed when Psi<0)

This file tests (DISC) exactly/numerically.  If (DISC) holds in general then
Rayleigh follows by induction on |E| with base |E|<=2 -- a completely different
(and live) route than GAP-44's dead one.
"""
import itertools, sys, json, random
import numpy as np
import sympy as sp
import networkx as nx

sys.setrecursionlimit(100000)


def forests_on(nv, edges, idxs):
    out = []
    for k in range(len(idxs) + 1):
        for S in itertools.combinations(idxs, k):
            p = list(range(nv))
            def find(x):
                while p[x] != x:
                    p[x] = p[p[x]]; x = p[x]
                return x
            ok = True
            for i in S:
                a, b = edges[i]; ra, rb = find(a), find(b)
                if ra == rb:
                    ok = False; break
                p[ra] = rb
            if ok:
                out.append(frozenset(S))
    return out


def delta_poly(nv, edges, ie, iff):
    """exact Delta_ef as a sympy poly in ALL edge weights."""
    m = len(edges)
    w = sp.symbols('w0:%d' % m)
    Z = {(0, 0): sp.Integer(0), (0, 1): sp.Integer(0),
         (1, 0): sp.Integer(0), (1, 1): sp.Integer(0)}
    for F in forests_on(nv, edges, list(range(m))):
        se = 1 if ie in F else 0
        sf = 1 if iff in F else 0
        t = sp.Integer(1)
        for i in F:
            if i != ie and i != iff:
                t *= w[i]
        Z[(se, sf)] += t
    return w, sp.expand(Z[(1, 0)] * Z[(0, 1)] - Z[(0, 0)] * Z[(1, 1)])


def split_wg(D, wg):
    """return (Delta0, Psi, Delta1) = coefficients of wg^0, wg^1, wg^2."""
    d0 = D.subs(wg, 0)
    d1 = sp.expand(sp.diff(D, wg, 2)) / 2
    psi = sp.expand(sp.diff(D, wg).subs(wg, 0))
    return sp.expand(d0), sp.expand(psi), sp.expand(sp.simplify(d1))


def make_ev(P, w):
    P = sp.Poly(sp.expand(P), *w)
    dd = P.as_dict()
    if not dd:
        return None
    mons = np.array(list(dd.keys()), dtype=np.int64).reshape(len(dd), len(w))
    co = np.array([float(v) for v in dd.values()])
    def ev(th):
        th = np.clip(th, -20, 20)
        ex = mons @ th
        if ex.max() > 600:
            return np.inf * (1 if co[np.argmax(ex)] > 0 else -1)
        return float(co @ np.exp(ex))
    return ev


def test_disc(nv, edges, ie, iff, ig, label, npts=300, seed=1, verbose=True):
    w, D = delta_poly(nv, edges, ie, iff)
    d0, psi, d1 = split_wg(D, w[ig])
    e0, ep, e1 = make_ev(d0, w), make_ev(psi, w), make_ev(d1, w)
    rng = np.random.default_rng(seed)
    worst = np.inf; worst_pt = None; nbad = 0; npsi_neg = 0
    for _ in range(npts):
        th = rng.uniform(-3, 3, len(w))
        if e0 is None or e1 is None:
            break
        v0, vp, v1 = e0(th), ep(th), e1(th)
        if not (np.isfinite(v0) and np.isfinite(vp) and np.isfinite(v1)):
            continue
        if vp < 0:
            npsi_neg += 1
        # discriminant slack:  4*d0*d1 - psi^2   (need >= 0 whenever psi<0)
        slack = 4.0 * v0 * v1 - vp * vp
        if slack < worst:
            worst = slack; worst_pt = np.exp(th)
        if slack < -1e-6 * max(1.0, abs(v0 * v1)):
            nbad += 1
    # also: is the quadratic a + b x + c x^2 ever negative?  direct check
    worstq = np.inf
    for _ in range(npts):
        th = rng.uniform(-3, 3, len(w))
        if e0 is None:
            break
        v0, vp, v1 = e0(th), ep(th), e1(th)
        if not (np.isfinite(v0) and np.isfinite(vp) and np.isfinite(v1)):
            continue
        for x in [1e-3, 1e-2, 0.1, 0.3, 1.0, 3.0, 10.0, 100.0, 1000.0]:
            q = v0 + x * vp + x * x * v1
            if q < worstq:
                worstq = q
    if verbose:
        print("  %-16s psi has neg coeffs:%-5s  psi<0 at %3d/%3d pts | "
              "min(4*d0*d1-psi^2)=%+.4e | min over x>0 of the quadratic=%+.4e"
              % (label, (min(sp.Poly(psi, *w).coeffs()) < 0) if psi != 0 else 'psi=0',
                 npsi_neg, npts, worst, worstq), flush=True)
    return dict(label=label, disc_violations=nbad, min_disc_slack=float(worst),
                min_quadratic=float(worstq),
                psi_coeff_negative=bool(psi != 0 and min(sp.Poly(psi, *w).coeffs()) < 0))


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
    res = []
    print("=" * 96, flush=True)
    print("R1215  discriminant induction:  Delta(G) = D0 + wg*Psi + wg^2*D1 ;  need Psi >= -2 sqrt(D0 D1)",
          flush=True)
    print("=" * 96, flush=True)
    named = [("triangle", 3, [(0,1),(1,2),(2,0)], 0, 1, 2),
             ("C4", 4, [(0,1),(1,2),(2,3),(3,0)], 0, 2, 1),
             ("K4 opp", 4, [(0,1),(0,2),(0,3),(1,2),(1,3),(2,3)], 0, 5, 1),
             ("K4 opp g=adj", 4, [(0,1),(0,2),(0,3),(1,2),(1,3),(2,3)], 0, 5, 2),
             ("C5", 5, [(0,1),(1,2),(2,3),(3,4),(4,0)], 0, 2, 3),
             ("C6", 6, [(0,1),(1,2),(2,3),(3,4),(4,5),(5,0)], 0, 3, 1),
             ("K5", 5, [(i,j) for i in range(5) for j in range(i+1,5)], 0, 9, 3),
             ("K2,3", 5, [(0,2),(0,3),(0,4),(1,2),(1,3),(1,4)], 0, 5, 2),
             ("W4", 4, [(0,1),(0,2),(0,3),(1,2),(2,3),(3,1)], 0, 3, 4)]
    print("\n[1] named graphs", flush=True)
    for lab, nv, edges, ie, iff, ig in named:
        res.append(test_disc(nv, edges, ie, iff, ig, lab, npts=300))

    print("\n[2] all unlabeled connected nv=4,5 : every triple (e,f,g)", flush=True)
    tot = 0; bad = 0; qbad = 0; psineg = 0
    worst = np.inf; wlab = None
    for nv in (4, 5):
        for gi, edges in enumerate(unlabeled_connected(nv)):
            m = len(edges)
            if m < 3:
                continue
            for ie, iff in itertools.combinations(range(m), 2):
                for ig in range(m):
                    if ig in (ie, iff):
                        continue
                    tot += 1
                    r = test_disc(nv, edges, ie, iff, ig, "nv%dg%d" % (nv, gi),
                                  npts=90, seed=tot, verbose=False)
                    if r['disc_violations']:
                        bad += 1
                    if r['min_quadratic'] < -1e-8:
                        qbad += 1
                    if r['psi_coeff_negative']:
                        psineg += 1
                    if r['min_disc_slack'] < worst:
                        worst = r['min_disc_slack']; wlab = "nv%d g%d (%d,%d,%d)" % (nv, gi, ie, iff, ig)
        print("   nv=%d cumulative triples=%d  (DISC)-violations=%d  quadratic-negative=%d  "
              "psi-with-negative-coeffs=%d  worst slack=%.4e (%s)"
              % (nv, tot, bad, qbad, psineg, worst, wlab), flush=True)

    out = dict(named=res, triples=tot, disc_violations=bad,
               quadratic_negative=qbad, psi_coeff_negative=psineg,
               worst_slack=float(worst), worst_label=wlab)
    with open('research/r1215_disc.json', 'w') as fh:
        json.dump(out, fh, indent=1, default=str)
    print("\nSUMMARY triples=%d  (DISC) violations=%d  quadratic-negative=%d  "
          "psi coeff-negative=%d" % (tot, bad, qbad, psineg), flush=True)
    print("worst discriminant slack = %.6e (%s)" % (worst, wlab), flush=True)
    print("wrote research/r1215_disc.json", flush=True)


if __name__ == '__main__':
    main()
