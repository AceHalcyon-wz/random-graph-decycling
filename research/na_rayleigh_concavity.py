"""
R1214: is ln Z_G CONCAVE on the positive orthant?

  Z_G(w) = sum_{F forest} prod_{e in F} w_e   (multiaffine)
  d_e d_f ln Z = [ (d_e Z)(d_f Z) - Z d_e d_f Z ] / Z^2 = Delta_ef / Z^2
  d_e^2 ln Z = -(d_e Z)^2/Z^2   (multiaffine => d_e^2 Z = 0)

So with the symmetric matrix  D  defined by
     D_ee = (d_e Z)^2 ,   D_ef = Delta_ef = Z10*Z01 - Z00*Z11 ,
we have   Hess(ln Z) = -D / Z^2  and hence

     ln Z_G concave on R^m_{>0}   <=>   D(w) is PSD for all w>0
                                  ==>  Delta_ef >= 0  (Rayleigh = the (L)-core)

The rooted/determinantal analogue ln det(diag(lam)+L(w)) IS concave (classical;
= R1213-A via Garding), so this asks whether concavity survives dropping the
prod_C |C| tilt.  If D is PSD everywhere, the (L)-core becomes a corollary of a
single convexity statement -- and convexity/log-concavity of matroid generating
polynomials is exactly the Lorentzian / Hodge-Riemann (Branden-Huh, AHK) machine.
"""
import itertools, sys, json
import numpy as np
import sympy as sp
import networkx as nx

sys.setrecursionlimit(100000)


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


def Zpoly(nv, edges):
    m = len(edges)
    w = sp.symbols('w0:%d' % m)
    Z = sp.Integer(0)
    for F in forests_on(nv, edges, list(range(m))):
        t = sp.Integer(1)
        for i in F:
            t *= w[i]
        Z += t
    return w, sp.expand(Z)


def Dmatrix(w, Z):
    m = len(w)
    d1 = [sp.expand(sp.diff(Z, w[i])) for i in range(m)]
    D = sp.zeros(m, m)
    for i in range(m):
        D[i, i] = sp.expand(d1[i] ** 2)
        for j in range(i + 1, m):
            q = sp.expand(d1[i] * d1[j] - Z * sp.diff(Z, w[i], w[j]))
            D[i, j] = q
            D[j, i] = q
    return D


def min_eig_report(nv, edges, label, npts=400, seed=1):
    w, Z = Zpoly(nv, edges)
    m = len(w)
    D = Dmatrix(w, Z)
    entries = [[sp.lambdify(w, D[i, j], 'numpy') for j in range(m)] for i in range(m)]
    rng = np.random.default_rng(seed)
    worst = float('inf'); worst_pt = None
    for _ in range(npts):
        # wide log-uniform weights
        th = rng.uniform(-4, 4, m)
        ww = np.exp(th)
        M = np.empty((m, m))
        for i in range(m):
            for j in range(m):
                M[i, j] = float(entries[i][j](*ww))
        try:
            ev = np.linalg.eigvalsh((M + M.T) / 2.0)
        except np.linalg.LinAlgError:
            continue
        if ev.min() < worst:
            worst = float(ev.min()); worst_pt = ww
    print("  %-22s m=%2d  min eigenvalue of D over %d random w>0 : %+.6e"
          % (label, m, npts, worst), flush=True)
    if worst_pt is not None and worst < 1e-6:
        print("       at w =", np.array2string(worst_pt, precision=4), flush=True)
    return worst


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
    res = {}
    print("=" * 78, flush=True)
    print("R1214  D(w) PSD  <=>  ln Z_G concave  ==>  Rayleigh (the (L)-core)", flush=True)
    print("=" * 78, flush=True)
    print("\n[1] named graphs", flush=True)
    named = [("path P5", 5, [(0,1),(1,2),(2,3),(3,4)]),
             ("star S5", 5, [(0,1),(0,2),(0,3),(0,4)]),
             ("triangle", 3, [(0,1),(1,2),(2,0)]),
             ("C4", 4, [(0,1),(1,2),(2,3),(3,0)]),
             ("C5", 5, [(0,1),(1,2),(2,3),(3,4),(4,0)]),
             ("C6", 6, [(0,1),(1,2),(2,3),(3,4),(4,5),(5,0)]),
             ("K4", 4, [(0,1),(0,2),(0,3),(1,2),(1,3),(2,3)]),
             ("K2,3", 5, [(0,2),(0,3),(0,4),(1,2),(1,3),(1,4)]),
             ("paw", 4, [(0,1),(1,2),(2,0),(2,3)]),
             ("theta", 6, [(0,1),(0,2),(1,3),(2,3),(0,3),(1,2)])]
    for lab, nv, edges in named:
        res[lab] = min_eig_report(nv, edges, lab, npts=350)

    print("\n[2] all unlabeled connected graphs nv=4 (6 graphs), nv=5 (21 graphs)", flush=True)
    worst_all = float('inf'); wlab = None
    for nv in (4, 5):
        for gi, edges in enumerate(unlabeled_connected(nv)):
            v = min_eig_report(nv, edges, "nv%d g%02d" % (nv, gi), npts=160)
            if v < worst_all:
                worst_all = v; wlab = "nv%d g%02d" % (nv, gi)
    print("\n  worst over the whole nv<=5 family: %+.6e  (%s)" % (worst_all, wlab), flush=True)
    res['worst_family'] = worst_all
    with open('research/r1214_concavity.json', 'w') as fh:
        json.dump({k: float(v) for k, v in res.items()}, fh, indent=1)
    print("  wrote research/r1214_concavity.json", flush=True)


if __name__ == '__main__':
    main()
