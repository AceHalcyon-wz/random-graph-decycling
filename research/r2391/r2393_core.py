# -*- coding: utf-8 -*-
"""R2393 core utilities.

Exact (sympy / Fraction / full 2^m enumeration) engines for
   (A) 1-oriented site-bond Ztilde_G(lam) = sum_{A} lam^{|A|} M(A);
   (B) Zhou-2013 3-state BP messages + Bethe partition Z_B;
   (C) BP-gauge loop series on the COMPLETE vertex-state space:
       Psi(s) = Z_B * prod_i beta_i(s_i) * prod_(ij) kappa_ij(s_i,s_j)
       with kappa = 1 + eps, eps has vanishing beta-marginals, hence
       LS = Ztilde/Z_B = sum_{Gamma generalized loop} <prod_(ij in Gamma) eps_ij>.

Graph model (Zhou-2013 / R2348-A): vertex state s_i in {EMPTY, ROOT} U N(i).
  EMPTY = deleted; ROOT = retained, no out-edge; j in N(i) = retained with
  its (single) out-edge directed to j.  Edge factor C_ij = `_edge_ok`.
  Single-site weight W_i(EMPTY)=1, W_i(s != EMPTY)=lam   (Ztilde gauge).

Only mpmath high precision is used for BP; all combinatorial counts are exact.
"""
import itertools
import numpy as np
import sympy as sp
import mpmath as mp

EMU, ROOT = -2, -1
LAM = sp.symbols('lam')


# ----------------------------------------------------------------- graphs
def GRAPHS():
    K4 = (4, [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)])
    # Theta(2,2,2) = K_{2,3}: hubs 0,4; mids 1,2,3; 3 internally disjoint
    # length-2 paths 0--*--4.  n=5, m=6, SPQR P-node prototype.
    TH = (5, [(0, 1), (1, 4), (0, 2), (2, 4), (0, 3), (3, 4)])
    return {'K4': K4, 'Theta222': TH}


def adj_of(n, E):
    adj = [[] for _ in range(n)]
    for (i, j) in E:
        adj[i].append(j)
        adj[j].append(i)
    for a in adj:
        a.sort()
    return adj


def state_space(i, adj):
    return [EMU, ROOT] + list(adj[i])


def C_edge(si, sj, i, j):
    """Zhou-2013 edge factor C_ij(A_i,A_j) (cavity.py::_edge_ok), exact int."""
    if si == EMU and sj == EMU:
        return 1
    if si == EMU and sj != EMU and sj != i:
        return 1
    if sj == EMU and si != EMU and si != j:
        return 1
    if si == j and sj != EMU and sj != i:
        return 1
    if sj == i and si != EMU and si != j:
        return 1
    return 0


# ----------------------------------------------------------------- (A)
class DSU:
    __slots__ = ('p', 'sz', 'ee')

    def __init__(self, n):
        self.p = list(range(n))
        self.sz = [1] * n
        self.ee = [0] * n

    def find(self, x):
        while self.p[x] != x:
            x = self.p[x]
        return x

    def union(self, x, y):
        rx, ry = self.find(x), self.find(y)
        if rx == ry:
            self.ee[rx] += 1
            return False
        if self.sz[rx] < self.sz[ry]:
            rx, ry = ry, rx
        self.p[ry] = rx
        self.sz[rx] += self.sz[ry]
        self.ee[rx] += self.ee[ry]
        return True


def M_closed(n, E, A, mode='true'):
    """M(A) via DSU pseudoforest detection + closed formula prod|C| * 2^u.
    mode in {'true','noreweight','tree2','drop_factor2','forest_only'} used
    for the discriminative controls."""
    d = DSU(n)
    for (i, j) in E:
        if (A >> i) & 1 and (A >> j) & 1:
            d.union(i, j)
    comps = {}
    for v in range(n):
        if (A >> v) & 1:
            r = d.find(v)
            if r not in comps:
                comps[r] = (d.sz[r], d.ee[r])
    out = 1
    for r, (sz, ex) in comps.items():
        if ex >= 2:
            return 0
        if ex == 0:
            f = sz if mode != 'tree2' else sz * sz
        else:
            if mode == 'forest_only':
                return 0
            f = 1 if mode == 'drop_factor2' else 2
        if mode == 'noreweight':
            f = 1
        out *= f
    return out


def M_orient(n, E, A):
    """Independent engine: full 2^{|E(G[A])|} orientation enumeration.
    Count orientations of every edge of G[A] with max out-degree <= 1.
    This is exactly the number of legal 1-oriented configurations on A."""
    EA = [(i, j) for (i, j) in E if (A >> i) & 1 and (A >> j) & 1]
    m = len(EA)
    cnt = 0
    for mask in range(1 << m):
        out = {}
        ok = True
        for t, (i, j) in enumerate(EA):
            tail = i if not ((mask >> t) & 1) else j
            out[tail] = out.get(tail, 0) + 1
            if out[tail] > 1:
                ok = False
                break
        if ok:
            cnt += 1
    return cnt


def coeffs_E1(n, E, mode='true'):
    c = [0] * (n + 1)
    for A in range(1 << n):
        M = M_closed(n, E, A, mode)
        if M:
            c[bin(A).count('1')] += M
    return c


def coeffs_E2(n, E):
    c = [0] * (n + 1)
    for A in range(1 << n):
        M = M_orient(n, E, A)
        if M:
            c[bin(A).count('1')] += M
    return c


def coeffs_E3(n, E):
    """Independent engine: full product-state enumeration of the Zhou model."""
    adj = adj_of(n, E)
    S = [state_space(i, adj) for i in range(n)]
    c = [0] * (n + 1)
    for combo in itertools.product(*S):
        if all(C_edge(combo[i], combo[j], i, j) for (i, j) in E):
            c[sum(1 for s in combo if s != EMU)] += 1
    return c


def poly_from_coeffs(c):
    return sp.Poly(sum(sp.Integer(x) * LAM ** k for k, x in enumerate(c)), LAM)


# ----------------------------------------------------------------- (B) 3-state BP
def bp_3state(adj, lam, seed=0, dps=60, iters=6000, damp=0.4):
    """Zhou-2013 3-state (q0,qR,qX) loopy BP, mpmath high precision.
    w0 = mu = 1/lam (Z(beta) gauge).  Messages normalization-invariant
    between Z(beta) and Ztilde(lam) gauges."""
    mp.mp.dps = dps
    mu = mp.mpf(1) / mp.mpf(lam)
    n = len(adj)
    rng = np.random.default_rng(seed)
    keys = [(i, j) for i in range(n) for j in adj[i]]
    msg = {}
    for key in keys:
        a = mp.mpf(rng.uniform(0.05, 0.9))
        b = mp.mpf(rng.uniform(0.05, 0.9))
        c = mp.mpf(rng.uniform(0.05, 0.9))
        s = a + b + c
        msg[key] = (a / s, b / s, c / s)

    def update(i, j):
        ins = [k for k in adj[i] if k != j]
        w0 = mu
        if not ins:
            Z = w0 + mp.mpf(1)
            return (w0 / Z, mp.mpf(1) / Z, mp.mpf(0))
        Q = [msg[(k, i)][0] + msg[(k, i)][1] for k in ins]
        prodQ = mp.mpf(1)
        for q in Q:
            prodQ *= q
        wR = prodQ
        ss = mp.mpf(0)
        for t, k in enumerate(ins):
            ss += (1 - msg[(k, i)][0]) / Q[t]
        wX = wR * ss
        Z = w0 + wR + wX
        return (w0 / Z, wR / Z, wX / Z)

    tol = mp.mpf('1e-' + str(dps - 12))
    for it in range(iters):
        new = {k: update(*k) for k in keys}
        diff = max(max(abs(new[k][t] - msg[k][t]) for t in range(3)) for k in keys)
        for k in keys:
            msg[k] = tuple(damp * new[k][t] + (1 - damp) * msg[k][t] for t in range(3))
        if diff < tol:
            break
    return msg, it + 1, diff


def bethe_logZB_3state(adj, lam, msg):
    mp.mp.dps = mp.mp.dps
    mu = mp.mpf(1) / mp.mpf(lam)
    n = len(adj)
    logZ = mp.mpf(0)
    for i in range(n):
        ins = adj[i]
        Q = [msg[(k, i)][0] + msg[(k, i)][1] for k in ins]
        prodQ = mp.mpf(1)
        for q in Q:
            prodQ *= q
        ss = mp.mpf(0)
        for t, k in enumerate(ins):
            ss += (1 - msg[(k, i)][0]) / Q[t]
        z = mu + prodQ * (1 + ss)
        logZ += mp.log(z)
    for i in range(n):
        for j in adj[i]:
            if i < j:
                qi, qj = msg[(i, j)], msg[(j, i)]
                zij = (qi[0] * qj[0]
                       + (1 - qi[0]) * (qj[0] + qj[1])
                       + (1 - qj[0]) * (qi[0] + qi[1]))
                logZ -= mp.log(zij)
    return logZ


# ----------------------------------------------------------------- (C) complete-state BP gauge
def bp_complete(adj, lam, seed=0, dps=60, iters=8000, damp=0.5):
    """BP on the full state space S_i = {EMPTY,ROOT} U N(i)."""
    mp.mp.dps = dps
    n = len(adj)
    S = [state_space(i, adj) for i in range(n)]
    idx = [{s: k for k, s in enumerate(S[i])} for i in range(n)]
    Lm, One = mp.mpf(lam), mp.mpf(1)
    rng = np.random.default_rng(seed)
    keys = [(i, j) for i in range(n) for j in adj[i]]
    msg = {}
    for key in keys:
        w = [mp.mpf(rng.uniform(0.5, 1.5)) for _ in S[key[0]]]
        s = sum(w)
        msg[key] = [x / s for x in w]

    def mf(k, i, s):
        tot = mp.mpf(0)
        mk = msg[(k, i)]
        for t, v in zip(S[k], mk):
            if C_edge(s, t, i, k):
                tot += v
        return tot

    def update(i, j):
        ins = [k for k in adj[i] if k != j]
        w = []
        for s in S[i]:
            val = One if s == EMU else Lm
            for k in ins:
                val *= mf(k, i, s)
            w.append(val)
        Z = sum(w)
        return [x / Z for x in w]

    tol = mp.mpf('1e-' + str(dps - 12))
    for it in range(iters):
        new = {k: update(*k) for k in keys}
        diff = max(max(abs(new[k][t] - msg[k][t]) for t in range(len(msg[k])))
                   for k in keys)
        for k in keys:
            msg[k] = [damp * new[k][t] + (1 - damp) * msg[k][t]
                      for t in range(len(msg[k]))]
        if diff < tol:
            break
    return S, idx, msg, it + 1, diff


def gauge(adj, E, lam, S, idx, msg, dps=60):
    """Build beta_i, kappa_ij=1+eps_ij, Z_B, and the exact BP-gauge identity."""
    mp.mp.dps = dps
    n = len(adj)
    Lm, One = mp.mpf(lam), mp.mpf(1)

    def mf(k, i, s):
        tot = mp.mpf(0)
        for t, v in zip(S[k], msg[(k, i)]):
            if C_edge(s, t, i, k):
                tot += v
        return tot

    def W(s):
        return One if s == EMU else Lm

    def nu(i, j, s):
        val = W(s)
        for k in adj[i]:
            if k != j:
                val *= mf(k, i, s)
        return val

    z = [None] * n
    beta = [None] * n
    for i in range(n):
        w = []
        for s in S[i]:
            val = W(s)
            for k in adj[i]:
                val *= mf(k, i, s)
            w.append(val)
        z[i] = sum(w)
        beta[i] = [x / z[i] for x in w]

    zij = {}
    Zc = {}
    for i in range(n):
        for j in adj[i]:
            zij[(i, j)] = sum(msg[(i, j)][idx[i][s]] * mf(j, i, s) for s in S[i])
            Zc[(i, j)] = sum(nu(i, j, s) for s in S[i])

    # consistency z_i / Zc_{i->j} == zij_{ij}
    cons = max(abs(z[i] / Zc[(i, j)] - zij[(i, j)])
               for i in range(n) for j in adj[i])

    kap = {}
    eps = {}
    for (i, j) in E:
        M = []
        Me = []
        for s in S[i]:
            row, rowe = [], []
            mjs = mf(j, i, s)
            for t in S[j]:
                mit = mf(i, j, t)
                k = C_edge(s, t, i, j) * zij[(i, j)] / (mjs * mit) if (mjs != 0 and mit != 0) else mp.mpf(0)
                row.append(k)
                rowe.append(k - 1)
            M.append(row)
            Me.append(rowe)
        kap[(i, j)] = M
        eps[(i, j)] = Me

    logZB = sum(mp.log(z[i]) for i in range(n)) - sum(
        mp.log(zij[(i, j)]) for i in range(n) for j in adj[i] if i < j)
    ZB = mp.e ** logZB
    return dict(beta=beta, z=z, zij=zij, Zc=Zc, kap=kap, eps=eps,
                ZB=ZB, logZB=logZB, consistency=cons, S=S, idx=idx)


def gauge_identity_residual(adj, E, lam, g, dps=60):
    """Exact check Psi(s) = ZB * prod_i beta_i * prod_(ij) kap_ij over ALL configs."""
    mp.mp.dps = dps
    n = len(adj)
    S, idx, beta, kap, ZB = g['S'], g['idx'], g['beta'], g['kap'], g['ZB']
    Lm, One = mp.mpf(lam), mp.mpf(1)
    Elist = list(E)
    worst = mp.mpf(0)
    ncfg = 0
    for combo in itertools.product(*S):
        if not all(C_edge(combo[i], combo[j], i, j) for (i, j) in Elist):
            continue
        lhs = mp.mpf(1)
        for s in combo:
            lhs *= One if s == EMU else Lm
        rhs = ZB
        for i in range(n):
            rhs *= beta[i][idx[i][combo[i]]]
        for (i, j) in Elist:
            rhs *= kap[(i, j)][idx[i][combo[i]]][idx[j][combo[j]]]
        if lhs > 0:
            rel = abs(lhs - rhs) / lhs
            if rel > worst:
                worst = rel
        ncfg += 1
    return worst, ncfg


def loop_weights(adj, E, g, eps_override=None):
    """Exact W(Gamma) = < prod_(ij in Gamma) eps_ij >_{prod beta}
    for every Gamma subset of E whose every vertex has degree != 1."""
    mp.mp.dps = mp.mp.dps
    n = len(adj)
    S, idx, beta = g['S'], g['idx'], g['beta']
    eps = g['eps'] if eps_override is None else eps_override
    Elist = list(E)
    m = len(Elist)
    out = {}
    for mask in range(1 << m):
        deg = [0] * n
        sel = []
        for t, (i, j) in enumerate(Elist):
            if (mask >> t) & 1:
                sel.append((i, j))
                deg[i] += 1
                deg[j] += 1
        if any(d == 1 for d in deg):
            continue
        verts = [v for v in range(n) if deg[v] > 0]
        W = mp.mpf(0)
        for combo in itertools.product(*[S[v] for v in verts]):
            local = dict(zip(verts, combo))
            term = mp.mpf(1)
            for v in verts:
                term *= beta[v][idx[v][local[v]]]
            for (i, j) in sel:
                term *= eps[(i, j)][idx[i][local[i]]][idx[j][local[j]]]
            W += term
        out[mask] = W
    return out, Elist


def deg_profile(Elist, n, mask):
    deg = [0] * n
    for t, (i, j) in enumerate(Elist):
        if (mask >> t) & 1:
            deg[i] += 1
            deg[j] += 1
    return deg


def classify_loops(n, Elist, masks):
    """Return counts by edges / branch vertices / degree>=3 / connected comps."""
    import networkx as nx
    out = {}
    for mask in masks:
        deg = deg_profile(Elist, n, mask)
        nb = sum(1 for d in deg if d >= 3)
        ne = sum(1 for t in range(len(Elist)) if (mask >> t) & 1)
        G = nx.Graph()
        G.add_nodes_from(range(n))
        G.add_edges_from([Elist[t] for t in range(len(Elist)) if (mask >> t) & 1])
        comps = nx.number_connected_components(G) if ne else 0
        key = (ne, nb, comps)
        out.setdefault(key, 0)
        out[key] += 1
    return out


def eps_rank_mp(eps_mat, dps=50):
    """High-precision numerical rank of eps_ij via Gram eigenvalues (mpmath)."""
    mp.mp.dps = dps
    q = len(eps_mat)
    p = len(eps_mat[0])
    G = mp.matrix(q, q)
    for a in range(q):
        for b in range(q):
            G[a, b] = sum(eps_mat[a][t] * eps_mat[b][t] for t in range(p))
    ev = mp.eigsy(G, eigvals_only=True)
    mx = max(abs(x) for x in ev)
    return [x for x in sorted((abs(v) for v in ev), reverse=True)], mx


def loop_signs(lw, Elist, n):
    """sign of every non-empty generalized loop weight, keyed by (edges, branch)."""
    out = []
    for mask, W in lw.items():
        deg = deg_profile(Elist, n, mask)
        ne = sum(deg) // 2
        if ne == 0:
            continue
        nb = sum(1 for d in deg if d >= 3)
        out.append((mask, ne, nb, '+' if W > 0 else '-', W))
    return out


def eps_svd_layers(eps, beta, i, j, Si, Sj, dps=60):
    """Weighted singular values of eps_ij (rank = number of tower layers)."""
    mp.mp.dps = dps
    A = np.array([[float(eps[(i, j)][a][b]) *
                   float(mp.sqrt(beta[i][a] * beta[j][b]))
                   for b in range(len(Sj))] for a in range(len(Si))], dtype=float)
    sv = np.linalg.svd(A, compute_uv=False)
    return sv
