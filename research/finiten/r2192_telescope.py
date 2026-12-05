# -*- coding: utf-8 -*-
"""R2192-A / stage 3 : EXACT finite-n verification of the lambda-tilted
pseudoforest telescope, the tree-slot addability criterion, the
component--edge identity, and the deterministic s_min >= girth+1 bound.

All arithmetic is exact (integers / Fraction).  Subsets are bit masks;
every subset statistic is precomputed once per graph, so an exhaustive
sweep over all labelled graphs on n<=6 plus random n=7..9 is feasible.

  PF_k       = {A subset V : |A|=k, G[A] pseudoforest}
  t(A)       number of TREE components of G[A]
  e(A)       = |E(G[A])|
  K          = max{|A| : A pseudoforest}
  F_k(lam)   = sum_{A in PF_k} lam^{e(A)}           (edge-activity tilt)
  a_lam(A)   = sum_{v notin A, A+v pf} lam^{d_A(v)}
  pi_k(lam)  = [sum_{A in PF_k} lam^{e(A)} a_lam(A)] / [(n-k) F_k(lam)]
  s_min      = min{|B| : e(B) > |B|}

Claims
 (C1) e(A) = |A| - t(A).
 (C2) tree-slot: q = #A-components adjacent to v, t_conn = #TREE ones,
      d = d_A(v):   A+v pf  <=>  d <= t_conn + 1.
 (C3) R1745-A: with B = V\\A, r(G)=m-n,
      t(A) = sum_{b in B}(deg_G(b)-1) - r(G) - e(G[B]).
 (C4) (k+1) F_{k+1}(lam) = sum_{A in PF_k} lam^{e(A)} a_lam(A).
 (C5) INNER-POINT IDENTITY: F_K(lam) = binom(n,K) prod_{k<K} pi_k(lam);
      LHS by direct enumeration, RHS by the layer recursion (independent).
 (C6) [lam^j] F_K = #{A in PF_K : e(A)=j} = N_K^{(t=K-j)}.
 (C7) s_min >= girth + 1 whenever a circuit exists.
 (C8) productisation defect of R2176-A's c_j(f) kernel vs true pi_{K-1}(1),
      stratified by s_min.

Engines: (main) DSU + induced edge counts; (independent, sampled)
networkx cycle_basis per component; (independent, global) sympy in
r2192_lambda_moment.py.

Output: decycling_results/finiten/r2192_telescope.json
"""
import io
import itertools
import json
import math
import os
import random
from collections import defaultdict
from fractions import Fraction

import networkx as nx

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
OUT = os.path.join(ROOT, "decycling_results", "finiten", "r2192_telescope.json")
os.makedirs(os.path.dirname(OUT), exist_ok=True)

LAMBDAS = [Fraction(1, 4), Fraction(1, 2), Fraction(1), Fraction(2), Fraction(3)]
SEED = 20261105
NX_SAMPLE_EVERY = 4000     # independent engine is sampled, main engine is total


# ------------------------------------------------------------------ precompute
def precompute(n, edges):
    N = 1 << n
    full = N - 1
    adj = [0] * n
    for a, b in edges:
        adj[a] |= 1 << b
        adj[b] |= 1 << a
    e = [0] * N
    comps = [()] * N
    cidx = [None] * N           # vertex -> component index (list of length n)
    ispf = [False] * N
    ispf[0] = True                 # the empty set is a pseudoforest
    tcnt = [0] * N
    tvcount = [0] * N          # vertices lying in tree components
    for S in range(1, N):
        lb = S & -S
        v = lb.bit_length() - 1
        T = S ^ lb
        e[S] = e[T] + (adj[v] & T).bit_count()
        # union-find over the vertices of S
        p = list(range(n))
        def find(x):
            while p[x] != x:
                p[x] = p[p[x]]
                x = p[x]
            return x
        vs = [i for i in range(n) if (S >> i) & 1]
        for u in vs:
            nb = adj[u] & S
            while nb:
                lb2 = nb & -nb
                w = lb2.bit_length() - 1
                nb ^= lb2
                if w < u:
                    ru, rw = find(u), find(w)
                    if ru != rw:
                        p[rw] = ru
        buckets = defaultdict(int)
        for u in vs:
            buckets[find(u)] |= 1 << u
        cl = tuple(buckets.values())
        comps[S] = cl
        ci = [-1] * n
        for i, C in enumerate(cl):
            cc = C
            while cc:
                lb3 = cc & -cc
                ci[lb3.bit_length() - 1] = i
                cc ^= lb3
        cidx[S] = ci
        pf = True
        nt = 0
        tv = 0
        for C in cl:
            sz = C.bit_count()
            ec = e[C]
            if ec > sz:
                pf = False
                break
            if ec == sz - 1:
                nt += 1
                tv += sz
        ispf[S] = pf
        if pf:
            tcnt[S] = nt
            tvcount[S] = tv
    return dict(n=n, N=N, full=full, adj=adj, e=e, comps=comps, cidx=cidx,
                ispf=ispf, tcnt=tcnt, tvcount=tvcount, m=len(edges), edges=edges)


def girth_bfs(n, adj):
    """shortest cycle length, or None for a forest (independent of nx)."""
    best = None
    for s in range(n):
        # BFS from s, detect shortest cycle through s
        dist = [-1] * n
        par = [-1] * n
        dist[s] = 0
        q = [s]
        for u in q:
            nb = adj[u]
            while nb:
                lb = nb & -nb
                v = lb.bit_length() - 1
                nb ^= lb
                if dist[v] < 0:
                    dist[v] = dist[u] + 1
                    par[v] = u
                    q.append(v)
                elif par[u] != v and par[v] != u:
                    L = dist[u] + dist[v] + 1
                    if best is None or L < best:
                        best = L
    return best


def nx_pf(n, edges, S):
    H = nx.Graph()
    H.add_nodes_from(i for i in range(n) if (S >> i) & 1)
    H.add_edges_from((a, b) for a, b in edges
                     if (S >> a) & 1 and (S >> b) & 1)
    return all(len(nx.cycle_basis(H.subgraph(C))) <= 1
               for C in nx.connected_components(H))


# ------------------------------------------------------------------ one graph
def analyse_graph(P, stats, do_smin=True, do_prod=True):
    n, N, full, adj = P["n"], P["N"], P["full"], P["adj"]
    e, comps, cidx = P["e"], P["comps"], P["cidx"]
    ispf, tcnt, tvcount, m = P["ispf"], P["tcnt"], P["tvcount"], P["m"]
    popc = [S.bit_count() for S in range(N)]
    pf = [[] for _ in range(n + 1)]
    for S in range(N):
        if ispf[S]:
            pf[popc[S]].append(S)
    K = max(k for k in range(n + 1) if pf[k])
    stats["graphs"] += 1
    stats["pf_total"] += sum(len(x) for x in pf)
    rG = m - n

    # C1, C2, C3 on every pseudoforest and every outside vertex
    for k in range(1, K + 1):
        for A in pf[k]:
            if e[A] != k - tcnt[A]:
                stats["c1_bad"] += 1
            stats["c1"] += 1
            B = full ^ A
            degB = sum(adj[v].bit_count() for v in range(n) if (B >> v) & 1)
            if tcnt[A] != degB - popc[B] - rG - e[B]:
                stats["c3_bad"] += 1
            stats["c3"] += 1
            ci = cidx[A]
            cl = comps[A]
            tree_root = set(i for i, C in enumerate(cl) if e[C] == C.bit_count() - 1)
            for v in range(n):
                if (A >> v) & 1:
                    continue
                nbA = adj[v] & A
                d = nbA.bit_count()
                touched = set()
                nb = nbA
                while nb:
                    lb = nb & -nb
                    touched.add(ci[lb.bit_length() - 1])
                    nb ^= lb
                t_conn = len(touched & tree_root)
                pred = (d <= t_conn + 1)
                real = ispf[A | (1 << v)]
                if pred != real:
                    stats["c2_bad"] += 1
                    if stats["c2_first"] is None:
                        stats["c2_first"] = dict(n=n, edges=P["edges"], A=A, v=v,
                                                 d=d, t_conn=t_conn, pred=pred,
                                                 real=real)
                stats["c2"] += 1
                stats["nx_counter"] += 1
                if stats["nx_counter"] % NX_SAMPLE_EVERY == 0:
                    stats["nx_checked"] += 1
                    if nx_pf(n, P["edges"], A | (1 << v)) != real:
                        stats["nx_bad"] += 1

    # F_k(lambda) coefficients
    F = []
    for k in range(n + 1):
        cnt = defaultdict(int)
        for A in pf[k]:
            cnt[e[A]] += 1
        F.append(dict(cnt))
    layer = defaultdict(int)
    for A in pf[K]:
        layer[tcnt[A]] += 1
    for t, c in layer.items():
        if F[K].get(K - t, 0) != c:
            stats["c6_bad"] += 1
        stats["c6"] += 1

    Emax = max((j for k in range(n + 1) for j in F[k]), default=0)
    prof_from = len(stats["profiles"])
    for lam in LAMBDAS:
        # integer rescaling: lam = p/q, everything multiplied by q**Emax
        p, q = lam.numerator, lam.denominator
        pp = [p ** j for j in range(Emax + 2)]
        qq = [q ** (Emax - j) for j in range(Emax + 2)]
        G = [sum(c * pp[j] * qq[j] for j, c in F[k].items())
             for k in range(n + 1)]          # = F_k(lam) * q**Emax
        prod = Fraction(1)
        for k in range(K):
            num = 0                          # = num_k * q**Emax
            for A in pf[k]:
                for v in range(n):
                    if (A >> v) & 1:
                        continue
                    if ispf[A | (1 << v)]:
                        j = e[A] + (adj[v] & A).bit_count()
                        num += pp[j] * qq[j]
            if (k + 1) * G[k + 1] != num:
                stats["c4_bad"] += 1
                if stats["c4_first"] is None:
                    stats["c4_first"] = dict(n=n, edges=P["edges"], k=k,
                                             lam=str(lam),
                                             lhs=(k + 1) * G[k + 1], rhs=num)
            stats["c4"] += 1
            if G[k] == 0:
                continue
            prod *= Fraction(num, (n - k) * G[k])
        lhs, rhs = Fraction(G[K], q ** Emax), Fraction(math.comb(n, K)) * prod
        if lhs != rhs:
            stats["c5_bad"] += 1
            if stats["c5_first"] is None:
                stats["c5_first"] = dict(n=n, edges=P["edges"], K=K,
                                         lam=str(lam), lhs=str(lhs), rhs=str(rhs))
        stats["c5"] += 1
        if lam == 1:
            stats["lam1_pairs"] += 1
            if lhs != len(pf[K]):
                stats["lam1_bad"] += 1
        if F[K] and G[K] > 0:
            jmin = min(F[K])
            Ee = (sum((Fraction(j * c) * lam ** j for j, c in F[K].items()),
                      Fraction(0)) / lhs)
            if len(stats["profiles"]) < 6000:
                stats["profiles"].append(dict(n=n, K=K, lam=str(lam),
                                              emin=jmin, logF=float(math.log(float(lhs))),
                                              Ee=float(Ee), NK=len(pf[K]),
                                              m=m, smin=None))

    sm = None
    g = girth_bfs(n, adj)
    for sz in range(1, n + 1):
        if any(e[S] > sz for S in range(N) if popc[S] == sz):
            sm = sz
            break
    if do_smin and sm is not None:
        if g is None or sm < g + 1:
            stats["c7_bad"] += 1
            if stats["c7_first"] is None:
                stats["c7_first"] = dict(n=n, edges=P["edges"], smin=sm, girth=g)
        stats["c7"] += 1
        if len(stats["smin_pairs"]) < 6000:
            stats["smin_pairs"].append(dict(n=n, smin=sm, girth=g, m=m))

    # C8 : productisation defect, lambda=1, layer K-1
    if do_prod and K >= 2:
        k = K - 1
        num = Fraction(0)
        den = 0
        for A in pf[k]:
            f = Fraction(tvcount[A], k)
            for v in range(n):
                if (A >> v) & 1:
                    continue
                d = (adj[v] & A).bit_count()
                if d == 0:
                    pred = Fraction(1)
                else:
                    pred = Fraction(d) * f ** (d - 1) * (1 - f) + f ** d
                num += pred
                den += 1 if ispf[A | (1 << v)] else 0
        if den > 0 and len(stats["prod_defect"]) < 6000:
            stats["prod_defect"].append(
                dict(n=n, m=m, K=K, smin=sm if sm is not None else n + 1,
                     girth=g if g is not None else -1,
                     predicted=float(num / Fraction((n - k) * len(pf[k]))),
                     true=float(Fraction(den, (n - k) * len(pf[k])))))
    # attach s_min to only the profiles produced by THIS graph
    for dct in stats["profiles"][prof_from:]:
        dct["smin"] = sm if sm is not None else n + 1
    return K


def main():
    st = dict(graphs=0, pf_total=0, c1=0, c1_bad=0, c2=0, c2_bad=0,
              c2_first=None, c3=0, c3_bad=0, c4=0, c4_bad=0, c4_first=None,
              c5=0, c5_bad=0, c5_first=None, c6=0, c6_bad=0,
              c7=0, c7_bad=0, c7_first=None, lam1_pairs=0, lam1_bad=0,
              nx_counter=0, nx_checked=0, nx_bad=0,
              profiles=[], smin_pairs=[], prod_defect=[])
    random.seed(SEED)
    for n in range(2, 7):
        M = n * (n - 1) // 2
        for mask in range(1 << M):
            edges = [(a, b) for i, (a, b) in enumerate(
                itertools.combinations(range(n), 2)) if (mask >> i) & 1]
            analyse_graph(precompute(n, edges), st)
        print("exhaustive n=", n, "done", flush=True)
    for n, cnt in [(7, 1200), (8, 500), (9, 200)]:
        for _ in range(cnt):
            p = random.choice([0.25, 0.4, 0.55, 0.7])
            edges = [(a, b) for a, b in itertools.combinations(range(n), 2)
                     if random.random() < p]
            analyse_graph(precompute(n, edges), st)
        print("random n=", n, "done", flush=True)
    # structured families : cycles, theta graphs, complete bipartite
    extra = []
    for L in range(4, 11):
        extra.append((L, [(i, (i + 1) % L) for i in range(L)]))
    for a, b, c in [(2, 2, 3), (3, 3, 2), (3, 4, 2), (4, 4, 3)]:
        E, nxt = [], 2
        for length in (a, b, c):
            prev = 0
            for _ in range(length - 1):
                E.append((prev, nxt))
                prev = nxt
                nxt += 1
            E.append((prev, 1))
        extra.append((nxt, E))
    for aa, bb in [(2, 3), (3, 3), (2, 4)]:
        extra.append((aa + bb, [(i, aa + j) for i in range(aa)
                                for j in range(bb)]))
    for n, E in extra:
        if n <= 10:
            analyse_graph(precompute(n, E), st)
    print("structured done", flush=True)

    out = dict(name="R2192-A exact telescope gates",
               lambdas=[str(x) for x in LAMBDAS],
               summary={k: v for k, v in st.items()
                        if k not in ("profiles", "smin_pairs", "prod_defect")},
               profiles=st["profiles"], smin_pairs=st["smin_pairs"],
               prod_defect=st["prod_defect"])
    with io.open(OUT, "w", encoding="utf-8") as fh:
        json.dump(out, fh, ensure_ascii=False, indent=1)
    print(json.dumps(out["summary"], ensure_ascii=False, indent=1))
    print("WROTE", OUT)


if __name__ == "__main__":
    main()
