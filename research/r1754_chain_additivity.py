# -*- coding: utf-8 -*-
"""R1754: exact test of GAP-90(1) -- chain-core additivity of k_max on ER 2-cores.

R1736-A gives  N_{k_max}(K + chains) <= N_{k_max}(K)  and predicts
    k_max(2-core) = k_max(kernel) + sum_i m_i        (m_i = internal chain vertices)
under a "slack" hypothesis (R1736-B exhibits a K4 counterexample for the
additivity).  Here the hypothesis is tested on RANDOM ER 2-cores with exact
enumeration (n_core <= 24):

  * 2-core of G(n, c/n), c = 3;
  * kernel  = branch vertices (core-degree >= 3) with chains contracted;
  * k_max computed exactly via the subset zeta / max-zeta machine
    (A induced pseudoforest <=> max_{B<=A} (e(B) - |B|) <= 0, R1048-A).

Reported per graph: n_core, m_core, n_K, m_K, sum m_i, exact k_max of the core
and of the kernel, additivity residual, and N_{k_max} for both.

usage: python research/r1754_chain_additivity.py [n_core] [ncases] [seed]
"""
from __future__ import annotations
import io, json, os, random, sys, time
import numpy as np

OUT = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                   'decycling_results', 'finiten')


def er_graph(n, c, rng):
    es = set()
    while len(es) < int(round(c * n / 2)):
        u = rng.randrange(n); v = rng.randrange(n)
        if u == v:
            continue
        es.add((min(u, v), max(u, v)))
    return sorted(es)


def core_two(n, es):
    """2-core as (vertex list, edge list with original labels)."""
    adj = {v: set() for v in range(n)}
    for (u, v) in es:
        adj[u].add(v); adj[v].add(u)
    alive = set(range(n))
    stack = [v for v in alive if len(adj[v]) <= 1]
    while stack:
        v = stack.pop()
        if v not in alive:
            continue
        alive.discard(v)
        for w in list(adj[v]):
            adj[w].discard(v)
            if len(adj[w]) <= 1 and w in alive:
                stack.append(w)
        adj[v].clear()
    E = [(u, v) for (u, v) in es if u in alive and v in alive]
    return sorted(alive), E


def kmax_exact(nv, edges):
    """exact k_max and N_{k_max} of an induced-pseudoforest family on nv vertices."""
    N = 1 << nv
    g = np.zeros(N, dtype=np.int16)
    for (u, v) in edges:
        g[(1 << u) | (1 << v)] += 1
    # zeta (sum) over vertices -> g[A] = e(A)
    for i in range(nv):
        bit = 1 << i
        idx = np.arange(N)
        has = (idx & bit) != 0
        g[has] += g[idx[has] ^ bit]
    pc = np.zeros(N, dtype=np.int16)
    for i in range(1, N):
        pc[i] = pc[i >> 1] + (i & 1)
    f = (g - pc).astype(np.int16)          # e(A) - |A|
    # max-zeta -> f[A] = max_{B<=A} (e(B)-|B|)
    for i in range(nv):
        bit = 1 << i
        idx = np.arange(N)
        has = (idx & bit) != 0
        f[has] = np.maximum(f[has], f[idx[has] ^ bit])
    ok = f <= 0
    k = int(pc[ok].max())
    return k, int(ok.astype(np.int64).sum()), int((pc[ok] == k).sum())


def decompose(nv, edges):
    """kernel (branch vertices, chains contracted) and sum of chain lengths."""
    adj = {v: [] for v in range(nv)}
    for i, (u, v) in enumerate(edges):
        adj[u].append((v, i)); adj[v].append((u, i))
    deg = {v: len(adj[v]) for v in adj}
    branch = [v for v in adj if deg[v] >= 3]
    if not branch:
        return None
    bset = set(branch)
    # walk chains from each branch vertex
    used = set()
    kedges = []
    sum_m = 0
    for s in branch:
        for (w, ei) in adj[s]:
            if ei in used:
                continue
            used.add(ei)
            prev, cur, m = s, w, 0
            while cur not in bset:
                m += 1
                nxt = None
                for (z, ej) in adj[cur]:
                    if ej != ei and ej not in used:
                        nxt = (z, ej)
                        break
                if nxt is None:          # dangling / cycle of degree-2
                    break
                used.add(nxt[1])
                prev, cur, ei = cur, nxt[0], nxt[1]
            if cur in bset:
                kedges.append((s, cur))
                sum_m += m
            else:
                sum_m += m
    return branch, kedges, sum_m


def main():
    n_target = int(sys.argv[1]) if len(sys.argv) > 1 else 22
    ncases = int(sys.argv[2]) if len(sys.argv) > 2 else 6
    seed = int(sys.argv[3]) if len(sys.argv) > 3 else 20261028
    rng = random.Random(seed)
    rep = dict(cases=[])
    done = 0
    while done < ncases:
        G = er_graph(n_target + 2, 3.0, rng)
        al, E = core_two(n_target + 2, G)
        nv = len(al)
        if nv < 8 or nv > n_target:
            continue
        mp = {v: i for i, v in enumerate(al)}
        Em = [(mp[u], mp[v]) for (u, v) in E]
        t0 = time.time()
        k_core, cnt_all, nkmax = kmax_exact(nv, Em)
        dec = decompose(nv, Em)
        if dec is None:
            continue
        branch, kedges, sum_m = dec
        km = {v: i for i, v in enumerate(branch)}
        K = [(km[u], km[v]) for (u, v) in kedges]
        k_K, _, n_K = kmax_exact(len(branch), K)
        pred = k_K + sum_m
        rep['cases'].append(dict(n_core=nv, m_core=len(Em), n_K=len(branch),
                                 m_K=len(K), sum_m=sum_m, k_core=k_core,
                                 k_K=k_K, pred=pred, residual=k_core - pred,
                                 N_core=nkmax, N_K=n_K, secs=round(time.time() - t0, 1)))
        print('case %d: n_core=%2d m=%2d | n_K=%2d m_K=%2d sum_m=%2d | k_core=%2d k_K+sum_m=%2d '
              'residual=%+d | N_kmax(core)=%d N_kmax(K)=%d  (%.1fs)'
              % (done, nv, len(Em), len(branch), len(K), sum_m, k_core, pred,
                 k_core - pred, nkmax, n_K, time.time() - t0), flush=True)
        done += 1
    res = [c['residual'] for c in rep['cases']]
    print('\n[ADDITIVITY] cases=%d  residual==0: %d/%d  residuals=%s'
          % (len(res), sum(1 for r in res if r == 0), len(res), res))
    io.open(os.path.join(OUT, 'r1754_chain_additivity.json'), 'w').write(json.dumps(rep, indent=1))


if __name__ == '__main__':
    main()
