# -*- coding: utf-8 -*-
"""R1770: square form of Delta on cactus backgrounds (blocks = edges or cycles).

R1769-A proves  Delta = t^{x3}(1+t)^{x3} D_{x1}^2 D_{x2}^2  for E0 = C_n.
How far does the mechanism reach?  R1766-A showed that a unicyclic E0 with
added chords (e.g. K4) breaks it.  Here we test the *block-tree* family:

    G is a cactus (every block is an edge or a simple cycle),
    E0 = G - {e,f} for adjacent e,f  (necessarily also a cactus).

For every sampled (G, e, f) the exact Delta is computed by brute-force atom
enumeration and tested for the form  Delta = t^p (1+t)^p S(t)^2  with S having
nonnegative coefficients.

usage: python research/r1770_cactus_scan.py [ntrials] [seed]
"""
from __future__ import annotations
import io, json, os, random, sys
import sympy as sp

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import r1749_vertex_atoms as A  # noqa: E402
from r1765_cycle_background import square_form, delta_poly  # noqa: E402

t = sp.symbols('t')


def random_cactus(n, rng):
    """tree + random edge subdivisions into cycles (blocks = bridges/cycles)."""
    edges = [(rng.randrange(v), v) for v in range(1, n)]
    nxt, budget, out = n, n - 1, []
    for (a, b) in edges:
        if budget >= 1 and rng.random() < 0.35:
            # replace edge (a,b) by a cycle: keep (a,b) and add a path a..b
            k = rng.randint(1, min(2, budget))
            path = [a]
            for _ in range(k):
                path.append(nxt)
                nxt += 1
                budget -= 1
            path.append(b)
            out.append((min(a, b), max(a, b)))
            for i in range(len(path) - 1):
                out.append((path[i], path[i + 1]))
        else:
            out.append((a, b))
    return out, nxt


def is_cactus(n, E):
    """check every edge lies in at most one cycle: block check by edge-biconnectivity."""
    adj = {i: [] for i in range(n)}
    for idx, (u, v) in enumerate(E):
        adj[u].append((v, idx))
        adj[v].append((u, idx))
    # simple check: for each edge, count cycles through it via bridges: an edge
    # is in a cycle iff it is not a bridge; a cactus has every 2-connected block
    # equal to a single cycle, i.e. each block has #edges == #vertices.
    # Use Tarjan bridge-finding, then inspect blocks.
    sys.setrecursionlimit(10000)
    disc = [-1] * n
    low = [0] * n
    timer = [0]
    st = []
    blocks = []

    def dfs(u, pe):
        disc[u] = low[u] = timer[0]
        timer[0] += 1
        for (v, ei) in adj[u]:
            if ei == pe:
                continue
            if disc[v] == -1:
                st.append(ei)
                dfs(v, ei)
                low[u] = min(low[u], low[v])
                if low[v] >= disc[u]:
                    comp = []
                    while True:
                        e2 = st.pop()
                        comp.append(e2)
                        if e2 == ei:
                            break
                    blocks.append(comp)
            elif disc[v] < disc[u]:
                st.append(ei)
                low[u] = min(low[u], disc[v])

    for u in range(n):
        if disc[u] == -1:
            dfs(u, -1)
    for comp in blocks:
        vs = set()
        for ei in comp:
            vs.update(E[ei])
        if len(comp) != 1 and len(comp) != len(vs):
            return False
    return True


def main():
    ntrials = int(sys.argv[1]) if len(sys.argv) > 1 else 120
    seed = int(sys.argv[2]) if len(sys.argv) > 2 else 31
    rng = random.Random(seed)
    rep = dict(total=0, ok=0, bad=0, fails=[], cactus_checked=0)
    for _ in range(ntrials):
        E, nv = random_cactus(rng.randint(6, 10), rng)
        if nv > 11:
            continue
        if is_cactus(nv, E):
            rep['cactus_checked'] += 1
        pairs = [(e, f) for e in range(len(E)) for f in range(e + 1, len(E))
                 if A.orient(E, e, f) is not None]
        rng.shuffle(pairs)
        for (e, f) in pairs[:2]:
            dt = delta_poly(nv, E, e, f)
            sf = square_form(dt)
            rep['total'] += 1
            if sf is not None:
                rep['ok'] += 1
            else:
                rep['bad'] += 1
                if len(rep['fails']) < 5:
                    rep['fails'].append(dict(n=nv, E=E, e=e, f=f,
                                             factored=str(sp.factor(dt))))
    print('[CACTUS] pairs=%d ok=%d bad=%d  (cactus-verified graphs: %d/%d)'
          % (rep['total'], rep['ok'], rep['bad'], rep['cactus_checked'], ntrials))
    for x in rep['fails']:
        print('  FAIL', x['n'], x['factored'])
    OUT = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                       'decycling_results', 'finiten')
    os.makedirs(OUT, exist_ok=True)
    p = os.path.join(OUT, 'r1770_cactus_scan.json')
    io.open(p, 'w', encoding='utf-8').write(json.dumps(rep, indent=1))
    print('saved ->', p)


if __name__ == '__main__':
    main()
