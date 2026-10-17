"""NA-vector probe for the arboreal gas / gamma >= alpha (R1185 R1186).

For a graph H with edge weights t, define
  alpha = P_H(u<->v | acyclic)
  q     = P_H(a<->/->b | acyclic)
  gamma = P_H(u<->v in F+e | acyclic, a<->/->b)
Check gamma >= alpha  (equivalently Cov_mu(1{u<->v}, 1{a<->b}) <= 0).

Exhaustive over unlabeled graphs on n nodes (atlas), or random sampling.
Exact rational arithmetic in t = j/20.
"""
import sys, itertools, random
from fractions import Fraction


def try_forest(n, es):
    par = list(range(n))

    def find(x):
        r = x
        while par[r] != r:
            r = par[r]
        while par[x] != r:
            par[x], x = r, par[x]
        return r

    for (i, j) in es:
        ri, rj = find(i), find(j)
        if ri == rj:
            return None
        par[ri] = rj
    return tuple(find(i) for i in range(n))


def check_graph(n, E, ts, quad_only=False):
    E = sorted(E)
    m = len(E)
    Eset = set(E)
    pairs = [(i, j) for i in range(n) for j in range(i + 1, n)]
    nonedges = [e for e in pairs if e not in Eset]
    if not nonedges:
        return None
    if quad_only:
        quads = []
        for e in nonedges:
            for p in pairs:
                if len({e[0], e[1], p[0], p[1]}) == 4:
                    quads.append((e, p))
        if not quads:
            return None
    Zw = [0] * (m + 1)
    anum = {p: [0] * (m + 1) for p in pairs}
    qnum = {e: [0] * (m + 1) for e in nonedges}
    gnum = {}
    for e in nonedges:
        for p in pairs:
            if quad_only and len({e[0], e[1], p[0], p[1]}) != 4:
                continue
            gnum[(e, p)] = [0] * (m + 1)
    for mask in range(1 << m):
        es = [E[i] for i in range(m) if (mask >> i) & 1]
        part = try_forest(n, es)
        if part is None:
            continue
        k = len(es)
        Zw[k] += 1
        conn = [[part[i] == part[j] for j in range(n)] for i in range(n)]
        for p in pairs:
            if conn[p[0]][p[1]]:
                anum[p][k] += 1
        for e in nonedges:
            a, b = e
            if conn[a][b]:
                continue
            qnum[e][k] += 1
            for p in pairs:
                u, v = p
                if quad_only and len({a, b, u, v}) != 4:
                    continue
                if conn[u][v] or (conn[u][a] and conn[v][b]) or (conn[u][b] and conn[v][a]):
                    gnum[(e, p)][k] += 1
    best = None
    for t in ts:
        pk = [t ** k for k in range(m + 1)]
        Z = sum(Zw[k] * pk[k] for k in range(m + 1))
        if Z == 0:
            continue
        for e in nonedges:
            Q = sum(qnum[e][k] * pk[k] for k in range(m + 1))
            if Q == 0:
                continue
            for p in pairs:
                if quad_only and len({e[0], e[1], p[0], p[1]}) != 4:
                    continue
                A = sum(anum[p][k] * pk[k] for k in range(m + 1))
                G = sum(gnum[(e, p)][k] * pk[k] for k in range(m + 1))
                d = G / Q - A / Z
                if best is None or d < best[0]:
                    best = (d, t, e, p)
    return best


def unlabeled_graphs(n):
    try:
        import networkx as nx
        out = []
        for g in nx.graph_atlas_g():
            if g.number_of_nodes() != n:
                continue
            nodes = sorted(g.nodes())
            mp = {v: i for i, v in enumerate(nodes)}
            E = [tuple(sorted((mp[u], mp[v]))) for u, v in g.edges()]
            out.append(E)
        return out
    except Exception:
        return None


def random_graphs(n, count, seed=0):
    rng = random.Random(seed)
    allp = [(i, j) for i in range(n) for j in range(i + 1, n)]
    out = []
    for _ in range(count):
        p = rng.choice([0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.85])
        E = [e for e in allp if rng.random() < p]
        out.append(E)
    return out


def main():
    n = int(sys.argv[1])
    mode = sys.argv[2] if len(sys.argv) > 2 else 'exh'
    cnt = int(sys.argv[3]) if len(sys.argv) > 3 else 400
    quad_only = ('quad' in sys.argv)
    twoconn = ('c2' in sys.argv)
    ts = [Fraction(j, 20) for j in range(1, 20)] + [Fraction(1, 100), Fraction(99, 100), Fraction(1, 2)]
    if mode == 'exh':
        graphs = unlabeled_graphs(n)
        if graphs is None:
            print('atlas unavailable'); return
    else:
        graphs = random_graphs(n, cnt)
    checked = 0
    worst = None
    for E in graphs:
        if len(E) < n:
            continue
        if twoconn:
            # require H 2-connected (no cut vertex): kill block-factorisation equalities
            adj = {i: set() for i in range(n)}
            for (i, j) in E:
                adj[i].add(j); adj[j].add(i)
            if any(len(adj[i]) < 2 for i in range(n)):
                continue

            def connected_without(rem):
                seen = set()
                for s in range(n):
                    if s != rem:
                        break
                seen.add(s); st = [s]
                while st:
                    x = st.pop()
                    for y in adj[x]:
                        if y != rem and y not in seen:
                            seen.add(y); st.append(y)
                return len(seen) == n - 1

            if not all(connected_without(r) for r in range(n)):
                continue
        r = check_graph(n, E, ts, quad_only=quad_only)
        if r is None:
            continue
        checked += 1
        d, t, e, p = r
        if worst is None or d < worst[0]:
            worst = (d, list(E), t, e, p)
        if d < 0:
            print('VIOLATION n=%d E=%s t=%s e=%s pair=%s  gamma-alpha=%s' % (n, sorted(E), t, e, p, d))
    print('n=%d mode=%s quad_only=%s checked=%d  min(gamma-alpha)=%s' %
          (n, mode, quad_only, checked, None if worst is None else float(worst[0])))
    if worst is not None:
        print('  argmin: E=%s  t=%s  e=%s  (u,v)=%s  d=%s' %
              (sorted(worst[1]), worst[2], worst[3], worst[4], float(worst[0])))


if __name__ == '__main__':
    main()
