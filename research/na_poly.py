"""Decisive t -> 0 test: lowest-order nonzero coefficient of N(t)=Gs*Z - As*Qs.

gamma - alpha = N(t)/(Qs(t) Z(t)) with Qs, Z > 0 on (0,1).
So a violation for small t exists iff some configuration has a negative
lowest-degree nonzero coefficient of N.

Also scans a fine grid of t inside (0,1) for sign changes (float, then exact).
"""
import sys
from fractions import Fraction
from na_probe import try_forest, unlabeled_graphs


def poly_num(n, E, e, uv):
    E = sorted(E)
    m = len(E)
    a, b = e
    u, v = uv
    Zw = [0] * (m + 1)
    A = [0] * (m + 1)
    Q = [0] * (m + 1)
    G = [0] * (m + 1)
    for mask in range(1 << m):
        es = [E[i] for i in range(m) if (mask >> i) & 1]
        part = try_forest(n, es)
        if part is None:
            continue
        k = len(es)
        Zw[k] += 1
        cu, cv, ca, cb = part[u], part[v], part[a], part[b]
        if cu == cv:
            A[k] += 1
        if ca != cb:
            Q[k] += 1
            if cu == cv or (cu == ca and cv == cb) or (cu == cb and cv == ca):
                G[k] += 1
    N = [0] * (2 * m + 1)
    for i in range(m + 1):
        for j in range(m + 1):
            N[i + j] += G[i] * Zw[j] - A[i] * Q[j]
    while N and N[-1] == 0:
        N.pop()
    return N


def is_2conn(n, E):
    adj = {i: set() for i in range(n)}
    for i, j in E:
        adj[i].add(j); adj[j].add(i)
    if any(len(adj[i]) < 2 for i in range(n)):
        return False
    for r in range(n):
        s = next(x for x in range(n) if x != r)
        seen = {s}; st = [s]
        while st:
            x = st.pop()
            for y in adj[x]:
                if y != r and y not in seen:
                    seen.add(y); st.append(y)
        if len(seen) != n - 1:
            return False
    return True


def main():
    ns = [int(x) for x in sys.argv[1:]] or [4, 5, 6]
    worst_lead = None
    worst_grid = None
    nneg_lead = 0
    total = 0
    for n in ns:
        graphs = unlabeled_graphs(n) or []
        for E in graphs:
            if len(E) < n or not is_2conn(n, E):
                continue
            Eset = set(E)
            pairs = [(i, j) for i in range(n) for j in range(i + 1, n)]
            nonedges = [x for x in pairs if x not in Eset]
            for e in nonedges:
                for uv in pairs:
                    total += 1
                    N = poly_num(n, E, e, uv)
                    if not N:
                        continue
                    # lowest nonzero degree
                    L = 0
                    while N[L] == 0:
                        L += 1
                    c = N[L]
                    if worst_lead is None or c < worst_lead[0]:
                        worst_lead = (c, n, sorted(E), e, uv, L, list(N))
                    if c < 0:
                        nneg_lead += 1
                        print('NEG-LEAD n=%d E=%s e=%s uv=%s L=%d c=%d N=%s' %
                              (n, sorted(E), e, uv, L, c, N), flush=True)
                    # exact scan on (0,1): evaluate sign of N(p/q) via integer arithmetic
                    deg = len(N) - 1
                    for q in (1000, 100, 20):
                        for p in range(1, q):
                            s = 0
                            for k in range(deg + 1):
                                if N[k]:
                                    s += N[k] * (p ** k) * (q ** (deg - k))
                            val = s / (q ** deg) if deg > 0 else float(s)
                            if worst_grid is None or val < worst_grid[0]:
                                worst_grid = (val, n, sorted(E), e, uv, p / q)
                            if s < 0:
                                print('NEG-GRID n=%d E=%s e=%s uv=%s t=%d/%d N=%s' %
                                      (n, sorted(E), e, uv, p, q, N), flush=True)
    print('total configs=%d  neg-leading=%d' % (total, nneg_lead))
    print('worst leading coeff: c=%d (n=%d E=%s e=%s uv=%s deg=%d)' % worst_lead[:6])
    print('worst grid value: %.4e at t=%.5f (n=%d E=%s e=%s uv=%s)' % worst_grid)


if __name__ == '__main__':
    main()
