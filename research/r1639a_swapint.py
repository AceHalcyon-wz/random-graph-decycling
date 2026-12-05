"""r1639a_swapint.py : within-trajectory (interventional) measurement of the
local-ring-number channel.  For a random d-regular graph we sample an i.i.d.
double-edge-swap trajectory and, at every step, exactly enumerate the number of
independent m-sets (m = n-k, k = dn/(2d-2)) and its unicyclic-filtered part, plus
graph-level local ring counts and adjacency eigenvalues.  Differences along one
trajectory are a within-graph (fixed-effects) design: they identify the causal
response of log X to T3, T4, lambda_n without cross-graph confounding.

usage: r1639a_swapint.py n G seed outjson [d] [steps]
"""
import json, math, sys, time
import numpy as np

class Rng:
    def __init__(self, seed): self.s = np.random.default_rng(seed)
    def rint(self, m): return int(self.s.integers(m))
    def shuffle(self, a):
        return [int(x) for x in self.s.permutation(np.asarray(a))]

def edges_of(adj, n):
    E = []
    for v in range(n):
        m = adj[v]
        while m:
            low = m & -m
            u = low.bit_length() - 1
            if u > v: E.append((v, u))
            m ^= low
    return E

def build_regular(n, d, rng, swaps=800):
    """CM + rejection, then symmetric double edge swaps (uniform 4-regular)."""
    while True:
        stubs = []
        for v in range(n): stubs += [v] * d
        stubs = rng.shuffle(stubs)
        adj = [0] * n
        ok = True
        for i in range(0, len(stubs), 2):
            u, v = stubs[i], stubs[i + 1]
            if u == v or (adj[u] >> v) & 1:
                ok = False; break
            adj[u] |= 1 << v; adj[v] |= 1 << u
        if ok: break
    E = edges_of(adj, n)
    for _ in range(swaps):
        i = rng.rint(len(E)); j = rng.rint(len(E))
        if i == j: continue
        a, b = E[i]; c, dd = E[j]
        if len({a, b, c, dd}) < 4: continue
        if (adj[a] >> c) & 1 or (adj[b] >> dd) & 1: continue
        adj[a] &= ~(1 << b); adj[b] &= ~(1 << a)
        adj[c] &= ~(1 << dd); adj[dd] &= ~(1 << c)
        adj[a] |= 1 << c; adj[c] |= 1 << a
        adj[b] |= 1 << dd; adj[dd] |= 1 << b
        E[i] = (a, c); E[j] = (b, dd)
    return adj, E

def unicyclic_ok(adj, mask, n):
    """True iff every connected component of the induced subgraph on mask has e = size."""
    seen = 0
    m = mask
    while m:
        low = m & -m; v0 = low.bit_length() - 1
        stack = [v0]; comp = 0; degs = 0
        sm = 0
        while stack:
            v = stack.pop()
            if (sm >> v) & 1: continue
            sm |= 1 << v
            x = adj[v] & mask
            while x:
                l2 = x & -x; u = l2.bit_length() - 1
                stack.append(u)
                degs += 1
                x ^= l2
        sz = bin(sm).count("1")
        if (degs // 2) != sz: return False
        m &= ~sm
    return True

def scan(adj, n, m):
    """exact DFS enumeration of independent m-sets; returns (X_raw, X_pf, X_c1)"""
    full = (1 << n) - 1
    cnt = 0; cpf = 0; cc1 = 0
    def rec(start, left, avail, chosen):
        nonlocal cnt, cpf, cc1
        if left == 0:
            cnt += 1
            comp = full & ~chosen
            if unicyclic_ok(adj, comp, n):
                cpf += 1
                # connected?
                # quick connectivity test
                low = comp & -comp; v0 = low.bit_length() - 1
                st = [v0]; seen = 0
                while st:
                    v = st.pop()
                    if (seen >> v) & 1: continue
                    seen |= 1 << v
                    x = adj[v] & comp
                    while x:
                        l2 = x & -x; st.append(l2.bit_length() - 1); x ^= l2
                if seen == comp: cc1 += 1
            return
        if bin(avail).count("1") < left: return
        v = start
        cand = avail >> start
        while cand:
            nxt = cand & -cand
            v = start + nxt.bit_length() - 1
            cand ^= nxt
            if (avail >> v) & 1:
                rec(v + 1, left - 1, avail & ~adj[v] & ~((1 << (v + 1)) - 1), chosen | (1 << v))
    rec(0, m, full, 0)
    return cnt, cpf, cc1

def rings(adj, n):
    T3 = 0
    cn = [bin(adj[v]).count("1") for v in range(n)]
    for v in range(n):
        m1 = adj[v]
        while m1:
            l1 = m1 & -m1; u = l1.bit_length() - 1; m1 ^= l1
            if u < v: continue
            T3 += bin(adj[v] & adj[u]).count("1")
    T3 //= 3
    K4 = 0
    for v in range(n):
        m1 = adj[v]
        nb = []
        while m1:
            l1 = m1 & -m1; nb.append(l1.bit_length() - 1); m1 ^= l1
        for i in range(len(nb)):
            for j in range(i + 1, len(nb)):
                u, w = nb[i], nb[j]
                if (adj[u] >> w) & 1:
                    K4 += bin(adj[v] & adj[u] & adj[w]).count("1")
    K4 //= 4
    T4 = 0
    for v in range(n):
        for u in range(v + 1, n):
            c = bin(adj[v] & adj[u]).count("1")
            T4 += c * (c - 1) // 2
    T4 = T4 // 2 - 3 * K4
    return T3, T4, K4

def eig(adj, n):
    A = np.zeros((n, n))
    for v in range(n):
        x = adj[v]
        while x:
            l = x & -x; u = l.bit_length() - 1; x ^= l
            if u > v: A[v, u] = A[u, v] = 1.0
    w = np.linalg.eigvalsh(A)
    return float(w[-2]), float(w[0])

def main():
    n = int(sys.argv[1]); G = int(sys.argv[2]); seed = int(sys.argv[3])
    out = sys.argv[4]
    d = int(sys.argv[5]) if len(sys.argv) > 5 else 4
    steps = int(sys.argv[6]) if len(sys.argv) > 6 else 40
    k = d * n // (2 * d - 2); m = n - k
    rng = Rng(seed)
    rows = []
    t0 = time.time()
    for gi in range(G):
        adj, E = build_regular(n, d, rng, 800)
        for st in range(steps + 1):
            xr, xpf, xc1 = scan(adj, n, m)
            T3, T4, K4 = rings(adj, n)
            l2, ln = eig(adj, n)
            rows.append(dict(gi=gi, st=st, Xr=xr, Xpf=xpf, Xc1=xc1, T3=T3, T4=T4, K4=K4, lam2=l2, lamn=ln))
            if st == steps: break
            # one symmetric double-edge swap, reject if not simple
            for _try in range(40):
                i = rng.rint(len(E)); j = rng.rint(len(E))
                if i == j: continue
                a, b = E[i]; c, dd = E[j]
                if len({a, b, c, dd}) < 4: continue
                if (adj[a] >> c) & 1 or (adj[b] >> dd) & 1: continue
                adj[a] &= ~(1 << b); adj[b] &= ~(1 << a)
                adj[c] &= ~(1 << dd); adj[dd] &= ~(1 << c)
                adj[a] |= 1 << c; adj[c] |= 1 << a
                adj[b] |= 1 << dd; adj[dd] |= 1 << b
                E[i] = (a, c); E[j] = (b, dd)
                break
    json.dump(dict(n=n, d=d, k=k, m=m, G=G, steps=steps, seed=seed, rows=rows), open(out, "w"))
    print("DONE n=%d G=%d steps=%d rows=%d %.1fs" % (n, G, steps, len(rows), time.time() - t0))

if __name__ == "__main__":
    main()
