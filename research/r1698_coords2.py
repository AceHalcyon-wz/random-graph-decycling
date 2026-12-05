r"""r1698_coords2.py : same sampler/seeds as r1696_coords.py but also saves the EMPIRICAL statistical columns
T4r (rings convention), T5c (#5-cycles: 5-sets e=5, maxdeg=2, connected), T6c (#6-sets e=6, maxdeg=2, connected
i.e. single 6-cycle), BF (butterfly), lam2, lamn, plus the NINE standard coordinates.
usage: r1698_coords2.py n G seed outjson [d]
"""
import sys, os, json, time, itertools, importlib.util
HERE = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location('sw', os.path.join(HERE, 'r1639a_swapint.py'))
sw = importlib.util.module_from_spec(spec); spec.loader.exec_module(sw)

def connected(adj, S):
    S = list(S); seen = {S[0]}; st = [S[0]]
    while st:
        u = st.pop(); m = adj[u]
        for v in S:
            if v not in seen and (m >> v) & 1:
                seen.add(v); st.append(v)
    return len(seen) == len(S)

def coords2(adj, n, edges):
    T3, T4, K4 = sw.rings(adj, n)
    C4 = T4 + 3 * K4
    tv = [0] * n
    for (u, v) in edges:
        c = (adj[u] & adj[v]).bit_count(); tv[u] += c; tv[v] += c
    tv = [x // 2 for x in tv]
    BOW = sum(t * (t - 1) // 2 for t in tv)
    BF = sum(c * (c - 1) // 2 for c in tv)
    N5 = N6 = 0
    for comb in itertools.combinations(range(n), 4):
        S = comb; e = 0
        for i in range(4):
            for j in range(i + 1, 4):
                if (adj[S[i]] >> S[j]) & 1: e += 1
        if e == 5: N5 += 1
        elif e == 6: N6 += 1
    C5 = T5 = 0
    for comb in itertools.combinations(range(n), 5):
        S = comb; e = 0; deg = [0] * 5
        for i in range(5):
            for j in range(i + 1, 5):
                if (adj[S[i]] >> S[j]) & 1:
                    e += 1; deg[i] += 1; deg[j] += 1
        if e == 5:
            C5 += 1
            if max(deg) == 2 and connected(adj, S): T5 += 1
    C6 = P6 = TR6 = T6 = 0
    for comb in itertools.combinations(range(n), 6):
        S = comb; e = 0; deg = [0] * 6
        for i in range(6):
            for j in range(i + 1, 6):
                if (adj[S[i]] >> S[j]) & 1:
                    e += 1; deg[i] += 1; deg[j] += 1
        if e == 6:
            if max(deg) == 2:
                C6 += 1
                if connected(adj, S): T6 += 1
        elif e == 5:
            if max(deg) <= 2: P6 += 1
            else: TR6 += 1
    return dict(T3=T3, T4r=T4, C4=C4, C5=C5, N5=N5, N6=N6, BOW=BOW, BF=BF, C6=C6, P6=P6, TR6=TR6, T5c=T5, T6c=T6)

def main():
    n, G, seed, out = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), sys.argv[4]
    d = int(sys.argv[5]) if len(sys.argv) > 5 else 4
    k = d * n // (2 * d - 2); m = n - k
    rng = sw.Rng(seed); rows = []; t0 = time.time()
    for gi in range(G):
        adj, Elist = sw.build_regular(n, d, rng)
        edges = [(min(u, v), max(u, v)) for (u, v) in Elist]
        Xr, Xpf, Xc1 = sw.scan(adj, n, m)
        co = coords2(adj, n, edges)
        lam2, lamn = sw.eig(adj, n)
        rows.append(dict(gi=gi, Xr=Xr, Xpf=Xpf, Xc1=Xc1, Xan=Xr - Xpf, lam2=float(lam2), lamn=float(lamn), **co))
    json.dump(dict(n=n, d=d, k=k, m=m, G=G, seed=seed, secs=time.time() - t0, rows=rows), open(out, 'w'))
    print('DONE %s n=%d G=%d secs=%.1f' % (out, n, G, time.time() - t0), flush=True)

if __name__ == '__main__':
    main()
