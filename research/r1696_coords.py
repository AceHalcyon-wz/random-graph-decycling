r"""r1696_coords.py : per-graph X_{raw,pf,c1,anom} + NINE standard coordinates (R1641/R1642 convention)
+ lambda_2/lambda_n (+ optionally the union-spectrum columns U^(5),U^(6)).
usage: r1696_coords.py n G seed outjson [d] [spectra]
"""
import sys, os, json, time, itertools, importlib.util
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location('sw', os.path.join(HERE, 'r1639a_swapint.py'))
sw = importlib.util.module_from_spec(spec); spec.loader.exec_module(sw)

def nine_coords(adj, n, edges):
    T3, T4, K4 = sw.rings(adj, n)
    C4 = T4 + 3 * K4
    tv = [0] * n
    for (u, v) in edges:
        c = (adj[u] & adj[v]).bit_count()
        tv[u] += c; tv[v] += c
    tv = [x // 2 for x in tv]
    BOW = sum(t * (t - 1) // 2 for t in tv)
    N5 = N6 = 0
    for comb in itertools.combinations(range(n), 4):
        S = set(comb); e = sum(1 for (u, v) in edges if u in S and v in S)
        if e == 5: N5 += 1
        elif e == 6: N6 += 1
    C5 = 0
    for comb in itertools.combinations(range(n), 5):
        S = set(comb); e = sum(1 for (u, v) in edges if u in S and v in S)
        if e == 5: C5 += 1
    C6 = P6 = TR6 = 0
    for comb in itertools.combinations(range(n), 6):
        S = set(comb)
        deg = [sum(1 for (u, v) in edges if (u in S and v in S) and (u == w or v == w)) for w in comb]
        e = sum(deg) // 2
        if e == 6:
            if max(deg) == 2: C6 += 1
        elif e == 5:
            if max(deg) <= 2: P6 += 1
            else: TR6 += 1
    return dict(T3=T3, C4=C4, C5=C5, N5=N5, N6=N6, BOW=BOW, C6=C6, P6=P6, TR6=TR6)

def spectra(adj, n, edges, JMAX=6):
    m = len(edges)
    vmask = [(1 << u) | (1 << v) for (u, v) in edges]
    U = [[0] * (2 * j + 1) for j in range(JMAX + 1)]
    for j in range(1, JMAX + 1):
        Uj = U[j]
        for comb in itertools.combinations(range(m), j):
            z = 0
            for t in comb: z |= vmask[t]
            Uj[z.bit_count()] += 1
    return U

def main():
    n, G, seed, out = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), sys.argv[4]
    d = int(sys.argv[5]) if len(sys.argv) > 5 else 4
    do_spec = (len(sys.argv) > 6 and sys.argv[6] == 'spectra')
    k = d * n // (2 * d - 2); m = n - k
    rng = sw.Rng(seed)
    rows = []; t0 = time.time()
    for gi in range(G):
        adj, Elist = sw.build_regular(n, d, rng)
        edges = [(min(u, v), max(u, v)) for (u, v) in Elist]
        Xr, Xpf, Xc1 = sw.scan(adj, n, m)
        co = nine_coords(adj, n, edges)
        lam2, lamn = sw.eig(adj, n)
        row = dict(gi=gi, Xr=Xr, Xpf=Xpf, Xc1=Xc1, Xan=Xr - Xpf, lam2=float(lam2), lamn=float(lamn), **co)
        if do_spec:
            U = spectra(adj, n, edges, 6)
            row['U5'] = U[5]; row['U6'] = U[6]
        rows.append(row)
    json.dump(dict(n=n, d=d, k=k, m=m, G=G, seed=seed, secs=time.time() - t0, rows=rows), open(out, 'w'))
    print('DONE %s n=%d d=%d G=%d secs=%.1f' % (out, n, d, G, time.time() - t0), flush=True)

if __name__ == '__main__':
    main()
