r"""r1674_m5coords.py : which NEW coordinate closes the 5th moment?
Extra candidates beyond (T3,C4,C5,N5,N6): BOW=sum_v C(t_v,2) (vertex-sharing triangle
pairs, t_v=# triangles through v), C6 (6-cycles), P6 (induced 6-path), and tree-shape counts
on 6 vertices with 5 induced edges (all trees).  usage: r1674_m5coords.py d n G seed outjson
"""
import sys, itertools, importlib.util, os, json, time
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location('sw', os.path.join(HERE, 'r1639a_swapint.py'))
sw = importlib.util.module_from_spec(spec); spec.loader.exec_module(sw)
Rng = sw.Rng; build_regular = sw.build_regular; rings = sw.rings

def main():
    d, n, G, seed, out = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), sys.argv[5]
    k = d * n // (2 * d - 2)
    rng = Rng(seed); rows = []; t0 = time.time()
    for gi in range(G):
        adj, Elist = build_regular(n, d, rng)
        E = [(min(u, v), max(u, v)) for (u, v) in Elist]
        T3, T4, K4 = rings(adj, n)
        mom = np.zeros(6); cnt = 0
        for comb in itertools.combinations(range(n), k):
            S = set(comb); e = sum(1 for (u, v) in E if u in S and v in S)
            cnt += 1; p = float(e)
            for j in range(1, 6):
                mom[j] += p; p *= e
        mom /= cnt
        C4 = T4 + 3 * K4
        # vertex-sharing triangle pairs
        tv = [0] * n
        for (u, v) in E:
            c = (adj[u] & adj[v]).bit_count()
            tv[u] += c; tv[v] += c
        tv = [x // 2 for x in tv]
        BOW = sum(t * (t - 1) // 2 for t in tv)
        # 4-subsets: N5,N6 ; 6-subsets: C6, P6, other trees
        N5 = N6 = 0
        for comb in itertools.combinations(range(n), 4):
            S = set(comb); e = sum(1 for (u, v) in E if u in S and v in S)
            if e == 5: N5 += 1
            elif e == 6: N6 += 1
        C5 = 0
        for comb in itertools.combinations(range(n), 5):
            S = set(comb); e = sum(1 for (u, v) in E if u in S and v in S)
            if e == 5:
                C5 += 1
        C6 = P6 = TR6 = 0
        for comb in itertools.combinations(range(n), 6):
            S = set(comb)
            deg = [sum(1 for (u, v) in E if (u in S and v in S) and (u == w or v == w)) for w in comb]
            e = sum(deg) // 2
            if e == 6:
                if max(deg) == 2: C6 += 1
            elif e == 5:
                if max(deg) <= 2: P6 += 1
                else: TR6 += 1
        rows.append(dict(gi=gi, E5=mom[5], E4=mom[4], T3=T3, C4=C4, C5=C5, N5=N5, N6=N6,
                         BOW=BOW, C6=C6, P6=P6, TR6=TR6))
        if gi == 0:
            print('  first: T3=%d C4=%d C5=%d N5=%d N6=%d BOW=%d C6=%d P6=%d TR6=%d E5=%.3f' % (
                T3, C4, C5, N5, N6, BOW, C6, P6, TR6, mom[5]), flush=True)
    json.dump(dict(d=d, n=n, k=k, G=G, seed=seed, secs=time.time()-t0, rows=rows), open(out, 'w'))
    print('DONE %s d=%d n=%d G=%d secs=%.1f' % (out, d, n, G, time.time()-t0), flush=True)

if __name__ == '__main__':
    main()
