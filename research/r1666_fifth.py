r"""r1666_fifth.py : which coordinates close the 5th moment?
Per graph: exact E1..E5 over all k-subsets, plus T3, C4(=rings T4), K4, C5, diamond
(2 triangles sharing an edge = sum_e C(c_e,2) - 6K4), paw (determined).
usage: r1666_fifth.py d n G seed outjson
"""
import sys, itertools, importlib.util, os, json, time
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location('sw', os.path.join(HERE, 'r1639a_swapint.py'))
sw = importlib.util.module_from_spec(spec); spec.loader.exec_module(sw)
Rng = sw.Rng; build_regular = sw.build_regular; rings = sw.rings

def count_c5(adj, n):
    """number of 5-cycles (as vertex sets inducing a 5-cycle) by brute force"""
    edges = 0
    tot = 0
    for comb in itertools.combinations(range(n), 5):
        mask = 0
        for v in comb:
            mask |= 1 << v
        e = 0
        for v in comb:
            e += (adj[v] & mask).bit_count()
        e //= 2
        if e == 5:
            # induced 5 edges on 5 vertices => connected 2-regular => C5
            tot += 1
    return tot

def count_diamond(adj, n, Edges, K4):
    """diamonds = two triangles sharing an edge = sum_{uv in E} C(c_uv,2) - 6*K4"""
    tot = 0
    for (u, v) in Edges:
        c = (adj[u] & adj[v]).bit_count()
        tot += c * (c - 1) // 2
    return tot - 6 * K4

def main():
    d, n, G, seed, out = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), sys.argv[5]
    k = d * n // (2 * d - 2)
    rng = Rng(seed)
    rows = []
    t0 = time.time()
    for gi in range(G):
        adj, Elist = build_regular(n, d, rng)
        E = [(min(u, v), max(u, v)) for (u, v) in Elist]
        T3, T4, K4 = rings(adj, n)
        mom = np.zeros(6); cnt = 0
        for comb in itertools.combinations(range(n), k):
            Sset = set(comb)
            e = sum(1 for (u, v) in E if u in Sset and v in Sset)
            cnt += 1
            p = float(e)
            for j in range(1, 6):
                mom[j] += p; p *= e
        mom /= cnt
        C5 = count_c5(adj, n)
        Dm = count_diamond(adj, n, E, K4)
        rows.append(dict(gi=gi, E1=mom[1], E2=mom[2], E3=mom[3], E4=mom[4], E5=mom[5],
                         T3=T3, T4=T4, K4=K4, C5=C5, Dm=Dm))
    json.dump(dict(d=d, n=n, k=k, G=G, seed=seed, secs=time.time()-t0, rows=rows), open(out, 'w'))
    print('DONE %s d=%d n=%d G=%d secs=%.1f E5[0]=%.1f T3=%d T4=%d K4=%d C5=%d' % (
        out, d, n, G, time.time()-t0, rows[0]['E5'], rows[0]['T3'], rows[0]['T4'], rows[0]['K4'], rows[0]['C5']), flush=True)

if __name__ == '__main__':
    main()
