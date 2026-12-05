r"""r1663_fourth.py : exact per-graph moments E_1..E_4 over all k-subsets plus the
edge-subset union-size profiles U_u^{(3)} and U_u^{(4)} (brute force), so we can
(a) verify the closed form B = 6[c3-3c4+3c5-c6] of the T3 coefficient of E3,
(b) test whether E4 is affine in (T3,T4) at machine precision and which U^{(4)}
    entries are T3/T4 dependent.
usage: r1663_fourth.py d n G seed outjson
"""
import sys, itertools, importlib.util, os, json, time, math
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location('sw', os.path.join(HERE, 'r1639a_swapint.py'))
sw = importlib.util.module_from_spec(spec); spec.loader.exec_module(sw)
Rng = sw.Rng; build_regular = sw.build_regular; rings = sw.rings

def fall(x, j):
    r = 1.0
    for i in range(j):
        r *= (x - i)
    return r

def profile(edges, j):
    nE = len(edges)
    hist = {}
    for R in itertools.combinations(range(nE), j):
        vs = set()
        for ei in R:
            a, b = edges[ei]; vs.add(a); vs.add(b)
        u = len(vs)
        hist[u] = hist.get(u, 0) + 1
    return hist

def main():
    d, n, G, seed, out = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), sys.argv[5]
    k = d * n // (2 * d - 2); nE = d * n // 2
    c = {u: fall(k, u) / fall(n, u) for u in range(2, n + 1)}
    rng = Rng(seed)
    rows = []
    t0 = time.time()
    for gi in range(G):
        adj, Elist = build_regular(n, d, rng)
        E = [(min(u, v), max(u, v)) for (u, v) in Elist]
        T3, T4, K4 = rings(adj, n)
        mom = np.zeros(5); cnt = 0
        for comb in itertools.combinations(range(n), k):
            Sset = set(comb)
            e = sum(1 for (u, v) in E if u in Sset and v in Sset)
            cnt += 1
            p = float(e)
            for j in range(1, 5):
                mom[j] += p; p *= e
        mom /= cnt
        P3 = profile(E, 3); P4 = profile(E, 4)
        rows.append(dict(gi=gi, E1=mom[1], E2=mom[2], E3=mom[3], E4=mom[4],
                         T3=T3, T4=T4, K4=K4,
                         U3=P3, U4=P4))
    json.dump(dict(d=d, n=n, k=k, nE=nE, G=G, seed=seed, secs=time.time()-t0, rows=rows), open(out, 'w'))
    print('DONE %s d=%d n=%d G=%d k=%d nE=%d secs=%.1f E3[0]=%.3f E4[0]=%.3f T3[0]=%d' % (
        out, d, n, G, k, nE, time.time()-t0, rows[0]['E3'], rows[0]['E4'], rows[0]['T3']), flush=True)

if __name__ == '__main__':
    main()
