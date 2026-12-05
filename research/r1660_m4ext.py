r"""r1660_m4ext.py : higher-moment scan: per graph, accumulate E[e(S)^j] for j=1..5
over all k-subsets on the saturation line, plus T3,T4,K4.  Used to test which
graph-level coordinate first enters at the 4th moment.

usage: r1660_m4ext.py d n G seed outjson
"""
import json, sys, time, importlib.util, os
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location('sw', os.path.join(HERE, 'r1639a_swapint.py'))
sw = importlib.util.module_from_spec(spec); spec.loader.exec_module(sw)
Rng = sw.Rng; build_regular = sw.build_regular; unicyclic_ok = sw.unicyclic_ok; rings = sw.rings

def iter_ksubsets(n, k):
    x = (1 << k) - 1
    lim = 1 << n
    while x < lim:
        yield x
        c = x & -x; r = x + c
        x = (((r ^ x) >> 2) // c) | r

def one_graph(adj, n, k):
    S = [0.0]*6
    Xr = 0; Xp = 0; cnt = 0
    for mask in iter_ksubsets(n, k):
        t = mask; e = 0
        while t:
            low = t & -t; v = low.bit_length() - 1
            e += (adj[v] & mask).bit_count()
            t ^= low
        e //= 2
        cnt += 1
        p = e
        for j in range(1, 6):
            S[j] += p
            p *= e
        if e == k:
            Xr += 1
            if unicyclic_ok(adj, mask, n):
                Xp += 1
    return [S[j]/cnt for j in range(1, 6)], Xr, Xp

def main():
    d = int(sys.argv[1]); n = int(sys.argv[2]); G = int(sys.argv[3]); seed = int(sys.argv[4])
    out = sys.argv[5]
    k = d * n // (2 * d - 2); m = n - k
    rng = Rng(seed)
    rows = []
    t0 = time.time()
    for gi in range(G):
        adj, E = build_regular(n, d, rng)
        mom, Xr, Xp = one_graph(adj, n, k)
        T3, T4, K4 = rings(adj, n)
        rows.append(dict(gi=gi, E1=mom[0], E2=mom[1], E3=mom[2], E4=mom[3], E5=mom[4],
                         Xr=Xr, Xp=Xp, T3=T3, T4=T4, K4=K4))
    res = dict(d=d, n=n, k=k, m=m, G=G, seed=seed, rows=rows, secs=time.time()-t0)
    json.dump(res, open(out, 'w'))
    r = rows[0]
    print('DONE %s d=%d n=%d G=%d secs=%.1f | E1=%.6f E3=%.4f E4=%.3f E5=%.2f T3=%d' % (
        out, d, n, G, time.time()-t0, r['E1'], r['E3'], r['E4'], r['E5'], r['T3']), flush=True)

if __name__ == '__main__':
    main()
