r"""r1652_m3ext.py : extended third-moment scan (single-set e(A) moments) that ALSO
counts the PF / RAW families on the saturation line, in one pass over all k-subsets.

For G a d-regular graph, k = dn/(2d-2), m = n-k:
  * E_j := E[ e(S)^j ] over uniform random k-subsets S (j=1,2,3);
  * X_raw := #{A : |A|=k, e(A)=k} = #{B : |B|=m, B independent};
  * X_pf  := #{A in X_raw : every component of G[A] is unicyclic}.
Identity: e(A) = k + e(B) with B = V\A, so e(A)=k iff B independent.

usage: r1652_m3ext.py d n G seed outjson
"""
import json, sys, time, importlib.util, os
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location('sw', os.path.join(HERE, 'r1639a_swapint.py'))
sw = importlib.util.module_from_spec(spec); spec.loader.exec_module(sw)
Rng = sw.Rng; build_regular = sw.build_regular; unicyclic_ok = sw.unicyclic_ok; rings = sw.rings

def ksub(mask_iter_fn):
    pass

def iter_ksubsets(n, k):
    x = (1 << k) - 1
    lim = 1 << n
    while x < lim:
        yield x
        c = x & -x; r = x + c
        x = (((r ^ x) >> 2) // c) | r

def one_graph(adj, n, k):
    E1 = 0.0; E2 = 0.0; E3 = 0.0; Xr = 0; Xp = 0
    cnt = 0
    for mask in iter_ksubsets(n, k):
        t = mask; e = 0
        while t:
            low = t & -t; v = low.bit_length() - 1
            e += (adj[v] & mask).bit_count()
            t ^= low
        e //= 2
        cnt += 1
        E1 += e; E2 += e * e; E3 += e * e * e
        if e == k:
            Xr += 1
            if unicyclic_ok(adj, mask, n):
                Xp += 1
    return E1 / cnt, E2 / cnt, E3 / cnt, Xr, Xp

def main():
    d = int(sys.argv[1]); n = int(sys.argv[2]); G = int(sys.argv[3]); seed = int(sys.argv[4])
    out = sys.argv[5]
    k = d * n // (2 * d - 2); m = n - k
    rng = Rng(seed)
    rows = []
    t0 = time.time()
    for gi in range(G):
        adj, E = build_regular(n, d, rng)
        E1, E2, E3, Xr, Xp = one_graph(adj, n, k)
        T3, T4, K4 = rings(adj, n)
        rows.append(dict(gi=gi, E1=E1, E2=E2, E3=E3, Xr=Xr, Xp=Xp, T3=T3, T4=T4, K4=K4))
        if gi == 0:
            print('first graph %.2fs  E1=%.6f E3=%.6f Xr=%d Xp=%d' % (time.time() - t0, E1, E3, Xr, Xp), flush=True)
    res = dict(d=d, n=n, k=k, m=m, G=G, seed=seed, rows=rows, secs=time.time() - t0)
    json.dump(res, open(out, 'w'))
    print('DONE %s d=%d n=%d G=%d secs=%.1f' % (out, d, n, G, time.time() - t0), flush=True)

if __name__ == '__main__':
    main()
