"""R2147: structure of the near-maximal level A_{kmax-1}.

Splits N_{kmax-1} into
   L = # leaf images  = #{ A'-w : A' maximal, deg_{A'} w <= 1 }   (distinct)
   H = #{ A in A_{kmax-1} : h(A) > 0 }
   Z = #{ A in A_{kmax-1} : h(A) = 0 }
note L subset H (A'-w has deg_A w <= 1, so h >= 1).
"""
import sys
import numpy as np
sys.path.insert(0, 'research/finiten')
from r2146_top import er_edges


def analyze_full(n, edges):
    adj = [0] * n
    for a, b in edges:
        adj[a] |= 1 << b
        adj[b] |= 1 << a
    m64 = np.array(adj, dtype=np.int64)
    M = 1 << n
    masks = np.arange(M, dtype=np.int64)
    pc = np.bitwise_count(masks).astype(np.int16)
    e = np.zeros(M, dtype=np.int16)
    for h in range(n):
        hb = 1 << h
        e[hb:2 * hb] = e[0:hb] + np.bitwise_count(m64[h] & masks[0:hb])
    g = (e - pc).astype(np.int16)
    del e
    for v in range(n):
        hb = 1 << v
        gr = g.reshape(-1, 2 * hb)
        np.maximum(gr[:, hb:], gr[:, :hb], out=gr[:, hb:])
    pf = g <= 0
    hc = np.zeros(M, dtype=np.int32)
    for v in range(n):
        hb = 1 << v
        low = np.bitwise_count(m64[v] & masks) <= 1
        inv = (masks & hb) != 0
        hc += (low & ~inv)
    Nk = np.bincount(pc[pf], minlength=n + 1).astype(np.int64)
    return adj, pc, pf, hc, Nk


def report(name, n, edges):
    adj, pc, pf, hc, Nk = analyze_full(n, edges)
    kmax = int(np.max(np.flatnonzero(Nk > 0)))
    k = kmax - 1
    idx = np.flatnonzero(pf & (pc == k))
    Hset = set(int(i) for i in idx if hc[i] > 0)
    maxidx = np.flatnonzero(pf & (pc == kmax))
    Lset = set()
    for A in maxidx:
        A = int(A)
        for w in range(n):
            if not (A >> w) & 1:
                continue
            if bin(adj[w] & A).count('1') <= 1:
                Lset.add(A ^ (1 << w))
    Nk1 = int(Nk[k])
    print(f'{name}: n={n} kmax={kmax} N_kmax={int(Nk[kmax])} N_kmax-1={Nk1} | '
          f'leaf_images={len(Lset)} (all in H? {len(Lset & Hset)}/{len(Lset)}) | '
          f'h>0: {len(Hset)} | h=0: {Nk1 - len(Hset)} | '
          f'R_top={np.log(Nk1 / Nk[kmax]):.3f}', flush=True)
    return dict(n=n, kmax=kmax, Nkmax=int(Nk[kmax]), Nk1=Nk1, L=len(Lset),
                H=len(Hset), Z=Nk1 - len(Hset))


if __name__ == '__main__':
    out = []
    for (n, c, s) in ((22, 3, 1), (22, 10, 1), (24, 3, 1), (24, 6, 1),
                      (24, 10, 1), (24, 10, 5), (20, 3, 1)):
        E = er_edges(n, c, 1000 * n + 100 * c + s if n != 20 else 1000 * n + 100 * c + s)
        out.append(report(f'ER n={n} c={c} s={s}', n, E))
    print('done', flush=True)
