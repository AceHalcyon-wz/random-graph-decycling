"""R2148: n=26 extension of the top-layer anatomy (isolated maxima scaling).

Cheaper than the full hc array: build pf via numpy (e + subset max-zeta), then
work only on the level k = kmax-1 in plain Python (bitmask BFS).
"""
import sys
import numpy as np
sys.path.insert(0, 'research/finiten')
from r2146_top import er_edges


def build(n, edges):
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
    del g
    Nk = np.bincount(pc[pf], minlength=n + 1).astype(np.int64)
    kmax = int(np.max(np.flatnonzero(Nk > 0)))
    return adj, pc, pf, Nk, kmax


def comps(adj, A, n):
    rem = A
    out = []
    while rem:
        seed = rem & (-rem)
        comp = 0
        front = seed
        while front:
            comp |= front
            nxt = 0
            f = front
            while f:
                b = f & (-f)
                v = b.bit_length() - 1
                nxt |= adj[v]
                f ^= b
            front = nxt & A & ~comp
        rem &= ~comp
        ec = sum(bin(adj[v] & comp).count('1') for v in range(n)
                 if (comp >> v) & 1) // 2
        out.append((comp, ec))
    return out


def run(n, c, s):
    E = er_edges(n, c, 1000 * n + 100 * c + s)
    adj, pc, pf, Nk, kmax = build(n, E)
    k = kmax - 1
    lev = [int(i) for i in np.flatnonzero(pf & (pc == k))]
    maxs = [int(i) for i in np.flatnonzero(pf & (pc == kmax))]
    leaf = set()
    for A in maxs:
        for w in range(n):
            if (A >> w) & 1 and bin(adj[w] & A).count('1') <= 1:
                leaf.add(A ^ (1 << w))
    dead = []
    hval = {}
    for A in lev:
        h = 0
        for v in range(n):
            if not (A >> v) & 1 and bin(adj[v] & A).count('1') <= 1:
                h += 1
        hval[A] = h
    dead = [A for A in lev if hval[A] == 0]
    iso = 0
    ext = 0
    for A in dead:
        cs = comps(adj, A, n)
        chi = [ec - bin(cc).count('1') + 1 for (cc, ec) in cs]
        ci = {}
        for j, (cc, ec) in enumerate(cs):
            for v in range(n):
                if (cc >> v) & 1:
                    ci[v] = j
        ga = 0
        for v in range(n):
            if (A >> v) & 1:
                continue
            nb = adj[v] & A
            if nb == 0:
                continue
            d = bin(nb).count('1')
            S = set()
            f = nb
            while f:
                b = f & (-f)
                S.add(ci[b.bit_length() - 1])
                f ^= b
            tau = sum(1 for j in S if chi[j] == 0)
            if d - tau <= 1:
                ga += 1
        if ga:
            ext += 1
        else:
            iso += 1
    N0 = int(Nk[kmax])
    N1 = len(lev)
    print(f'n={n} c={c} s={s}: kmax={kmax} N_kmax={N0} N_kmax-1={N1} '
          f'leaf={len(leaf)} dead={len(dead)} (dead_ext={ext}, iso={iso}) | '
          f'ratio_all={N1/N0:.1f} ratio_iso={iso/N0:.1f} '
          f'logN1={np.log(N1):.3f} R_top={np.log(N1/N0):.3f}', flush=True)
    return N1, N0, iso


def adj_w_h(adj, A, n):
    return 0


if __name__ == '__main__':
    for c in (3, 10):
        for s in (1, 2, 3):
            run(26, c, s)
    print('done', flush=True)
