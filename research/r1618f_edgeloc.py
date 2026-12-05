# -*- coding: utf-8 -*-
# r1618f_edgeloc.py : locate the (A4) suppression channel: edge-count vs structure.
# Structural law (r1618e): at d=4,k=2n/3 every pseudoforest k-subset has e(A)=k
# exactly (boundary saturated: s(A)=2k) and every component unicyclic.
# Hence p(r) = P[e1=k, e2=k, u1, u2];  rho(r) = rho_edge(r) * rho_struct(r).
# Here we measure rho_edge(r) by plain MC (no pf check needed) and the marginal
# P[e(A)=k], plus the e-distribution near k.
import json, sys, time
from math import comb, log

class Rng:
    def __init__(self, seed): self.s = (seed & 0xFFFFFFFF) or 1
    def next(self):
        x = self.s
        x ^= (x << 13) & 0xFFFFFFFF; x ^= x >> 17; x ^= (x << 5) & 0xFFFFFFFF
        self.s = x; return x
    def below(self, k): return self.next() % k
    def shuffle(self, a):
        for i in range(len(a) - 1, 0, -1):
            j = self.below(i + 1); a[i], a[j] = a[j], a[i]

def sample_dregular(n, d, rng, swaps):
    stubs = list(range(n)) * d
    edges = None
    for _ in range(4000):
        perm = stubs[:]
        for i in range(len(perm) - 1, 0, -1):
            j = rng.below(i + 1); perm[i], perm[j] = perm[j], perm[i]
        ok = True; es = []; used = set()
        for i in range(0, len(perm), 2):
            a, b = perm[i], perm[i + 1]
            if a == b: ok = False; break
            key = (min(a, b), max(a, b))
            if key in used: ok = False; break
            used.add(key); es.append(key)
        if ok: edges = es; break
    if edges is None: return None
    m = len(edges); eset = set(edges)
    for _ in range(swaps):
        i = rng.below(m); j = rng.below(m)
        if i == j: continue
        (a, b) = edges[i]; (c, dd) = edges[j]
        if len({a, b, c, dd}) < 4: continue
        n1 = (min(a, c), max(a, c)); n2 = (min(b, dd), max(b, dd))
        if n1 in eset or n2 in eset: continue
        eset.discard(edges[i]); eset.discard(edges[j])
        edges[i] = n1; edges[j] = n2; eset.add(n1); eset.add(n2)
    return edges

def main():
    rng = Rng(90901)
    n = 21; d = 4; k = 14
    rs = [7, 8, 9, 10, 11, 12]
    nsamp = 60000
    graphs = 20
    hits_pair = {r: 0 for r in rs}; tot = {r: 0 for r in rs}
    ehist = {}; NS = 0
    t0 = time.time()
    for g in range(graphs):
        edges = None
        while edges is None:
            edges = sample_dregular(n, d, rng, 100 * d * n)
        adj = [0] * n
        for (a, b) in edges:
            adj[a] |= 1 << b; adj[b] |= 1 << a
        bc = int.bit_count
        def ec(mask, verts):
            e = 0
            for v in verts: e += bc(adj[v] & mask)
            return e // 2
        base = list(range(n))
        for _ in range(3000):
            A = base[:]; rng.shuffle(A); A = A[:k]
            mask = 0
            for v in A: mask |= 1 << v
            e = ec(mask, A); ehist[e] = ehist.get(e, 0) + 1; NS += 1
        for r in rs:
            for _ in range(nsamp // graphs):
                perm = base[:]; rng.shuffle(perm)
                R = perm[:r]; S = perm[r:r + (k - r)]; T = perm[r + (k - r):r + 2 * (k - r)]
                m1 = 0; m2 = 0
                for v in R: m1 |= 1 << v; m2 |= 1 << v
                for v in S: m1 |= 1 << v
                for v in T: m2 |= 1 << v
                tot[r] += 1
                if ec(m1, R + S) == k and ec(m2, R + T) == k:
                    hits_pair[r] += 1
        sys.stdout.write('  graph %d/%d  %.0fs\n' % (g + 1, graphs, time.time() - t0)); sys.stdout.flush()
    pk = ehist.get(k, 0) / NS
    out = dict(n=n, k=k, d=d, graphs=graphs, ehist={str(a): b / NS for a, b in sorted(ehist.items())},
               p_e_k=round(pk, 6), rs={})
    print('P[e(A)=k]=%.6f   ehist=%s' % (pk, sorted(ehist.items())))
    for r in rs:
        pe = hits_pair[r] / tot[r]
        rho_e = pe / (pk * pk) if pk > 0 else None
        out['rs'][str(r)] = dict(N=tot[r], hits=hits_pair[r], P_pair=round(pe, 6),
                                 rho_edge=(round(rho_e, 4) if rho_e else None))
        print('  r=%2d: N=%d hits=%d P[e1=e2=k]=%.6f rho_edge=%.4f' % (r, tot[r], hits_pair[r], pe, rho_e), flush=True)
    print('JSON_BEGIN'); print(json.dumps(out)); print('JSON_END')

if __name__ == '__main__':
    main()
