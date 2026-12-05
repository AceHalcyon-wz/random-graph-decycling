# -*- coding: utf-8 -*-
# r1618i_pairmc.py : MC validation of the exact pairing-model edge-channel formula.
import json
from math import comb
from itertools import combinations

class Rng:
    def __init__(self, seed): self.s = (seed & 0xFFFFFFFF) or 1
    def next(self):
        x = self.s
        x ^= (x << 13) & 0xFFFFFFFF; x ^= x >> 17; x ^= (x << 5) & 0xFFFFFFFF
        self.s = x; return x
    def below(self, k): return self.next() % k

def main():
    rng = Rng(112233)
    n = 12; d = 4; k = 8
    graphs = 400
    Xs = []; fsum = {}
    for _ in range(graphs):
        stubs = list(range(n)) * d
        for i in range(len(stubs) - 1, 0, -1):
            j = rng.below(i + 1); stubs[i], stubs[j] = stubs[j], stubs[i]
        # adjacency as multiplicity counts (pairs with multiplicity)
        cnt = [[0] * n for _ in range(n)]
        for i in range(0, len(stubs), 2):
            a, b = stubs[i], stubs[i + 1]
            cnt[a][b] += 1; cnt[b][a] += 1
        masks = []
        for cb in combinations(range(n), k):
            e = 0
            for v in cb:
                for u in cb:
                    e += cnt[v][u]
            if e == 2 * k:      # multiplicity-counted edge count == k
                m = 0
                for v in cb: m |= 1 << v
                masks.append(m)
        Xs.append(len(masks))
        for m1 in masks:
            for m2 in masks:
                rr = (m1 & m2).bit_count(); fsum[rr] = fsum.get(rr, 0) + 1
    G = graphs; EX = sum(Xs) / G; EX2 = sum(x * x for x in Xs) / G
    pe0 = EX / comb(n, k)
    print('pairing-model MC n=%d k=%d G=%d EX=%.3f p_e0=%.6f ratio=%.4f'
          % (n, k, G, EX, pe0, EX2 / (EX * EX)))
    for rr in range(2 * k - n, k + 1):
        cr = comb(n, k) * comb(k, rr) * comb(n - k, k - rr)
        fr = fsum.get(rr, 0) / G
        pr = fr / cr if cr else None
        print('  r=%d rho_e=%.3f contrib=%.4f' % (rr, pr / (pe0 * pe0), fr / (EX * EX)))
    print('exact formula: p_e0=0.021376081  rho: 4:3.0529 5:0.9667 6:1.1813 7:4.7458 8:46.7813')

if __name__ == '__main__':
    main()
