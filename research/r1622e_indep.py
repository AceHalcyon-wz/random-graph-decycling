# -*- coding: utf-8 -*-
# r1622e_indep.py : test the combinatorial identity at the saturation point.
# Claim: for d-regular G, n, k=dn/(2d-2): e(A)=|A|=k  <=>  B=V\A independent (|B|=n-k),
# because cross = dk-2e(A) and e(B) = dn/2 - e(A) - cross.
# Hence X_edge = #{indep sets of size n-k} (bijection A <-> B).
import json, sys
from math import comb
from itertools import combinations

class Rng:
    def __init__(self, seed): self.s = (seed & 0xFFFFFFFF) or 1
    def next(self):
        x = self.s
        x ^= (x << 13) & 0xFFFFFFFF; x ^= x >> 17; x ^= (x << 5) & 0xFFFFFFFF
        self.s = x; return x
    def below(self, k): return self.next() % k

def sample_dregular(n, d, rng, swaps):
    stubs = list(range(n)) * d
    edges = None
    for _ in range(300):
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
        (a, b) = edges[i]; (cc, dd) = edges[j]
        if len({a, b, cc, dd}) < 4: continue
        n1 = (min(a, cc), max(a, cc)); n2 = (min(b, dd), max(b, dd))
        if n1 in eset or n2 in eset: continue
        eset.discard(edges[i]); eset.discard(edges[j])
        edges[i] = n1; edges[j] = n2; eset.add(n1); eset.add(n2)
    return edges

def check(n, d, G, rng):
    k = d * n // (2 * d - 2)
    m = n - k
    bc = int.bit_count
    totA = totI = totPf = 0; badA = 0; badI = 0; nonindep_in_A = 0
    tot = 0
    for _ in range(G):
        edges = sample_dregular(n, d, rng, 100 * d * n)
        if edges is None: continue
        tot += 1
        adj = [0] * n
        for (a, b) in edges:
            adj[a] |= 1 << b; adj[b] |= 1 << a
        Aset = set(); pfset = set()
        L = list(range(n))
        for cb in combinations(L, k):
            mask = 0
            for v in cb: mask |= 1 << v
            e = 0
            for v in cb: e += bc(adj[v] & mask)
            if e != 2 * k: continue
            Aset.add(mask)
            # pf filter: each component unicyclic
            idx = {v: i for i, v in enumerate(cb)}
            par = list(range(k))
            def find(x):
                while par[x] != x:
                    par[x] = par[par[x]]; x = par[x]
                return x
            for i in range(k):
                w = adj[cb[i]] & mask
                while w:
                    lb = w & (-w); u = lb.bit_length() - 1
                    if u > cb[i]:
                        ri, rj = find(i), find(idx[u])
                        if ri != rj: par[ri] = rj
                    w ^= lb
            sz = {}; ed = {}
            for i in range(k):
                r = find(i); sz[r] = sz.get(r, 0) + 1; ed[r] = ed.get(r, 0) + bc(adj[cb[i]] & mask)
            if all(ed[r] == 2 * sz[r] for r in ed): pfset.add(mask)
        Iset = set()
        for cb in combinations(L, m):
            mask = 0
            for v in cb: mask |= 1 << v
            e = 0
            for v in cb: e += bc(adj[v] & mask)
            if e == 0: Iset.add(mask)
        # compare via complements
        compA = set()
        for a in Aset:
            compA.add(((1 << n) - 1) ^ a)
        totA += len(Aset); totI += len(Iset); totPf += len(pfset)
        if compA != Iset: badI += 1
        # for A with e=2k, B must be independent (structural derivation)
        if not compA <= Iset: badA += 1
        # how do pf sets sit? A_pf complements vs Iset
        pfcomp = set(((1 << n) - 1) ^ a for a in pfset)
        if not pfcomp <= Iset: nonindep_in_A += 1
    print('n=%2d d=%d k=%2d m=%2d G=%d graphs=%d  E[A:e=2k]=%.3f  E[indep m-sets]=%.3f  E[pf]=%.3f'
          % (n, d, k, m, G, tot, totA / tot, totI / tot, totPf / tot), flush=True)
    print('      graphs where {complement of counted A} != {indep m-sets}: %d ; pf-subset check failures: %d' % (badI, nonindep_in_A), flush=True)

def main():
    rng = Rng(12001)
    check(12, 4, 60, rng)
    check(16, 4, 30, rng)
    check(18, 4, 25, rng)
    check(12, 3, 40, rng)
    check(16, 3, 20, rng)

main()
