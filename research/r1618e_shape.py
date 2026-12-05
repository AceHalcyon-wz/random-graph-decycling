# -*- coding: utf-8 -*-
# r1618e_shape.py : typical shape of pseudoforest k-subsets in CM(4) at the threshold.
# Records e(A), component count, component sizes, cycle count, degree profile inside A.
import json
from math import comb
from itertools import combinations
from collections import Counter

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
        (a, b) = edges[i]; (c, dd) = edges[j]
        if len({a, b, c, dd}) < 4: continue
        n1 = (min(a, c), max(a, c)); n2 = (min(b, dd), max(b, dd))
        if n1 in eset or n2 in eset: continue
        eset.discard(edges[i]); eset.discard(edges[j])
        edges[i] = n1; edges[j] = n2; eset.add(n1); eset.add(n2)
    return edges

def pf_shapes(n, edges, k):
    adj = [0] * n
    for (a, b) in edges:
        adj[a] |= 1 << b; adj[b] |= 1 << a
    bc = int.bit_count
    out = []
    for cb in combinations(range(n), k):
        mask = 0
        for v in cb: mask |= 1 << v
        e = 0
        for v in cb:
            e += bc(adj[v] & mask)
        if e > 2 * k: continue
        idx = {v: i for i, v in enumerate(cb)}
        par = list(range(k))
        def find(x):
            while par[x] != x:
                par[x] = par[par[x]]; x = par[x]
            return x
        for v in cb:
            w = adj[v] & mask
            while w:
                lb = w & (-w); u = lb.bit_length() - 1
                if u > v:
                    ri, rj = find(idx[v]), find(idx[u])
                    if ri != rj: par[ri] = rj
                w ^= lb
        ed = {}; sz = {}
        for v in cb:
            r = find(idx[v]); sz[r] = sz.get(r, 0) + 1
            ed[r] = ed.get(r, 0) + bc(adj[v] & mask)
        if all(ed[r] <= 2 * sz[r] for r in ed):
            comps = sorted(sz.values(), reverse=True)
            unicyc = sum(1 for r in ed if ed[r] == 2 * sz[r])
            degs = sorted((bc(adj[v] & mask) for v in cb), reverse=True)
            out.append(dict(e=e // 2, c=len(sz), comps=comps, unicyc=unicyc,
                            degtop=degs[:6], degsum=sum(degs)))
    return out

def main():
    rng = Rng(5150)
    res = {}
    for n in (18, 21):
        k = 2 * n // 3
        allshapes = []
        for g in range(8):
            edges = sample_dregular(n, 4, rng, 400 * n)
            if edges is None: continue
            allshapes += pf_shapes(n, edges, k)
        cnt_e = Counter(s['e'] for s in allshapes)
        cnt_c = Counter(s['c'] for s in allshapes)
        cnt_u = Counter(s['unicyc'] for s in allshapes)
        topcomp = Counter(s['comps'][0] for s in allshapes)
        e_list = sorted(cnt_e.items())
        res[n] = dict(k=k, nsets=len(allshapes), e_dist=dict(e_list),
                      c_dist=dict(cnt_c), unicyc_dist=dict(cnt_u),
                      giant_dist=dict(sorted(topcomp.items())),
                      mean_e=sum(s['e'] for s in allshapes) / len(allshapes),
                      mean_c=sum(s['c'] for s in allshapes) / len(allshapes),
                      frac_forest=sum(1 for s in allshapes if s['unicyc'] == 0) / len(allshapes))
        print('n=%d k=%d sets=%d  E[e]=%.2f E[c]=%.2f  frac(forest)=%.3f'
              % (n, k, len(allshapes), res[n]['mean_e'], res[n]['mean_c'], res[n]['frac_forest']))
        print('  e dist:', e_list)
        print('  c dist:', sorted(cnt_c.items()))
        print('  unicyc dist:', sorted(cnt_u.items()))
        print('  giant comp size:', sorted(topcomp.items()))
    print('JSON_BEGIN'); print(json.dumps({str(k): v for k, v in res.items()})); print('JSON_END')

if __name__ == '__main__':
    main()
