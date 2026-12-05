# -*- coding: utf-8 -*-
# r1620d_tailcheck.py : why the same mean degree puts G(n,p) and a 4-regular simple graph
# in different LD regimes at k=2n/3.  Simulate the conditional distribution of e(A)
# (showing mean and sd), plus exact binomial sd for G(n,p) at p=4/(n-1).
import random
from math import comb
from itertools import combinations
random.seed(2026)

def sample_dregular(n, d):
    stubs = list(range(n)) * d
    while True:
        random.shuffle(stubs)
        es = []; used = set(); ok = True
        for i in range(0, len(stubs), 2):
            a, b = stubs[i], stubs[i+1]
            if a == b: ok = False; break
            kk = (min(a,b), max(a,b))
            if kk in used: ok = False; break
            used.add(kk); es.append(kk)
        if ok:
            return es

for n in (18, 21, 24):
    k = 2*n//3; d = 4
    vals = []
    for _ in range(150):
        es = sample_dregular(n, d)
        adj = [[] for _ in range(n)]
        for (a,b) in es: adj[a].append(b); adj[b].append(a)
        for _ in range(120):
            A = random.sample(range(n), k)
            s = set(A); e = 0
            for v in A:
                for u in adj[v]:
                    if u in s: e += 1
            vals.append(e//2)
    m = sum(vals)/len(vals); sd = (sum((x-m)**2 for x in vals)/(len(vals)-1))**0.5
    p = 4/(n-1)
    mu = comb(k,2)*p; var = comb(k,2)*p*(1-p)
    print('n=%d k=%d regular: mean(e)=%.2f sd=%.2f | G(n,p) p=%.4f: mean=%.2f sd=%.2f | gap (mean-k)/sd: %.2f vs %.2f'
          % (n, k, m, sd, p, mu, var**0.5, (m-k)/sd, (mu-k)/var**0.5), flush=True)
