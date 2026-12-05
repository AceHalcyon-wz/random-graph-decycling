"""R2145: exact extension criterion for induced pseudoforests.

Let A be an induced pseudoforest of G, v not in A, d = deg_A(v), and let
S = set of components of G[A] touched by N(v), j = |S|, chi_i = cyclomatic
number of component i (0 = tree, 1 = unicyclic).

Claim:  G[A+{v}] is a pseudoforest  <=>  sum_{i in S} chi_i + (d - j) <= 1.

Corollaries to be gated here:
  (i)  deg_A(v) <= 1 always extends          (h-extensions subset of g-extensions)
  (ii) if deg_A(v) >= 2 and the extension exists, then some touched component
       is a tree (chi = 0); more precisely sum_{i in S} chi_i <= 1 and
       d - j <= 1 - sum chi_i.
"""
import sys
import numpy as np


def brute(n, edges):
    """return dict with pf masks"""
    adj = [0] * n
    for a, b in edges:
        adj[a] |= 1 << b
        adj[b] |= 1 << a
    M = 1 << n
    e = [0] * M
    for mask in range(1, M):
        v = mask.bit_length() - 1
        rest = mask ^ (1 << v)
        e[mask] = e[rest] + bin(adj[v] & rest).count('1')
    g = [e[mask] - bin(mask).count('1') for mask in range(M)]
    # subset max-zeta
    for v in range(n):
        hb = 1 << v
        for mask in range(M):
            if mask & hb:
                if g[mask ^ hb] > g[mask]:
                    g[mask] = g[mask ^ hb]
    pf = [g[mask] <= 0 for mask in range(M)]
    return adj, e, pf


def comps_of(n, adj, A):
    """components of G[A] as list of (vertlist, edgecount)"""
    seen = 0
    out = []
    for s in range(n):
        if not (A >> s & 1) or (seen >> s & 1):
            continue
        stack = [s]
        seen |= 1 << s
        verts = []
        while stack:
            x = stack.pop()
            verts.append(x)
            nb = adj[x] & A
            for y in range(n):
                if (nb >> y & 1) and not (seen >> y & 1):
                    seen |= 1 << y
                    stack.append(y)
        ecount = sum(bin(adj[x] & A).count('1') for x in verts) // 2
        out.append((verts, ecount))
    return out


def check(n, edges, verbose=False):
    adj, e, pf = brute(n, edges)
    M = 1 << n
    bad = 0
    tested = 0
    ext_total = 0
    ext_lowy = 0
    ext_high = 0
    kmax = max(k for k in range(n + 1) if any(pf[A] and bin(A).count('1') == k for A in range(M)))
    minGA = {}      # k -> min number of extensions over A in A_k
    zeroGA = {}     # k -> count of A with zero extensions
    for A in range(M):
        if not pf[A]:
            continue
        k = bin(A).count('1')
        cs = comps_of(n, adj, A)
        chi = [ec - len(vs) + 1 for (vs, ec) in cs]
        comp_index = {}
        for ci, (vs, ec) in enumerate(cs):
            for x in vs:
                comp_index[x] = ci
        ga = 0
        ga_low = 0
        alluni = all(c == 1 for c in chi)
        for v in range(n):
            if A >> v & 1:
                continue
            B = A | (1 << v)
            real = pf[B]
            d = bin(adj[v] & A).count('1')
            S = set()
            for y in range(n):
                if adj[v] >> y & 1 and (A >> y & 1):
                    S.add(comp_index[y])
            j = len(S)
            pred = (sum(chi[i] for i in S) + (d - j)) <= 1
            tested += 1
            if pred != real:
                bad += 1
                if bad <= 6:
                    print('   CRIT-MISMATCH A=', bin(A), 'v=', v, 'd=', d,
                          'j=', j, 'chi=', [chi[i] for i in S],
                          'real=', real, 'pred=', pred, flush=True)
            if real:
                ga += 1
                ext_total += 1
                if d <= 1:
                    ga_low += 1
                    ext_lowy += 1
                else:
                    ext_high += 1
                    ok2 = (sum(chi[i] for i in S) <= 1) and (d - j <= 1 - sum(chi[i] for i in S))
                    if not ok2:
                        print('   C2-FAIL', bin(A), v, d, j, [chi[i] for i in S])
        if alluni and ga != ga_low:
            print('   ALLUNI-FAIL A=', bin(A), 'ga=', ga, 'ga_low=', ga_low, flush=True)
        if k < kmax:
            minGA[k] = ga if k not in minGA else min(minGA[k], ga)
            zeroGA[k] = zeroGA.get(k, 0) + (1 if ga == 0 else 0)
    print(f'   n={n} m={len(edges)} kmax={kmax} tested={tested} crit_mismatch={bad} '
          f'ext={ext_total} (deg<=1: {ext_lowy}, deg>=2: {ext_high})', flush=True)
    if verbose:
        for k in sorted(minGA):
            print(f'     k={k:2d} min_A g(A)={minGA[k]:3d} zero-ext A={zeroGA[k]}',
                  flush=True)
    else:
        print(f'     min over k<kmax of min_A g(A) = {min(minGA.values()) if minGA else None}'
              f' total zero-ext A = {sum(zeroGA.values())}', flush=True)
    return bad


def er_edges(n, c, seed):
    rng = np.random.default_rng(seed)
    pairs = [(i, j) for i in range(n) for j in range(i + 1, n)]
    m = min(len(pairs), rng.binomial(len(pairs), min(1.0, c / n)))
    idx = rng.choice(len(pairs), size=m, replace=False)
    return [pairs[i] for i in idx]


if __name__ == '__main__':
    tot = 0
    named = {
        'C5': (5, [(i, (i + 1) % 5) for i in range(5)]),
        'C6': (6, [(i, (i + 1) % 6) for i in range(6)]),
        'W4': (5, [(0, 1), (1, 2), (2, 3), (3, 0)] + [(i, 4) for i in range(4)]),
        'K4': (4, [(i, j) for i in range(4) for j in range(i + 1, 4)]),
        'K33': (6, [(a, 3 + b) for a in range(3) for b in range(3)]),
        'Q3': (8, [(i, i ^ (1 << b)) for i in range(8) for b in range(3)
                   if i < (i ^ (1 << b))]),
    }
    for nm, (n, E) in named.items():
        print(f'--- {nm}', flush=True)
        tot += check(n, E)
    for n in (7, 8, 9, 10):
        for c in (2, 3, 4, 8):
            for seed in (11, 12):
                print(f'--- ER n={n} c={c} s={seed}', flush=True)
                tot += check(n, er_edges(n, c, 100 * n + 10 * c + seed))
    print(f'TOTAL criterion mismatches = {tot}', flush=True)
