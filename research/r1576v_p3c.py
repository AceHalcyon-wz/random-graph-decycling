# -*- coding: utf-8 -*-
"""P3c: explicit nonzero-Delta examples (for honest counterexample reporting against the
doc's literal claim '2n-m != 4 => Delta == 0'; the correct one-sided statement is m >= 2n-3 => 0).
Self-written."""
import itertools

SGN = {(4, 0): 1, (3, 1): -1, (3, 2): -1, (1, 2): -1}
TERMS = (0, 1, 2)


def lab_of(n, edges, mask):
    par = list(range(n))

    def f(a):
        while par[a] != a:
            par[a] = par[par[a]]
            a = par[a]
        return a

    for k, (u, v) in enumerate(edges):
        if (mask >> k) & 1:
            a, b = f(u), f(v)
            if a != b:
                par[a] = b
    roots = {}
    out = []
    for v in range(n):
        r = f(v)
        if r not in roots:
            roots[r] = len(roots)
        out.append(roots[r])
    return out, len(roots)


def term_of(lab):
    t = [lab[q] for q in TERMS]
    if t[0] == t[1] == t[2]:
        return 0
    if t[0] == t[1]:
        return 1
    if t[0] == t[2]:
        return 2
    if t[1] == t[2]:
        return 3
    return 4


def delta(n, edges):
    m = len(edges)
    full = (1 << m) - 1
    tot = 0
    for mask in range(1 << m):
        la, cA = lab_of(n, edges, mask)
        lb, cB = lab_of(n, edges, full ^ mask)
        if cA + cB != 2 * n - m:
            continue
        tot += SGN.get((term_of(la), term_of(lb)), 0)
    return tot


for n, m in ((5, 5), (6, 7)):
    allp = [(i, j) for i in range(n) for j in range(i + 1, n)]
    found = []
    for comb in itertools.combinations(allp, m):
        d = delta(n, list(comb))
        if d:
            found.append((list(comb), d))
            if len(found) >= 5:
                break
    print('n=%d m=%d 2n-m=%d  first nonzero-Delta graphs:' % (n, m, 2 * n - m))
    for E, d in found:
        print('   Delta=%+d' % d, E)
