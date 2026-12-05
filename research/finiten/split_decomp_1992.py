"""R2009: vertex-split / edge-decomposition test.

For G, edge e0 not in {e,f,g}:  Phi_G = Phi_{G-e0} + Phi_{G/e0} + (1/t) d_g M.
Test whether  Phi_G - Phi_{G-e0} - Phi_{G/e0} >= 0 coefficientwise (i.e. the mixed term).
"""
import sys, random
sys.path.insert(0, '.')
from boundary_1992 import Z, Rst
from b_c_structure import Zof, contract_labels as _cl
from twosum_split_1992 import bracket, rand_side, glue
from b_c_structure import padd, psub

def nonneg(p):
    return all(x >= 0 for x in p)

def delta_of(n, edges, le, lf):
    def z(*c):
        n2, e2 = _cl(n, edges, set(c))
        return Zof(n2, e2)
    return psub(_pm(z(le), z(lf)), _pm(z(), z(le, lf)))

def _pm(a, b):
    out = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                out[i + j] += x * y
    return out

def phi_direct(n, edges, le, lf, lg):
    """Phi = (Delta(H) - Delta(H-g) + t^2 Delta(H/g))/t, all via contraction form."""
    d0 = delta_of(n, edges, le, lf)
    keep = [x for x in edges if x[2] != lg]
    n1, e1 = contract_labels(n, edges, {lg})
    d2 = delta_of(n1, e1, le, lf)
    n2, e2 = contract_labels(n, keep, set())
    d1 = delta_of(n2, e2, le, lf)
    num = padd(psub(d0, d1), [0, 0] + list(d2))
    assert num[0] == 0
    return num[1:]

def contract_labels(n, edges, labels):
    par = list(range(n))
    def find(x):
        while par[x] != x:
            par[x] = par[par[x]]; x = par[x]
        return x
    for (a, b, lab) in edges:
        if lab in labels:
            ra, rb = find(a), find(b)
            if ra != rb:
                par[ra] = rb
    verts = sorted(set(find(x) for x in range(n)))
    idx = {v: i for i, v in enumerate(verts)}
    out = []
    for (a, b, lab) in edges:
        if lab in labels:
            continue
        x, y = idx[find(a)], idx[find(b)]
        if x == y:
            continue
        out.append((x, y, lab))
    return len(verts), out

def main():
    rng = random.Random(2048)
    tot = ok = 0
    ex = []
    for trial in range(120):
        n1, e1 = rand_side(rng)
        # relabel to a triple (e,f adjacent, g != closing)
        m = len(e1)
        found = None
        for i in range(m):
            a, b = e1[i]
            for j in range(m):
                if j == i:
                    continue
                c, d = e1[j]
                if len({a, b} & {c, d}) != 1:
                    continue
                v = list({a, b} & {c, d})[0]
                u = a if b == v else b
                w = c if d == v else d
                for k in range(m):
                    if k in (i, j):
                        continue
                    x, y = e1[k]
                    if {x, y} == {u, w}:
                        continue
                    found = (i, j, k)
                    break
                if found:
                    break
            if found:
                break
        if not found:
            continue
        i, j, k = found
        others = [x for x in range(m) if x not in (i, j, k)]
        if not others:
            continue
        e0 = rng.choice(others)
        lab = [(a, b, idx) for idx, (a, b) in enumerate(e1)]
        phiG = phi_direct(n1, lab, i, j, k)
        # G - e0
        keep = [x for x in lab if x[2] != e0]
        phiD = phi_direct(n1, keep, i, j, k)
        # G / e0
        n2, e2 = contract_labels(n1, lab, {e0})
        phiC = phi_direct(n2, e2, i, j, k)
        diff = psub(psub(phiG, phiD), phiC)
        # strip
        while len(diff) > 1 and diff[-1] == 0:
            diff.pop()
        while len(diff) > 1 and diff[0] == 0:
            diff.pop(0)
        tot += 1
        if nonneg(diff):
            ok += 1
        elif len(ex) < 4:
            ex.append((n1, e1, (i, j, k), e0, diff[:8]))
    print('Phi_G - Phi_{G-e0} - Phi_{G/e0}: cases', tot, 'nonneg', ok)
    for e in ex:
        print(' fail:', e)

if __name__ == '__main__':
    main()
