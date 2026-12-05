"""R1992: theta three-distinct-path slice, corrected Phi (divide by t) and closed form.

Phi(H,g) = [Delta_ef(H)-Delta_ef(H-g)+t^2 Delta_ef(H/g)]/t
         = 2 t^{a+b-2}(1+t)^{a+b-2} Z_{c-1} Z_c   (e in P1, f in P2, g in P3),
positions of e,f,g on their paths arbitrary.
"""
import sys, math, itertools
sys.path.insert(0, '.')
from b_c_structure import delta_of, pmul, padd, psub, contract_labels

def theta(a, b, c):
    n = 2
    paths = []
    for L in (a, b, c):
        verts = [0]
        for _ in range(L - 1):
            verts.append(n); n += 1
        verts.append(1)
        paths.append(verts)
    edges = []
    for verts in paths:
        for i in range(len(verts) - 1):
            edges.append((verts[i], verts[i + 1], len(edges)))
    return n, edges, paths

def shift(p, s):
    return [0] * s + list(p)

def div_t(p):
    assert p[0] == 0, ('not divisible by t', p[:5])
    return p[1:]

def phi_of(n, edges, le, lf, lg):
    d0 = delta_of(n, edges, le, lf)
    n1, e1 = contract_labels(n, edges, {lg})
    d2 = delta_of(n1, e1, le, lf)
    keep = [x for x in edges if x[2] != lg]
    n3, e3 = contract_labels(n, keep, set())
    d1 = delta_of(n3, e3, le, lf)
    num = padd(psub(d0, d1), shift(d2, 2))
    return div_t(num)

def ZC(L):
    if L == 1:
        return [1]
    return [(math.comb(L, k) - (1 if k == L else 0)) for k in range(L + 1)]

def strip(p):
    p = list(p)
    while len(p) > 1 and p[-1] == 0:
        p.pop()
    return p

def closed_form(a, b, c):
    A = [0] * (a + b - 2) + [math.comb(a + b - 2, k) for k in range(a + b - 1)]
    return pmul(pmul([2], A), pmul(ZC(c - 1), ZC(c)))

def main():
    bad = 0; tot = 0
    for a in range(2, 5):
        for b in range(2, 5):
            for c in range(2, 5):
                n, edges, paths = theta(a, b, c)
                for i, j, k in itertools.product(range(a), range(b), range(c)):
                    le = (paths[0][i], paths[0][i + 1], None)
                    le = next(x[2] for x in edges if {x[0], x[1]} == set(le[:2]))
                    lf = next(x[2] for x in edges if {x[0], x[1]} == set((paths[1][j], paths[1][j + 1])))
                    lg = next(x[2] for x in edges if {x[0], x[1]} == set((paths[2][k], paths[2][k + 1])))
                    ph = phi_of(n, edges, le, lf, lg)
                    pred = closed_form(a, b, c)
                    tot += 1
                    if strip(ph) != strip(pred):
                        bad += 1
                        if bad <= 3:
                            print('MISMATCH', (a, b, c, i, j, k), strip(ph)[:12], strip(pred)[:12])
    print('three-path theta (all positions): cases', tot, 'mismatch', bad)

if __name__ == '__main__':
    main()
