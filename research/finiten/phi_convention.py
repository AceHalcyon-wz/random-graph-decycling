"""Pin down the Phi convention: five-term form (R1865-A) vs polar5 vs
   t*Phi = Delta(H) - Delta(H-g) + t^2 Delta(H/g)  (R1933-A)."""
import sys
sys.path.insert(0, '.')
from type_engine import five_types, polar5, delta_poly
from cone_edges_phi_verify import contract_full


def padd(a, b, s=1):
    L = max(len(a), len(b))
    return [(a[i] if i < len(a) else 0) + s * (b[i] if i < len(b) else 0) for i in range(L)]


def pmul(a, b):
    out = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            out[i + j] += x * y
    return out


def five_term(cH, cC):
    A, B, Bp, E, D = cH
    a, b, bp, e, d = cC
    Z = padd(padd(padd(A, B), padd(Bp, E)), D)
    t1 = pmul(e, Z)
    t2 = pmul(padd(B, E), bp)
    t3 = pmul(padd(Bp, E), b)
    t4 = pmul(padd(D, E, -1), padd(e, a))
    t5 = pmul(A, d)
    out = padd(padd(t1, t2), t3)
    out = padd(out, t4, -1)
    out = padd(out, t5, -1)
    return out


def main():
    import itertools
    n = 5
    edges = list(itertools.combinations(range(n), 2))
    u, v, w = 0, 1, 2
    gi = edges.index((0, 3))  # g = (0,3): exactly one terminal endpoint
    n2, e2, img = contract_full(n, edges, gi)
    cH = [[int(x) for x in p] for p in five_types(n, edges, u, v, w)]
    cC = [[int(x) for x in p] for p in five_types(n2, e2, img[u], img[v], img[w])]
    five = five_term(cH, cC)
    P = [int(x) for x in polar5(*cH, *cC)]
    dH = [int(x) for x in delta_poly(n, edges, u, v, w)[0]]
    ed = [x for i, x in enumerate(edges) if i != gi]
    dD = [int(x) for x in delta_poly(n, ed, u, v, w)[0]]
    dC = [int(x) for x in delta_poly(n2, e2, img[u], img[v], img[w])[0]]
    rhs = padd(padd(dH, [0, 0] + dC), dD, -1)
    print('cH', cH)
    print('cC', cC)
    print('five   ', five)
    print('polar5 ', P)
    print('2*five ', [2 * x for x in five])
    print('t*five ', [0] + five)
    print('rhs    ', rhs)
    L0 = max(len(five), len(P))
    f5 = five + [0] * (L0 - len(five)); pp = P + [0] * (L0 - len(P))
    print('five==polar5', f5 == pp, '| 2*five==polar5', [2 * x for x in f5] == pp)
    t5 = [0] + five
    L = max(len(t5), len(rhs))
    t5 += [0] * (L - len(t5)); rr = rhs + [0] * (L - len(rhs))
    print('t*five==rhs', t5 == rr, '| 2*t*five==rhs', [2 * x for x in t5] == rr)


if __name__ == '__main__':
    main()
