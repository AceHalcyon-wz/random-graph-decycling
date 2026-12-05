"""R1995: adversarial unmarked-extension search.

For G1 on the BL domain with C (R,R-bracket) having negative coefficients,
add unmarked 2-sum pieces G2 (paths of length m, random graphs) and test
Phi_{G1 glue G2} >= 0 coefficientwise.  Also plain path ears.
"""
import sys, random
sys.path.insert(0, '.')
from boundary_1992 import Z, Rst
from twosum_split_1992 import glue, bracket, strip, rand_side
from b_c_structure import pmul, padd, psub

def nonneg(p):
    return all(x >= 0 for x in p)

def brackets(n, edges, i, j, k):
    def z(*c):
        return Z(n, edges, contract=c)
    def r(*c):
        return Rst(n, edges, 0, 1, contract=c)
    C = psub(padd(pmul(r(i), r(j, k)), pmul(r(j), r(i, k))),
             padd(pmul(r(k), r(i, j)), pmul(r(), r(i, j, k))))
    return C

def find_triple(n, edges, rng=None):
    m = len(edges)
    cand = [t for t in range(m) if {edges[t][0], edges[t][1]} != {0, 1}]
    for i in cand:
        a, b = edges[i]
        for j in cand:
            if j == i:
                continue
            c, d = edges[j]
            if len({a, b} & {c, d}) != 1:
                continue
            v = list({a, b} & {c, d})[0]
            u = a if b == v else b
            w = c if d == v else d
            for k in cand:
                if k in (i, j):
                    continue
                x, y = edges[k]
                if {x, y} == {u, w}:
                    continue
                return (i, j, k)
    return None

def path_side(m, seed_off=100):
    # vertices 0,1 terminals; internal 2..m ; edges (0,2),(2,3),...,(m,1)
    if m == 1:
        return 2, [(0, 1)]
    e = [(0, 2)] + [(v - 1, v) for v in range(3, m + 1)] + [(m, 1)]
    return m + 1, e

def main():
    rng = random.Random(112233)
    neg_side = 0
    tested = 0
    bad = 0
    ex = []
    for trial in range(400):
        n1, e1 = rand_side(rng)
        tr = find_triple(n1, e1)
        if not tr:
            continue
        i, j, k = tr
        C = brackets(n1, e1, i, j, k)
        if nonneg(C):
            continue
        neg_side += 1
        for m in (1, 2, 3, 4):
            n2, e2 = path_side(m)
            nG, eG = glue(n1, e1, n2, e2)
            B = bracket(nG, eG, i, j, k)
            tested += 1
            if not nonneg(B):
                bad += 1
                if len(ex) < 4:
                    ex.append((n1, e1, (i, j, k), m, strip(list(B))[:8]))
        n2, e2 = rand_side(rng)
        nG, eG = glue(n1, e1, n2, e2)
        B = bracket(nG, eG, i, j, k)
        tested += 1
        if not nonneg(B):
            bad += 1
            if len(ex) < 4:
                ex.append((n1, e1, (i, j, k), 'rand', strip(list(B))[:8]))
    print('sides with C negative:', neg_side, ' extensions tested:', tested, ' negative Phi:', bad)
    for e in ex:
        print(' bad:', e)

if __name__ == '__main__':
    main()
