"""R1995b: mechanism search for unmarked extension.

Phi_G = z^2 A - z r B + r^2 C.  Test whether r*C - z*B >= 0 coefficientwise
(which would give Phi_G >= z^2 A >= 0), and variants.
"""
import sys, random
sys.path.insert(0, '.')
from boundary_1992 import Z, Rst
from twosum_split_1992 import glue, bracket, strip, rand_side
from unmarked_adv_1992 import find_triple, path_side
from b_c_structure import pmul, padd, psub

def nonneg(p):
    return all(x >= 0 for x in p)

def AB(n, edges, i, j, k):
    def z(*c):
        return Z(n, edges, contract=c)
    def r(*c):
        return Rst(n, edges, 0, 1, contract=c)
    A = psub(padd(pmul(z(i), z(j, k)), pmul(z(j), z(i, k))),
             padd(pmul(z(k), z(i, j)), pmul(z(), z(i, j, k))))
    B = psub(padd(pmul(z(i), r(j, k)), pmul(z(j), r(i, k))),
             padd(pmul(z(k), r(i, j)), pmul(z(), r(i, j, k))))
    B = padd(B, psub(padd(pmul(r(i), z(j, k)), pmul(r(j), z(i, k))),
                     padd(pmul(r(k), z(i, j)), pmul(r(), z(i, j, k)))))
    C = psub(padd(pmul(r(i), r(j, k)), pmul(r(j), r(i, k))),
             padd(pmul(r(k), r(i, j)), pmul(r(), r(i, j, k))))
    return A, B, C

def main():
    rng = random.Random(998877)
    tot = ok1 = 0
    ex = []
    for trial in range(250):
        n1, e1 = rand_side(rng)
        tr = find_triple(n1, e1)
        if not tr:
            continue
        i, j, k = tr
        A, B, C = AB(n1, e1, i, j, k)
        for m in (1, 2, 3, 4, 5):
            n2, e2 = path_side(m)
            z = Z(n2, e2)
            r = Rst(n2, e2, 0, 1)
            diff = psub(pmul(r, C), pmul(z, B))
            tot += 1
            if nonneg(diff):
                ok1 += 1
            elif len(ex) < 5:
                ex.append((n1, e1, (i, j, k), m, strip(list(diff))[:8]))
        n2, e2 = rand_side(rng)
        z = Z(n2, e2)
        r = Rst(n2, e2, 0, 1)
        diff = psub(pmul(r, C), pmul(z, B))
        tot += 1
        if nonneg(diff):
            ok1 += 1
        elif len(ex) < 5:
            ex.append((n1, e1, (i, j, k), 'rand', strip(list(diff))[:8]))
    print('r*C - z*B coefficientwise nonneg:', ok1, '/', tot)
    for e in ex:
        print(' fail:', e)

if __name__ == '__main__':
    main()
