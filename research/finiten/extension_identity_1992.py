"""R1995: end-to-end check of the unmarked-extension identity.

Phi_{G1 glue G2} = w^2 A + r w (2A-B) + r^2 (A-B+C),  w = Z_{G2} - R_{G2}, r = R_{G2},
A,B,C = (Z,Z), mixed, (R,R) brackets of G1.  Verify identity against engine and
all three coefficients >= 0 coefficientwise on the BL domain.
"""
import sys, random
sys.path.insert(0, '.')
from boundary_1992 import Z, Rst
from twosum_split_1992 import glue, bracket, strip, rand_side
from unmarked_adv_1992 import find_triple, path_side
from mechanism_1992 import AB
from b_c_structure import pmul, padd, psub, psub as _ps

def nonneg(p):
    return all(x >= 0 for x in p)

def main():
    rng = random.Random(555777)
    ident_ok = ident_bad = 0
    coeff_ok = [0, 0, 0]
    tot = 0
    ex = []
    for trial in range(200):
        n1, e1 = rand_side(rng)
        tr = find_triple(n1, e1)
        if not tr:
            continue
        i, j, k = tr
        A, B, C = AB(n1, e1, i, j, k)
        for choice in ('p1', 'p3', 'rand'):
            if choice == 'p1':
                n2, e2 = path_side(1)
            elif choice == 'p3':
                n2, e2 = path_side(3)
            else:
                n2, e2 = rand_side(rng)
            z = Z(n2, e2)
            r = Rst(n2, e2, 0, 1)
            w = psub(z, r)
            nG, eG = glue(n1, e1, n2, e2)
            Phi = bracket(nG, eG, i, j, k)
            pred = padd(padd(pmul(pmul(w, w), A), pmul(pmul(r, w), psub(pmul([2], A), B))),
                        pmul(pmul(r, r), padd(psub(A, B), C)))
            tot += 1
            if strip(list(Phi)) == strip(list(pred)):
                ident_ok += 1
            else:
                ident_bad += 1
                if len(ex) < 3:
                    ex.append(('identity', n1, e1, (i, j, k), choice, strip(list(Phi))[:8], strip(list(pred))[:8]))
            for idx, poly in enumerate([A, psub(pmul([2], A), B), padd(psub(A, B), C)]):
                if nonneg(poly):
                    coeff_ok[idx] += 1
                elif len(ex) < 6:
                    ex.append(('coeff%d' % idx, n1, e1, (i, j, k), list(poly)[:8]))
    print('identity: ok', ident_ok, 'bad', ident_bad)
    print('coeff A / 2A-B / A-B+C nonneg:', coeff_ok, '/', tot)
    for e in ex:
        print(' ', e)

if __name__ == '__main__':
    main()
