"""R1995c: look for an exact nonnegative decomposition of the unmarked extension.

Phi_G = z^2 A - z r B + r^2 C = A (z-r)^2 + z r (2A - B) + r^2 (C - A).
Test 2A-B >= 0 and C-A >= 0 coefficientwise on random sides.
Also test alternative: A z^2 + r[ r C - z B ] and A(z-r)^2 + z r(A-B) + r^2 C.
"""
import sys, random
sys.path.insert(0, '.')
from boundary_1992 import Z, Rst
from twosum_split_1992 import rand_side
from unmarked_adv_1992 import find_triple
from mechanism_1992 import AB
from b_c_structure import pmul, padd, psub

def nonneg(p):
    return all(x >= 0 for x in p)

def main():
    rng = random.Random(31415)
    tot = okA = okC = 0
    ex = []
    for trial in range(300):
        n, edges = rand_side(rng)
        tr = find_triple(n, edges)
        if not tr:
            continue
        i, j, k = tr
        A, B, C = AB(n, edges, i, j, k)
        d1 = psub(pmul([2], A), B)
        d2 = psub(C, A)
        tot += 1
        if nonneg(d1):
            okA += 1
        elif len(ex) < 4:
            ex.append(('2A-B<0', n, edges, (i, j, k), list(d1)[:8]))
        if nonneg(d2):
            okC += 1
        elif len(ex) < 8:
            ex.append(('C-A<0', n, edges, (i, j, k), list(d2)[:8]))
    print('cases', tot, ' 2A-B nonneg', okA, ' C-A nonneg', okC)
    for e in ex:
        print(' ', e)

if __name__ == '__main__':
    main()
