"""R1995d: w-bracket test.

w_S = Z_{G/S} - R^{st}_{G/S} (forests where s,t are disconnected).
Bracket_w = sum_S eps_S w_S w_{S^c} = A - B + C.
If Bracket_w >= 0 (on the BL domain) then the unmarked 2-sum extension is proved:
Phi_{G1 glue G2} = A w^2 + (2A-B) r w + (A-B+C) r^2 with all three coeffs >= 0.
"""
import sys, random
sys.path.insert(0, '.')
from boundary_1992 import Z, Rst
from twosum_split_1992 import rand_side, glue, bracket, strip
from unmarked_adv_1992 import find_triple
from mechanism_1992 import AB
from b_c_structure import pmul, padd, psub

def nonneg(p):
    return all(x >= 0 for x in p)

def main():
    rng = random.Random(271828)
    tot = okw = 0
    ex = []
    # part 1: w-bracket on random sides (BL domain + arbitrary)
    for trial in range(300):
        n, edges = rand_side(rng)
        tr = find_triple(n, edges)
        if not tr:
            continue
        i, j, k = tr
        A, B, C = AB(n, edges, i, j, k)
        W = padd(psub(A, B), C)
        tot += 1
        if nonneg(W):
            okw += 1
        elif len(ex) < 5:
            ex.append((n, edges, (i, j, k), list(W)[:8]))
    print('w-bracket A-B+C nonneg:', okw, '/', tot)
    for e in ex:
        print('  fail:', e)

if __name__ == '__main__':
    main()
