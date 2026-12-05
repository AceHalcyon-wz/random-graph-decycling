"""R1992e: does adding an unmarked 2-sum piece preserve (BL) coefficientwise?

G1 on BL domain (e,f adjacent, g != uw), G2 unmarked, G = G1 glue G2 at {s,t}.
Check Phi_G >= 0 coefficientwise for many random instances.
"""
import sys, random
sys.path.insert(0, '.')
from boundary_1992 import Z, Rst, rand_graph
from twosum_split_1992 import glue, bracket, strip, rand_side
from b_c_structure import padd, psub, pmul

def nonneg(p):
    return all(x >= 0 for x in p)

def main():
    rng = random.Random(31337)
    tot = bad = 0
    ex = []
    for trial in range(150):
        n1, e1 = rand_side(rng)
        m1 = len(e1)
        cand = [i for i in range(m1) if {e1[i][0], e1[i][1]} != {0, 1}]
        if len(cand) < 3:
            continue
        # find adjacent pair among candidate edges
        found = None
        for i in cand:
            a, b = e1[i]
            for j in cand:
                if j == i:
                    continue
                c, d = e1[j]
                if len({a, b} & {c, d}) != 1:
                    continue
                v = list({a, b} & {c, d})[0]
                u = a if b == v else b
                w = c if d == v else d
                for k in cand:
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
        n2, e2 = rand_side(rng)
        nG, eG = glue(n1, e1, n2, e2)
        B = bracket(nG, eG, i, j, k)
        tot += 1
        if not nonneg(B):
            bad += 1
            if len(ex) < 4:
                ex.append((n1, e1, (i, j, k), n2, e2, B[:8]))
    print('unmarked 2-sum extension: cases', tot, 'coefficientwise negative', bad)
    for e in ex:
        print(' bad:', e)

if __name__ == '__main__':
    main()
