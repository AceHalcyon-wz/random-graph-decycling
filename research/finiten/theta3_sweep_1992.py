"""R1992 sweep: three-path theta closed form at first positions, a,b,c in [2,6]."""
import sys, math
sys.path.insert(0, '.')
from theta3_1992 import theta, phi_of, ZC, strip
from b_c_structure import pmul

def closed_form(a, b, c):
    A = [0] * (a + b - 2) + [math.comb(a + b - 2, k) for k in range(a + b - 1)]
    return pmul(pmul([2], A), pmul(ZC(c - 1), ZC(c)))

bad = tot = 0
for a in range(2, 7):
    for b in range(2, 7):
        for c in range(2, 7):
            n, edges, paths = theta(a, b, c)
            le = next(x[2] for x in edges if {x[0], x[1]} == {paths[0][0], paths[0][1]})
            lf = next(x[2] for x in edges if {x[0], x[1]} == {paths[1][0], paths[1][1]})
            lg = next(x[2] for x in edges if {x[0], x[1]} == {paths[2][0], paths[2][1]})
            ph = phi_of(n, edges, le, lf, lg)
            tot += 1
            if strip(ph) != strip(closed_form(a, b, c)):
                bad += 1
                if bad <= 3:
                    print('MISMATCH', (a, b, c))
print('first-position sweep a,b,c in [2,6]: cases', tot, 'mismatch', bad)
