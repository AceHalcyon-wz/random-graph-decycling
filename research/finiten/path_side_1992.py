"""R1993: path-side 2-sum theorem for (BL).

G = P_a glue G2 at {s,t}, P_a an s-t path whose a edges all lie on the path.
e,f = adjacent edges of P_a (sharing internal vertex v), g != uw.

(i)  g in P_a:  Phi_G = (1+2t)[t(1+t)]^{a-3} * Z_{G2} * R^{st}_{G2}
(ii) g in G2  :  Phi_G = t^{a-2}(1+t)^{a-2} * ( Z_{G2} R_{G2,g} + R_{G2} Z_{G2,g} )

Both are coefficientwise nonnegative, so (BL) holds for all such G.
Gate: random G2 (not a cycle), a in [3,7], all positions.
"""
import sys, random, math
sys.path.insert(0, '.')
from boundary_1992 import Z, Rst
from b_c_structure import pmul, padd, psub
from twosum_split_1992 import bracket

def strip(p):
    p = list(p)
    while len(p) > 1 and p[-1] == 0:
        p.pop()
    return p

def build(a, n2, e2):
    # path vertices PV = [0, 2, 3, ..., a, 1]; edge j = (PV[j], PV[j+1])
    PV = [0] + list(range(2, a + 1)) + [1]
    edges = [(PV[j], PV[j + 1]) for j in range(a)]
    shift = a - 1
    mp = {0: 0, 1: 1}
    for v in range(2, n2):
        mp[v] = v + shift
    g2 = [(mp[x], mp[y]) for (x, y) in e2]
    off = len(edges)
    edges.extend(g2)
    nG = 1 + 1 + (a - 1) + (n2 - 2)
    return nG, edges, off, PV

def rand_g2(rng, nlo=3, nhi=6):
    n = rng.randint(nlo, nhi)
    e = []
    for v in range(1, n):
        e.append((rng.randrange(v), v))
    for _ in range(rng.randint(0, n)):
        a = rng.randrange(n); b = rng.randrange(n)
        if a == b or {a, b} == {0, 1}:
            continue
        if (a, b) in e or (b, a) in e:
            continue
        e.append((a, b))
    return n, e

def main():
    rng = random.Random(2468)
    tot_i = bad_i = tot_ii = bad_ii = 0
    for trial in range(90):
        a = rng.randint(3, 7)
        n2, e2 = rand_g2(rng)
        nG, edges, off, PV = build(a, n2, e2)
        # case (i): e,f adjacent at positions p,p+1; g at q outside
        for p in range(a - 1):
            for q in range(a):
                if q in (p, p + 1):
                    continue
                Phi = bracket(nG, edges, p, p + 1, q)
                Zg = Z(n2, e2)
                Rg = Rst(n2, e2, 0, 1)
                A = [1, 2]
                for _ in range(a - 3):
                    A = pmul(A, [0, 1, 1])
                pred = pmul(A, pmul(Zg, Rg))
                tot_i += 1
                if strip(Phi) != strip(pred):
                    bad_i += 1
                    if bad_i <= 3:
                        print('case i mismatch', a, p, q, strip(Phi)[:8], strip(pred)[:8])
        # case (ii): e,f adjacent on path; g internal to G2
        for p in range(a - 1):
            u, w = PV[p], PV[p + 2]
            for gi in range(len(e2)):
                x, y = e2[gi]
                if {x, y} == {0, 1}:
                    continue
                if {x, y} == {u, w}:
                    continue
                Phi = bracket(nG, edges, p, p + 1, off + gi)
                Z0 = Z(n2, e2)
                R0 = Rst(n2, e2, 0, 1)
                Zg = Z(n2, e2, contract=(gi,))
                Rg = Rst(n2, e2, 0, 1, contract=(gi,))
                pref = [0] * (a - 2) + [math.comb(a - 2, k) for k in range(a - 1)]
                pred = pmul(pref, padd(pmul(Z0, Rg), pmul(R0, Zg)))
                tot_ii += 1
                if strip(Phi) != strip(pred):
                    bad_ii += 1
                    if bad_ii <= 3:
                        print('case ii mismatch', a, p, gi, strip(Phi)[:8], strip(pred)[:8])
    print('case (i)  all on path : cases', tot_i, 'mismatch', bad_i)
    print('case (ii) g in G2     : cases', tot_ii, 'mismatch', bad_ii)

if __name__ == '__main__':
    main()
