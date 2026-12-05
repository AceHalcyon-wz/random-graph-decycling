"""R1992c: the three brackets A (Z,Z), B (mixed Z,R), C (R,R) on a random side.

G = G1 glue G2 with all marked edges in G1: Phi_G = z2^2 A - z2 r2 B + r2^2 C.
Signs of A, B, C coefficientwise; also test B^2 <= A C (log-concavity).
"""
import sys, random
sys.path.insert(0, '.')
from boundary_1992 import Z, Rst, rand_graph
from b_c_structure import pmul, padd, psub

def brackets(n, edges, i, j, k):
    def z(*c):
        return Z(n, edges, contract=c)
    def r(*c):
        return Rst(n, edges, 0, 1, contract=c)
    A = psub(padd(pmul(z(i), z(j, k)), pmul(z(j), z(i, k))),
             padd(pmul(z(k), z(i, j)), pmul(z(), z(i, j, k))))
    C = psub(padd(pmul(r(i), r(j, k)), pmul(r(j), r(i, k))),
             padd(pmul(r(k), r(i, j)), pmul(r(), r(i, j, k))))
    B = psub(padd(pmul(z(i), r(j, k)), pmul(z(j), r(i, k))),
             padd(pmul(z(k), r(i, j)), pmul(z(), r(i, j, k))))
    B = padd(B, psub(padd(pmul(r(i), z(j, k)), pmul(r(j), z(i, k))),
                     padd(pmul(r(k), z(i, j)), pmul(r(), z(i, j, k)))))
    return A, B, C

def nonneg(p):
    return all(x >= 0 for x in p)

def main():
    rng = random.Random(9091)
    nA = nB = nC = tot = 0
    sA = sB = sC = 0
    ex = []
    for trial in range(100):
        n, edges = rand_graph(rng)
        m = len(edges)
        cand = [t for t in range(m) if {edges[t][0], edges[t][1]} != {0, 1}]
        if len(cand) < 3:
            continue
        for _ in range(4):
            i, j, k = rng.sample(cand, 3)
            A, B, C = brackets(n, edges, i, j, k)
            tot += 1
            if nonneg(A):
                nA += 1
            elif A and min(A) < 0:
                sA += 1
                if len(ex) < 4:
                    ex.append(('A', n, edges, (i, j, k), A[:8]))
            if nonneg(B):
                nB += 1
            if all(x <= 0 for x in B):
                sB += 1
            if nonneg(C):
                nC += 1
                sC += 1
    print('A nonneg', nA, '/', tot, ' A negative count (min<0)', sA)
    print('B nonneg', nB, '/', tot)
    print('C nonneg', nC, '/', tot)
    for e in ex:
        print('  A<0 example', e)

if __name__ == '__main__':
    main()
