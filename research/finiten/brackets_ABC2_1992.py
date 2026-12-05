"""R1992d: signs of A (Z,Z), B (mixed), C (R,R) brackets on the (BL) domain.

e=(u,v), f=(v,w) adjacent; g != uw, g distinct from e,f.
Phi_G = z2^2 A - z2 r2 B + r2^2 C for an unmarked 2-sum piece G2.
If A>=0, B<=0, C>=0 coefficientwise then Phi_G >= 0 termwise.
"""
import sys, random, itertools
sys.path.insert(0, '.')
from boundary_1992 import Z, Rst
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

def nonpos(p):
    return all(x <= 0 for x in p)

def rand_adj_graph(rng):
    n = rng.randint(5, 7)
    edges = []
    for v in range(1, n):
        edges.append((rng.randrange(v), v))
    for _ in range(rng.randint(1, n)):
        a = rng.randrange(n); b = rng.randrange(n)
        if a == b or {a, b} == {0, 1}:
            continue
        if (a, b) in edges or (b, a) in edges:
            continue
        edges.append((a, b))
    # ensure some adjacent pair not at s,t
    return n, edges

def main():
    rng = random.Random(5150)
    stat = {'A': [0, 0], 'Bnn': [0, 0], 'Bnp': [0, 0], 'C': [0, 0]}
    ex = []
    tot = 0
    for trial in range(160):
        n, edges = rand_adj_graph(rng)
        m = len(edges)
        for i in range(m):
            a, b = edges[i]
            if {a, b} == {0, 1}:
                continue
            for j in range(m):
                c, d = edges[j]
                if j == i:
                    continue
                if not (len({a, b} & {c, d}) == 1):
                    continue
                v = list({a, b} & {c, d})[0]
                u = a if b == v else b
                w = c if d == v else d
                if u == w:
                    continue
                for k in range(m):
                    if k in (i, j):
                        continue
                    x, y = edges[k]
                    if {x, y} == {u, w} or {x, y} == {0, 1}:
                        continue
                    A, B, C = brackets(n, edges, i, j, k)
                    tot += 1
                    stat['A'][0 if nonneg(A) else 1] += 1
                    stat['Bnn'][0 if nonneg(B) else 1] += 1
                    stat['Bnp'][0 if nonpos(B) else 1] += 1
                    stat['C'][0 if nonneg(C) else 1] += 1
                    if not nonneg(A) and len(ex) < 3:
                        ex.append(('A<0', n, edges, (i, j, k), A[:8]))
                    if not nonpos(B) and len(ex) < 6:
                        ex.append(('B>0', n, edges, (i, j, k), B[:8]))
    print('cases', tot)
    print('A nonneg/bad', stat['A'])
    print('B nonneg/bad', stat['Bnn'], ' B nonpos/bad', stat['Bnp'])
    print('C nonneg/bad', stat['C'])
    for e in ex:
        print(' ', e)

if __name__ == '__main__':
    main()
