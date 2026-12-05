"""R2001: (BL+) on K_7 (the first dimension where Kahn k=2 counterexamples were sought).

Configuration: e=(0,1), f=(1,2), g=(3,4) (g disjoint from u,w, v).
Computes A, 2A-B, A-B+C via brute-force forest counts.  Slow (2^21) -- run in background.
"""
import sys, time
sys.path.insert(0, '.')
from mechanism_1992 import AB
from b_c_structure import padd, psub

def K(n):
    return [(a, b) for a in range(n) for b in range(a + 1, n)]

def strip(p):
    p = list(p)
    while len(p) > 1 and p[-1] == 0:
        p.pop()
    return p

if __name__ == '__main__':
    n = 7
    e = K(n)
    i = e.index((0, 1)); j = e.index((1, 2)); k = e.index((3, 4))
    t0 = time.time()
    A, B, C = AB(n, e, i, j, k)
    D = psub([2 * x for x in A], B)
    W = psub(padd(A, C), B)
    print('K7 A      =', strip(list(A)))
    print('K7 2A-B   =', strip(list(D)))
    print('K7 A-B+C  =', strip(list(W)))
    print('nonneg:', all(x >= 0 for x in A), all(x >= 0 for x in D), all(x >= 0 for x in W))
    print('time %.1fs' % (time.time() - t0))
