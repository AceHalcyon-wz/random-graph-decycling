"""R2002: K7 (BL+) batch -- several triples and terminal pairs.

e=(0,1), f=(1,2) fixed; g varies: (3,4), (1,3), (0,3), (2,3), (0,4).
Terminals s,t in {(5,6), (3,4), (0,3)} (avoiding st in {e,f,g}).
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

def run(n, e_edges, i, j, k, s, t):
    mp = {s: 0, t: 1}
    nxt = 2
    for v in range(n):
        if v not in mp:
            mp[v] = nxt; nxt += 1
    e = [(mp[a], mp[b]) for (a, b) in e_edges]
    A, B, C = AB(n, e, i, j, k)
    D = psub([2 * x for x in A], B)
    W = psub(padd(A, C), B)
    return (all(x >= 0 for x in A), all(x >= 0 for x in D), all(x >= 0 for x in W),
            strip(list(A)), strip(list(D)), strip(list(W)))

if __name__ == '__main__':
    n = 7
    base = K(n)
    i, j = base.index((0, 1)), base.index((1, 2))
    gs = [(3, 4), (1, 3), (0, 3), (2, 3), (0, 4)]
    sts = [(5, 6), (3, 4), (0, 3)]
    for g in gs:
        k = base.index(g)
        for (s, t) in sts:
            if {s, t} in ({0, 1}, set(base[i]), set(base[j]), set(g)):
                continue
            t0 = time.time()
            okA, okD, okW, A, D, W = run(n, base, i, j, k, s, t)
            print('g=%s s,t=%s: A %s 2A-B %s A-B+C %s  (%.1fs)' % (g, (s, t), okA, okD, okW, time.time() - t0))
            if not (okA and okD and okW):
                print('   FAIL A=', A[:8], '2A-B=', D[:8], 'AB+C=', W[:8])
    print('done')
