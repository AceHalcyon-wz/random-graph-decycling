"""R2035b: per-multiset test of the sufficient condition behind the connection form.

For H with edge weights symbolic, write Delta = sum over ordered pairs (F1,F2) of forests
  [X(F1)Y(F2) + C(F2) - 2D(F2)] * x^{F1+F2},   X=1[u~v], Y=1[v~w], C=1[u~w], D=XYZ.
Per multiset m: coeff(m) = A(m) + Cc(m) - 2B(m), where
  A(m)  = #{(F1,F2): F1+F2=m as exponent vector, X(F1)=Y(F2)=1}
  Cc(m) = #{(F1,F2): C(F2)=1}
  B(m)  = #{(F1,F2): D(F2)=1}
Since Cc(m) >= B(m) pointwise, A(m) >= B(m) would be a SUFFICIENT condition (strong route).
Test: min over m of (A-B) and of (A+Cc-2B).
"""
import sys, random, itertools
from collections import defaultdict
sys.path.insert(0, '.')
from mtp_2012 import forests_masks

K4 = [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)]
C4 = [(0, 1), (1, 2), (2, 3), (3, 0)]
K4m = [(0, 1), (0, 2), (1, 2), (2, 3), (1, 3)]
W4 = [(0, 1), (1, 2), (2, 3), (3, 0), (0, 4), (1, 4)]
K33 = [(a, 3 + b) for a in range(3) for b in range(3)]


def sig(n, edges, mask, tp):
    par = list(range(n))
    def find(x):
        while par[x] != x:
            par[x] = par[par[x]]
            x = par[x]
        return x
    for i, (a, b) in enumerate(edges):
        if (mask >> i) & 1:
            ra, rb = find(a), find(b)
            if ra != rb:
                par[ra] = rb
    return all(find(t) == find(tp[0]) for t in tp)


def run(name, n, E, triple):
    u, v, w = triple
    m = len(E)
    fs = forests_masks(n, E)
    info = []
    for mask in fs:
        vec = tuple((mask >> i) & 1 for i in range(m))
        X = sig(n, E, mask, (u, v))
        Y = sig(n, E, mask, (v, w))
        C = sig(n, E, mask, (u, w))
        D = sig(n, E, mask, (u, v, w))
        assert D == (X and Y)
        info.append((vec, X, Y, C, D))
    A = defaultdict(int)
    Cc = defaultdict(int)
    B = defaultdict(int)
    for (v1, X1, Y1, C1, D1) in info:
        for (v2, X2, Y2, C2, D2) in info:
            mv = tuple(a + b for a, b in zip(v1, v2))
            if X1 and Y2:
                A[mv] += 1
            if C2:
                Cc[mv] += 1
            if D2:
                B[mv] += 1
    keys = set(A) | set(B) | set(Cc)
    minAB = min(A[k] - B[k] for k in keys)
    minTot = min(A[k] + Cc[k] - 2 * B[k] for k in keys)
    nAB = sum(1 for k in keys if A[k] < B[k])
    print('%-6s triple=%s m=%d  min(A-B)=%3d  min(A+C-2B)=%3d  multiset-with-A<B=%d/%d' %
          (name, triple, m, minAB, minTot, nAB, len(keys)), flush=True)
    return minAB, minTot


if __name__ == '__main__':
    tests = [('C4', 4, C4), ('K4m', 4, K4m), ('K4', 4, K4), ('K33', 6, K33)]
    for nm, n, E in tests:
        for tp in list(itertools.combinations(range(n), 3))[:5]:
            run(nm, n, E, tp)
    rng = random.Random(7)
    worst = (10 ** 9, 10 ** 9)
    for trial in range(16):
        n = rng.randint(4, 6)
        allE = [(a, b) for a in range(n) for b in range(a + 1, n)]
        rng.shuffle(allE)
        m = min(len(allE), rng.randint(3, 7))
        E = allE[:m]
        tp = tuple(rng.sample(range(n), 3))
        a, b = run('r%d' % trial, n, E, tp)
        worst = (min(worst[0], a), min(worst[1], b))
    print('WORST over random: min(A-B)=%d min(A+C-2B)=%d' % worst, flush=True)
