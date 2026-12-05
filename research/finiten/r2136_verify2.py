"""R2136 verification round 2:
 (i) per-bucket coefficient identity P(mu) - N(mu) == [x^mu] Delta_ef  (validates the slot table);
 (ii) bucket-size statistics: max N, any N>P;
 (iii) anatomy of |A|=2 moves that are NOT 2-stars.
"""
import sys
from itertools import combinations

sys.path.insert(0, '.')


def acyclic(n, E, S):
    par = list(range(n))

    def f(x):
        while par[x] != x:
            par[x] = par[par[x]]
            x = par[x]
        return x
    for i in S:
        a, b = E[i]
        ra, rb = f(a), f(b)
        if ra == rb:
            return False
        par[ra] = rb
    return True


def cls_of(n, E, F, u, v, w):
    par = list(range(n))

    def f(x):
        while par[x] != x:
            par[x] = par[par[x]]
            x = par[x]
        return x
    for i in F:
        a, b = E[i]
        ra, rb = f(a), f(b)
        if ra != rb:
            par[ra] = rb
    x = f(u) == f(v)
    y = f(v) == f(w)
    if x and y:
        return '5'
    if x:
        return 'uv'
    if y:
        return 'vw'
    if f(u) == f(w):
        return 'uw'
    return '1'


W = {frozenset(('1', 'uw')): 1, frozenset(('uv', 'vw')): 1, frozenset(('uv', 'uw')): 1,
     frozenset(('vw', 'uw')): 1, frozenset(('uw', 'uw')): 1}


def main():
    graphs = {
        'C5': (5, [(i, (i + 1) % 5) for i in range(5)], (0, 1, 2)),
        'W4': (5, [(0, 1), (1, 2), (2, 3), (3, 0), (0, 4), (1, 4), (2, 4), (3, 4)], (0, 1, 2)),
        'K33': (6, [(a, 3 + b) for a in range(3) for b in range(3)], (0, 1, 3)),
        'prism': (6, [(0, 1), (1, 2), (2, 0), (3, 4), (4, 5), (5, 3), (0, 3), (1, 4), (2, 5)], (0, 1, 3)),
        'C3': (3, [(0, 1), (1, 2), (0, 2)], (0, 1, 2)),
    }
    for name, (n, E, (u, v, w)) in graphs.items():
        Fs = [frozenset(S) for r in range(len(E) + 1)
              for S in combinations(range(len(E)), r) if acyclic(n, E, S)]
        cls = {F: cls_of(n, E, F, u, v, w) for F in Fs}
        Fset = set(Fs)
        # Delta via class sums, multiset product
        def pmul(P, Q):
            R = {}
            for a, ca in P.items():
                for b, cb in Q.items():
                    k = tuple(sorted(a + b))
                    R[k] = R.get(k, 0) + ca * cb
            return R
        def padd(*Ps):
            R = {}
            for P in Ps:
                for k, c in P.items():
                    R[k] = R.get(k, 0) + c
            return {k: c for k, c in R.items() if c}
        sums = {c: {} for c in ('1', 'uv', 'vw', 'uw', '5')}
        z10 = {}; z01 = {}; z00 = {}; z11 = {}
        for F in Fs:
            m = tuple(sorted(F))
            c = cls[F]
            sums[c][m] = sums[c].get(m, 0) + 1
            z00[m] = z00.get(m, 0) + 1
            if c in ('1', 'uw', 'vw'):
                z10[m] = z10.get(m, 0) + 1
            if c in ('1', 'uv', 'uw'):
                z01[m] = z01.get(m, 0) + 1
            if c == '1':
                z11[m] = z11.get(m, 0) + 1
        Delta = padd(pmul(z10, z01), {k: -c for k, c in pmul(z00, z11).items()})
        # buckets (unordered-pair bookkeeping, each orbit counted once)
        import collections
        per = collections.defaultdict(lambda: [0, 0])  # mu -> [N, P]
        for i, F in enumerate(Fs):
            for j in range(i, len(Fs)):
                G = Fs[j]
                mu = tuple(sorted(list(F) + list(G)))
                a, b = cls[F], cls[G]
                if i == j:
                    wt = 1 if a == 'uw' else 0
                    if wt:
                        per[mu][1] += wt
                    continue
                if (a == '1' and b == '5') or (a == '5' and b == '1'):
                    per[mu][0] += 1
                    continue
                key = frozenset((a, b)) if a != b else frozenset((a,))
                wt = 0
                if a == b == 'uw':
                    wt = 2
                elif a != b and key in W:
                    wt = W[key]
                if wt:
                    per[mu][1] += wt
        bad = 0
        for mu, (N, P) in per.items():
            coef = Delta.get(mu, 0)
            if coef != P - N:
                bad += 1
                if bad < 4:
                    print('   COEF MISMATCH', name, [E[i] for i in mu], 'N,P,coef=', N, P, coef)
        maxN = max(N for N, P in per.values())
        over = sum(1 for N, P in per.values() if N > P)
        nz = sum(1 for mu, (N, P) in per.items() if N)
        print(f'{name}: buckets={len(per)} with-bad={nz} maxN={maxN} N>P={over} '
              f'coef-mismatch={bad} negDeltaCoeffs={sum(1 for c in Delta.values() if c < 0)}')
        # |A|=2 anatomy for K33 / prism
        if name in ('K33', 'prism'):
            nons = []
            for F in Fs:
                if cls[F] != '1':
                    continue
                for G in Fs:
                    if cls[G] != '5':
                        continue
                    single = False
                    for e in sorted(G - F):
                        if acyclic(n, E, F | {e}):
                            cA = cls_of(n, E, F | {e}, u, v, w)
                            cB = cls_of(n, E, G - {e}, u, v, w)
                            key = frozenset((cA, cB)) if cA != cB else frozenset((cA,))
                            if cA != cB and key in W:
                                single = True
                                break
                    if single:
                        continue
                    for A in combinations(sorted(G - F), 2):
                        A = frozenset(A)
                        if not acyclic(n, E, F | A):
                            continue
                        cA = cls_of(n, E, F | A, u, v, w)
                        cB = cls_of(n, E, G - A, u, v, w)
                        key = frozenset((cA, cB)) if cA != cB else frozenset((cA,))
                        if cA != cB and key in W:
                            common = set(E[list(A)[0]]) & set(E[list(A)[1]])
                            nons.append((sorted(F), sorted(G), sorted(A), bool(common)))
            nstar = sum(1 for t in nons if t[3])
            print(f'   |A|=2 moves={len(nons)} 2-star={nstar} non-star={len(nons)-nstar}')
            for t in [t for t in nons if not t[3]][:6]:
                print('      NONSTAR F=', [E[i] for i in t[0]], 'G=', [E[i] for i in t[1]],
                      'A=', [E[i] for i in t[2]])


if __name__ == '__main__':
    main()
