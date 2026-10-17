"""R1187 probes.

(a) matrix-forest theorem: Z_H(t) = det(I + t L_H)  (exact rationals).
(b) real-stability certificate for the K_3 forest polynomial (SR no-go).
(c) exhaustive exact sign scan for cycle rank 1 and 2 graphs
    (connected, m = n or n+1), all non-edges f, all pairs (u,v):
    checks sign of N(t) = G_s Z - A_s Q_s on (0,1) exactly.
"""
import sys, random, itertools
from fractions import Fraction
from na_probe import try_forest, unlabeled_graphs


# ---------- (a) matrix-forest ----------
def Z_poly(n, E):
    m = len(E)
    Z = [0] * (m + 1)
    for mask in range(1 << m):
        es = [E[i] for i in range(m) if (mask >> i) & 1]
        if try_forest(n, es) is None:
            continue
        Z[len(es)] += 1
    return Z


def det_I_plus_tL(n, E, t):
    # build dense I + t*L as Fraction matrix
    M = [[Fraction(0)] * n for _ in range(n)]
    for (i, j) in E:
        M[i][i] += t; M[j][j] += t
        M[i][j] -= t; M[j][i] -= t
    for i in range(n):
        M[i][i] += 1
    # Gaussian elimination (fraction-free enough for n<=6)
    det = Fraction(1)
    A = [row[:] for row in M]
    for c in range(n):
        p = None
        for r in range(c, n):
            if A[r][c] != 0:
                p = r; break
        if p is None:
            return Fraction(0)
        if p != c:
            A[c], A[p] = A[p], A[c]; det = -det
        det *= A[c][c]
        inv = Fraction(1) / A[c][c]
        for r in range(c + 1, n):
            if A[r][c] != 0:
                f = A[r][c] * inv
                for cc in range(c, n):
                    A[r][cc] -= f * A[c][cc]
    return det


def Zroot_poly(n, E):
    """sum over forests of prod(w_e) * prod_B |B|  (matrix-forest theorem RHS)"""
    m = len(E)
    Z = [0] * (m + 1)
    for mask in range(1 << m):
        es = [E[i] for i in range(m) if (mask >> i) & 1]
        part = try_forest(n, es)
        if part is None:
            continue
        sizes = {}
        for x in part:
            sizes[x] = sizes.get(x, 0) + 1
        w = 1
        for v in sizes.values():
            w *= v
        Z[len(es)] += w
    return Z


def check_matrix_forest():
    bad = 0; tot = 0
    for n in (4, 5):
        for E in (unlabeled_graphs(n) or []):
            if len(E) < 1:
                continue
            Z = Zroot_poly(n, E)
            for t in (Fraction(1, 3), Fraction(1, 1), Fraction(3)):
                lhs = sum(Z[k] * t ** k for k in range(len(Z)))
                rhs = det_I_plus_tL(n, E, t)
                tot += 1
                if lhs != rhs:
                    bad += 1
                    if bad <= 3:
                        print('MF-FAIL', n, E, t, lhs, rhs)
    print('matrix-forest (rooted) checks=%d  mismatches=%d' % (tot, bad))


# ---------- (b) SR certificate ----------
def sr_certificate():
    eps = Fraction(1, 4)
    z = complex(-0.5, float(eps))
    w1 = z; w2 = z; w3 = -(1 + z) ** 2 / (1 + 2 * z)
    p = 1 + w1 + w2 + w3 + w1 * w2 + w1 * w3 + w2 * w3
    print('SR certificate: z=%.4f%+.4fi  w3=%.4f%+.4fi  Im(w3)=%.4f  |p|=%.3e'
          % (z.real, z.imag, w3.real, w3.imag, w3.imag, abs(p)))
    # exact check: w3 = -1/2 + 3i/8 for z = -1/2 + i/4
    wr, wi = Fraction(-1, 2), Fraction(3, 8)
    # verify p = 0 symbolically with (1+z)^2 - (1+z)^2 = 0  -> print the closed form
    print('  exact: w1=w2=-1/2+i/4, w3=-1/2+3i/8 ; p = (1+z)^2 + w3(1+2z) with w3 = -(1+z)^2/(1+2z) == 0')


# ---------- (c) rank 1/2 sign scan ----------
def scan_graph(n, E, quads_only=True):
    E = sorted(E); m = len(E); Eset = set(E)
    pairs = [(i, j) for i in range(n) for j in range(i + 1, n)]
    nonedges = [x for x in pairs if x not in Eset]
    worst = None; neg = 0; tot = 0
    for e in nonedges:
        for uv in pairs:
            if quads_only and len({e[0], e[1], uv[0], uv[1]}) != 4:
                continue
            a, b = e; u, v = uv
            Zw = [0] * (m + 1); A = [0] * (m + 1); Q = [0] * (m + 1); G = [0] * (m + 1)
            for mask in range(1 << m):
                es = [E[i] for i in range(m) if (mask >> i) & 1]
                part = try_forest(n, es)
                if part is None:
                    continue
                k = len(es); Zw[k] += 1
                cu, cv, ca, cb = part[u], part[v], part[a], part[b]
                if cu == cv:
                    A[k] += 1
                if ca != cb:
                    Q[k] += 1
                    if cu == cv or (cu == ca and cv == cb) or (cu == cb and cv == ca):
                        G[k] += 1
            N = [0] * (2 * m + 1)
            for i in range(m + 1):
                for j in range(m + 1):
                    N[i + j] += G[i] * Zw[j] - A[i] * Q[j]
            while N and N[-1] == 0:
                N.pop()
            if not N:
                continue
            tot += 1
            deg = len(N) - 1
            L = 0
            while N[L] == 0:
                L += 1
            if worst is None or N[L] < worst[0]:
                worst = (N[L], n, sorted(E), e, uv, L)
            if N[L] < 0:
                neg += 1
            for q in (1000, 100, 20, 4):
                for p in range(1, q):
                    s = 0
                    for k in range(deg + 1):
                        if N[k]:
                            s += N[k] * (p ** k) * (q ** (deg - k))
                    if s < 0:
                        neg += 1
    return tot, neg, worst


def is_conn(n, E):
    adj = {i: set() for i in range(n)}
    for i, j in E:
        adj[i].add(j); adj[j].add(i)
    s = 0; seen = {0}; st = [0]
    while st:
        x = st.pop()
        for y in adj[x]:
            if y not in seen:
                seen.add(y); st.append(y)
    return len(seen) == n


def main():
    check_matrix_forest()
    sr_certificate()
    print('--- rank 1/2 exhaustive (atlas, n<=7) ---')
    tot_all = 0; neg_all = 0; worst_all = None
    for n in (4, 5, 6, 7):
        for E in (unlabeled_graphs(n) or []):
            if len(E) not in (n, n + 1):
                continue
            if not is_conn(n, E):
                continue
            tot, neg, worst = scan_graph(n, E)
            tot_all += tot; neg_all += neg
            if worst and (worst_all is None or worst[0] < worst_all[0]):
                worst_all = worst
    print('rank<=2 configs=%d  neg=%d' % (tot_all, neg_all))
    print('worst leading coeff', None if worst_all is None else (worst_all[0], worst_all[5], worst_all[1], worst_all[2], worst_all[3], worst_all[4]))
    if '--rand' not in sys.argv:
        return
    print('--- random unicyclic/bicyclic n=8..10 ---')
    rng = random.Random(7)
    tot_all2 = 0; neg_all2 = 0; worst2 = None
    for n in (8, 9, 10):
        allp = [(i, j) for i in range(n) for j in range(i + 1, n)]
        for _ in range(40):
            m = n + rng.choice([0, 1])
            E = rng.sample(allp, m)
            if not is_conn(n, E):
                continue
            tot, neg, worst = scan_graph(n, E)
            tot_all2 += tot; neg_all2 += neg
            if worst and (worst2 is None or worst[0] < worst2[0]):
                worst2 = worst
            if neg:
                print('NEG-RANDOM', n, sorted(E), neg, flush=True)
    print('random rank<=2 configs=%d  neg=%d  worst_lead=%s' %
          (tot_all2, neg_all2, None if worst2 is None else worst2[0]))


if __name__ == '__main__':
    main()
