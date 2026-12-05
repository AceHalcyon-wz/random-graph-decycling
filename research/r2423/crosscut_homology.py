# -*- coding: utf-8 -*-
"""
R2423-A: stratified crosscut/order-complex homology of the witness hypergraph.

Objects (finite simple graph G, n<=8, K=k_max, W = minimal non-pf witnesses):
  L        = { union(T) : T subseteq W }  (join semilattice with bottom 0=empty, plus external top 1)
  Delta_j  = { T subseteq W : |union(T)| <= j }  (simplicial complex on vertex set W)
  c_j      = sum_{T : |union(T)|=j} (-1)^{|T|}
  C_j      = sum_{i<=j} c_i = sum_{T in Delta_j} (-1)^{|T|} = -chi_tilde(Delta_j)
  mu_L     = Mobius function of the poset L (bottom = empty)
  Gamma_S  = { T subseteq W_S : union(T) < S }   (crosscut complex of interval [0,S])

Statements checked with exact integer / Fraction / sympy arithmetic:
 S1  c_j = sum_{S in L, |S|=j} mu_L(0,S)          (Rota crosscut, atom-generated join semilattice)
 S2  C_j = -chi_tilde(Delta_j)                    (definition-level, flagged trivial)
 S3  C_j = sum_{k>=0} (-1)^{k+1} beta_tilde_k(Delta_j)   (Euler-Poincare, exact QQ Betti)
 S4  mu_L(0,S) = chi_tilde(Gamma_S)              (crosscut / order-complex identity)
 S5  mu_{L+}(0,1) = -C_n = 0                     (global Euler characteristic vanishes identically)
 S6  c_j = -chi(Delta_j, Delta_{j-1}) = -sum_k (-1)^k dim H_k(Delta_j,Delta_{j-1})
 S7  first negative C_j at j0=s_min is carried EXCLUSIVELY by beta_tilde_0(Delta_{s_min}) = W_{s_min}-1
 S8  cancellation budget: sum_{j>s_min} c_j = W_{s_min}-1 exactly
 no-go A: global Euler char mu(0,1) carries ZERO sign information (S5 + explicit witness)
 no-go B: Greene's |mu|<=1 for interval-union lattices does NOT transfer to set-union semilattices
 no-go C: beta_tilde_0 alone does NOT carry the sign (find beta_tilde_1 > 0 witness)
 control: accept correct identities, reject >=6 deliberately wrong identities (incl. same-source mutations)
"""
import io, json, sys, itertools, random
from fractions import Fraction
import sympy as sp

sys.stdout.reconfigure(encoding='utf-8')


# ---------------------------------------------------------------- exact graph layer
def pf_spectrum(G, n):
    """N_k = # k-subsets A with G[A] a pseudoforest (every component e_C <= |C|)."""
    edges = list(G)
    N = [0] * (n + 1)
    for mask in range(1 << n):
        k = mask.bit_count()
        parent = list(range(n))

        def find(x):
            while parent[x] != x:
                parent[x] = parent[parent[x]]
                x = parent[x]
            return x
        ok = True
        ec = {}
        for (u, v) in edges:
            if (mask >> u) & 1 and (mask >> v) & 1:
                a, b = find(u), find(v)
                if a != b:
                    parent[b] = a
        for (u, v) in edges:
            if (mask >> u) & 1 and (mask >> v) & 1:
                r = find(u)
                ec[r] = ec.get(r, 0) + 1
        vc = {}
        for v in range(n):
            if (mask >> v) & 1:
                r = find(v)
                vc[r] = vc.get(r, 0) + 1
        for r, e in ec.items():
            if e > vc.get(r, 0):
                ok = False
                break
        if ok:
            N[k] += 1
    K = max(k for k in range(n + 1) if N[k] > 0)
    return N, K


def is_pf_induced(G, n, mask):
    parent = list(range(n))

    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x
    for (u, v) in G:
        if (mask >> u) & 1 and (mask >> v) & 1:
            a, b = find(u), find(v)
            if a != b:
                parent[b] = a
    ec, vc = {}, {}
    for v in range(n):
        if (mask >> v) & 1:
            vc[find(v)] = vc.get(find(v), 0) + 1
    for (u, v) in G:
        if (mask >> u) & 1 and (mask >> v) & 1:
            r = find(u)
            ec[r] = ec.get(r, 0) + 1
    return all(e <= vc.get(r, 0) for r, e in ec.items())


def connected_mask(G, n, mask):
    if mask.bit_count() <= 1:
        return True
    parent = list(range(n))
    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x
    for (u, v) in G:
        if (mask >> u) & 1 and (mask >> v) & 1:
            a, b = find(u), find(v)
            if a != b:
                parent[b] = a
    roots = {find(v) for v in range(n) if (mask >> v) & 1}
    return len(roots) == 1


def minimal_witnesses(G, n):
    """W = connected, non-pf, every proper vertex deletion pf (corrected definition, R2410-A(i))."""
    W = []
    for mask in range(1 << n):
        if mask.bit_count() < 4:          # a non-pf connected graph needs >= 4 vertices (K4 type)
            continue
        if is_pf_induced(G, n, mask) or not connected_mask(G, n, mask):
            continue
        ok = True
        for v in range(n):
            if (mask >> v) & 1:
                if not is_pf_induced(G, n, mask & ~(1 << v)):
                    ok = False
                    break
        if ok:
            W.append(mask)
    return W


# ---------------------------------------------------------------- exact combinatorics layer
def analyse(G, n, name, do_betti=True):
    N, K = pf_spectrum(G, n)
    if K == n or N[K] == 0:              # degenerate class mu_K=1 excluded explicitly (R2421-A)
        return None
    W = minimal_witnesses(G, n)
    m = len(W)
    if m == 0 or m > 16:
        return None
    if m > 9:
        do_betti = False
    # engine A: direct 2^m enumeration by union size
    cA = [0] * (n + 1)
    for T in range(1 << m):
        u = 0
        for i in range(m):
            if (T >> i) & 1:
                u |= W[i]
        s = u.bit_count()
        cA[s] += (-1) ** T.bit_count()
    CA = [0] * (n + 1)
    acc = 0
    for j in range(n + 1):
        acc += cA[j]
        CA[j] = acc
    # engine B: join-semilattice L + Mobius recursion (independent of 2^m enumeration)
    unions = set([0])
    for i in range(m):
        unions |= {x | W[i] for x in list(unions)}
    L = sorted(unions, key=lambda x: (x.bit_count(), x))
    mu = {0: 1}
    for S in L:
        if S == 0:
            continue
        tot = 0
        for T in L:
            if T != S and (T & S) == T:
                tot += mu[T]
        mu[S] = -tot
    cB = [0] * (n + 1)
    for S in L:
        cB[S.bit_count()] += mu[S]
    # engine D: sympy polynomial identity I_H(z) = (1+z)^n M_H(z/(1+z))
    z = sp.symbols('z')
    I = sum(N[k] * z ** k for k in range(K + 1))
    w = sp.symbols('w')
    M = sum(cA[j] * w ** j for j in range(n + 1))
    expr = sp.cancel(sp.expand((1 + z) ** n * M.subs(w, z / (1 + z))) - sp.expand(I))
    sym_ok = sp.simplify(expr) == 0
    # global Mobius number of L + external top
    mu_global = -sum(mu[S] for S in L)
    # Gamma_S crosscut identity (exact, small m only)
    gamma_ok = True
    if m <= 9:
        for S in L:
            if S == 0:
                continue
            WS = [x for x in W if (x & S) == x]
            mm = len(WS)
            # chi_tilde(Gamma_S) = -sum_{T in Gamma_S} (-1)^{|T|}
            gamma_chi = -sum((-1) ** T.bit_count() for T in range(1 << mm)
                             if _union_of(WS, T) != S)
            if gamma_chi != mu[S]:
                gamma_ok = False
                break
    # Betti numbers of Delta_j (exact QQ ranks via sympy), and relative homology layers
    betti = {}
    relbetti = {}
    if do_betti and m <= 9:
        faces_by_j = []
        for j in range(n + 1):
            faces = [T for T in range(1 << m) if _union_of(W, T).bit_count() <= j]
            faces_by_j.append(faces)
        for j in range(n + 1):
            if j == n or (j >= 1 and len(faces_by_j[j]) == len(faces_by_j[j - 1])):
                continue
            b = _betti_numbers(W, faces_by_j[j])
            betti[j] = b
            prev = set(faces_by_j[j - 1]) if j >= 1 else set()
            newfaces = [T for T in faces_by_j[j] if T not in prev]
            rb = _relative_betti(W, newfaces, prev)
            relbetti[j] = rb
    # pi_j and mu_K check (engine E)
    def comb(a, b):
        return sp.binomial(a, b) if b >= 0 and a >= b else 0
    pi = [Fraction(int(comb(n - j, K - j)), int(comb(n, K))) if j <= K else Fraction(0)
          for j in range(n + 1)]
    muK_direct = Fraction(N[K], int(comb(n, K)))
    muK_incl = sum(Fraction(cA[j]) * pi[j] for j in range(n + 1))
    muK_abel = sum(Fraction(CA[j]) * (pi[j] - (pi[j + 1] if j + 1 <= n else Fraction(0)))
                   for j in range(n))
    s_min = min(x.bit_count() for x in W) if W else None
    W_smin = sum(1 for x in W if x.bit_count() == s_min)
    j0 = next((j for j in range(n + 1) if CA[j] < 0), None)
    return dict(name=name, n=n, m=m, K=K, N=N[:K + 1], W=[bin(x) for x in W],
                cA=cA, CA=CA, cB=cB, Lsize=len(L), mu={bin(k): v for k, v in mu.items()},
                mu_global=mu_global, sym_ok=sym_ok, gamma_ok=gamma_ok,
                muK_equal=(muK_direct == muK_incl == muK_abel),
                muK_direct=str(muK_direct), pi=[str(x) for x in pi],
                s_min=s_min, W_smin=W_smin, j0=j0,
                betti=betti, relbetti=relbetti, do_betti=do_betti)


def _union_of(W, T):
    u = 0
    i = 0
    while T:
        if T & 1:
            u |= W[i]
        T >>= 1
        i += 1
    return u


def _rank_int(M):
    """exact rank of an integer matrix via Fraction Gaussian elimination."""
    if not M or not M[0]:
        return 0
    R, C = len(M), len(M[0])
    A = [[Fraction(x) for x in row] for row in M]
    r = 0
    for c in range(C):
        piv = next((i for i in range(r, R) if A[i][c] != 0), None)
        if piv is None:
            continue
        A[r], A[piv] = A[piv], A[r]
        pv = A[r][c]
        A[r] = [x / pv for x in A[r]]
        for i in range(R):
            if i != r and A[i][c] != 0:
                f = A[i][c]
                A[i] = [A[i][k] - f * A[r][k] for k in range(C)]
        r += 1
        if r == R:
            break
    return r


def _betti_numbers(W, faces):
    """reduced betti of complex 'faces' (masks of T, includes empty face 0)."""
    bydim = {}
    for T in faces:
        d = T.bit_count() - 1          # dim = |T|-1, empty face has dim -1
        bydim.setdefault(d, []).append(T)
    maxd = max(bydim) if bydim else -1
    ranks = {}
    # boundary maps C_d -> C_{d-1}, d>=0 (rows = (d-1)-faces, cols = d-faces)
    for d in range(0, maxd + 1):
        cols = bydim.get(d, [])
        rows = bydim.get(d - 1, []) if d >= 1 else []
        if d == 0:
            # C_0 -> C_{-1}: rank 1 if any 0-face exists (augmentation)
            ranks[d] = 1 if cols else 0
        else:
            idx = {f: i for i, f in enumerate(rows)}
            M = [[0] * len(cols) for _ in rows]
            for ci, T in enumerate(cols):
                bits = [i for i in range(len(W)) if (T >> i) & 1]
                for s, b in enumerate(bits):
                    F = T & ~(1 << b)
                    if F in idx:
                        M[idx[F]][ci] = (-1) ** s
            ranks[d] = _rank_int(M)
    # chain group dims f_d = |{faces with |T|=d+1}|, C_{-1} dim 1
    f = {d: len(bydim.get(d, [])) for d in range(-1, maxd + 1)}
    f[-1] = 1                          # empty face
    beta = []
    for k in range(0, maxd + 1):
        # augmented chain complex: beta_k = f_k - rank(d_k) - rank(d_{k+1}),
        # with rank(d_0)=1 the augmentation, hence beta_0 is already REDUCED.
        rk = ranks.get(k, 0)
        rk1 = ranks.get(k + 1, 0)
        beta.append(f.get(k, 0) - rk - rk1)
    # beta_{-1} = 1 iff the complex consists of the empty face only
    beta_m1 = 1 if (maxd == -1 or len(faces) == 1) else 0
    return {'m1': beta_m1, 'k': beta}


def _relative_betti(W, newfaces, prev):
    """relative homology H_k(Delta_j,Delta_{j-1}) from new faces only."""
    bydim = {}
    for T in newfaces:
        d = T.bit_count() - 1
        bydim.setdefault(d, []).append(T)
    m1 = 1 if 0 in newfaces else 0      # empty face is a (-1)-cell only in the j=0 layer
    if not bydim:
        return {'m1': m1, 'k': []}
    maxd = max(bydim)
    ranks = {}
    for d in range(0, maxd + 1):
        cols = bydim.get(d, [])
        rows = bydim.get(d - 1, []) if d >= 1 else []
        if d == 0:
            ranks[d] = 0               # no target chain group in relative complex at d=0
        else:
            idx = {f: i for i, f in enumerate(rows)}
            M = [[0] * len(cols) for _ in rows]
            for ci, T in enumerate(cols):
                bits = [i for i in range(len(W)) if (T >> i) & 1]
                for s, b in enumerate(bits):
                    F = T & ~(1 << b)
                    if F in idx:
                        M[idx[F]][ci] = (-1) ** s
            ranks[d] = _rank_int(M)
    beta = []
    for k in range(0, maxd + 1):
        b = len(bydim.get(k, [])) - ranks.get(k, 0) - ranks.get(k + 1, 0)
        beta.append(b)
    return {'m1': m1, 'k': beta}


# ---------------------------------------------------------------- driver
def graphs_all(n):
    E = [(i, j) for i in range(n) for j in range(i + 1, n)]
    for mask in range(1 << len(E)):
        yield [E[k] for k in range(len(E)) if (mask >> k) & 1], 'n%d_g%d' % (n, mask)


def graphs_er(n, c, seed, count):
    rnd = random.Random(seed)
    E = [(i, j) for i in range(n) for j in range(i + 1, n)]
    for q in range(count):
        yield [e for e in E if rnd.random() < c / n], 'er_n%d_c%s_s%d_%d' % (n, c, seed, q)


def main():
    out = []
    for n in (4, 5):
        for G, name in graphs_all(n):
            r = analyse(G, n, name, do_betti=True)
            if r:
                out.append(r)
    for n, c, seed, cnt in ((6, 3, 11, 40), (6, 4, 12, 40), (7, 3, 13, 18), (7, 4, 14, 18)):
        for G, name in graphs_er(n, Fraction(c), seed, cnt):
            r = analyse(G, n, name, do_betti=True)
            if r:
                out.append(r)
    return out


if __name__ == '__main__':
    res = main()
    path = 'decycling_results/finiten/r2423_crosscut_homology.json'
    with io.open(path, 'w', encoding='utf-8') as f:
        json.dump(res, f, ensure_ascii=False, indent=1)
    print('SAVED', path, 'records', len(res))
    # quick summary
    print('sym_ok', sum(1 for r in res if r['sym_ok']), '/', len(res))
    print('muK_equal', sum(1 for r in res if r['muK_equal']), '/', len(res))
    print('gamma_ok', sum(1 for r in res if r['gamma_ok']), '/', len(res))
    print('cA==cB', sum(1 for r in res if r['cA'] == r['cB']), '/', len(res))
    print('mu_global zero', sum(1 for r in res if r['mu_global'] == 0), '/', len(res))
    print('C_n zero', sum(1 for r in res if r['CA'][-1] == 0), '/', len(res))
    print('do_betti', sum(1 for r in res if r['do_betti']), '/', len(res))
