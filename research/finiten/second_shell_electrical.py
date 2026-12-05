"""R1959: electrical formula for the second shell of Delta (adjacent pair).

Checks (exact integers/rationals):
  (A) Delta(t) = Z_{G/e} Z_{G/f} - Z_G Z_{G/ef} = [Z_{G-e}Z_{G-f} - Z_G Z_{G-e-f}]/t^2.
  (B) H0 = [t^{2n-4}] Delta = tau(G)^2 u_e(f)^2,  u_e(f) = b_f^T L^+ b_e.
  (C) H1 = [t^{2n-5}] Delta
        = tau(G-e) tau(G-f) [Q(G-e)+Q(G-f)] - tau(G) tau(G-e-f) [Q(G)+Q(G-e-f)],
      Q = tau_2/tau.
  (D) RSW: Q(G) = (1/4) sum_e r(e)^2 + (3/4) sum_{xy} (r(x,o)-r(y,o))^2.
"""
import sys, random, itertools
from fractions import Fraction as Fr
sys.path.insert(0, '.')
from type_engine import five_types, delta_poly

def is_forest(n, edges, mask):
    par = list(range(n))
    def find(x):
        while par[x] != x:
            par[x] = par[par[x]]
            x = par[x]
        return x
    for i, (a, b) in enumerate(edges):
        if (mask >> i) & 1:
            ra, rb = find(a), find(b)
            if ra == rb:
                return False
            par[ra] = rb
    return True

def forest_counts(n, edges):
    m = len(edges)
    cnt = [0] * (m + 1)
    for mask in range(1 << m):
        if is_forest(n, edges, mask):
            cnt[bin(mask).count('1')] += 1
    return cnt  # cnt[k] = number of forests with k edges

def poly_of(cnt):
    return [int(x) for x in cnt]

def padd(a, b):
    L = max(len(a), len(b))
    return [(a[i] if i < len(a) else 0) + (b[i] if i < len(b) else 0) for i in range(L)]

def psub(a, b):
    L = max(len(a), len(b))
    return [(a[i] if i < len(a) else 0) - (b[i] if i < len(b) else 0) for i in range(L)]

def pmul(a, b):
    out = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                out[i + j] += x * y
    return out

def contract_graph(n, edges, i):
    a, b = edges[i]
    keep = [x for x in range(n) if x != b]
    idx = {x: j for j, x in enumerate(keep)}
    e2 = []
    for j, (x, y) in enumerate(edges):
        if j == i:
            continue
        x2 = a if x == b else x
        y2 = a if y == b else y
        if x2 == y2:
            continue
        e2.append((idx[x2], idx[y2]))
    return len(keep), e2

def delete_graph(n, edges, i):
    return n, [e for j, e in enumerate(edges) if j != i]

def connected(n, edges):
    if n == 0:
        return True
    adj = [[] for _ in range(n)]
    for a, b in edges:
        adj[a].append(b); adj[b].append(a)
    seen = [False] * n; seen[0] = True; st = [0]
    while st:
        x = st.pop()
        for y in adj[x]:
            if not seen[y]:
                seen[y] = True; st.append(y)
    return all(seen)

def laplacian(n, edges):
    L = [[Fr(0)] * n for _ in range(n)]
    for a, b in edges:
        L[a][a] += 1; L[b][b] += 1
        L[a][b] -= 1; L[b][a] -= 1
    return L

def pinv_apply(n, edges, b):
    """Solve L x = b with sum(x)=0 exactly (rational), return x."""
    L = laplacian(n, edges)
    # add sum-zero constraint row/col: replace last row by ones
    A = [row[:] for row in L]
    rhs = b[:]
    for j in range(n):
        A[n - 1][j] = Fr(1)
    rhs[n - 1] = Fr(0)
    # gaussian elimination
    for col in range(n):
        piv = None
        for r in range(col, n):
            if A[r][col] != 0:
                piv = r; break
        if piv is None:
            raise RuntimeError('singular')
        if piv != col:
            A[col], A[piv] = A[piv], A[col]
            rhs[col], rhs[piv] = rhs[piv], rhs[col]
        d = A[col][col]
        A[col] = [x / d for x in A[col]]; rhs[col] /= d
        for r in range(n):
            if r != col and A[r][col] != 0:
                f = A[r][col]
                A[r] = [A[r][k] - f * A[col][k] for k in range(n)]
                rhs[r] -= f * rhs[col]
    return rhs

def eff_resistance(n, edges, b):
    x = pinv_apply(n, edges, b)
    return sum(b[i] * x[i] for i in range(n))

def contract_two(n, edges, ie, jf):
    # contract ie first, then locate jf by mapped endpoints
    a1, b1 = edges[ie]
    a2, b2 = edges[jf]
    keep = [x for x in range(n) if x != b1]
    idx = {x: i for i, x in enumerate(keep)}
    def mp(x):
        return a1 if x == b1 else x
    e2 = []
    tgt = None
    for j, (x, y) in enumerate(edges):
        if j == ie:
            continue
        x2, y2 = mp(x), mp(y)
        if x2 == y2:
            continue
        e2.append((idx[x2], idx[y2]))
        if j == jf:
            tgt = (idx[x2], idx[y2])
    # find index of tgt in e2 (could be multiple parallel copies; take one)
    for k, e in enumerate(e2):
        if e == tgt:
            gi = k; break
    else:
        raise RuntimeError('target edge lost')
    return contract_graph(len(keep), e2, gi)

def main(trials=40, seed=5):
    rng = random.Random(seed)
    nchk = 0
    badA = badB = badC = badD = 0
    ti0 = 0
    for _ in range(trials):
        n = rng.randint(5, 7)
        allpairs = list(itertools.combinations(range(n), 2))
        m = rng.randint(n, min(len(allpairs), 11))
        edges = rng.sample(allpairs, m)
        if not connected(n, edges):
            continue
        # pick adjacent e=(u,v), f=(v,w)
        cands = []
        for v in range(n):
            nb = [y for (x, y) in edges if x == v] + [x for (x, y) in edges if y == v]
            nb = sorted(set(nb))
            for u, w in itertools.combinations(nb, 2):
                cands.append((u, v, w))
        if not cands:
            continue
        u, v, w = rng.choice(cands)
        def eidx(a, b):
            for i, (x, y) in enumerate(edges):
                if {x, y} == {a, b}:
                    return i
            return None
        ie, jf = eidx(u, v), eidx(v, w)
        if ie is None or jf is None:
            continue
        nd, ed = delete_graph(n, edges, ie)
        nd2, ed2 = delete_graph(nd, ed, jf - (1 if jf > ie else 0))
        if not connected(n, edges) or not connected(nd, ed) or not connected(nd2, ed2):
            continue
        nchk += 1
        # Z polynomials
        ZG = forest_counts(n, edges)
        nce, ece = contract_graph(n, edges, ie)
        ncf, ecf = contract_graph(n, edges, jf)
        ncef, ecef = contract_two(n, edges, ie, jf)
        ZCe = forest_counts(nce, ece)
        ZCf = forest_counts(ncf, ecf)
        ZCef = forest_counts(ncef, ecef)
        ZDe = forest_counts(*delete_graph(n, edges, ie))
        ZDf = forest_counts(*delete_graph(n, edges, jf))
        ZDef = forest_counts(*delete_graph(nd, ed, jf - (1 if jf > ie else 0)))
        # (A) two forms of Delta
        d1 = psub(pmul(ZCe, ZCf), pmul(ZG, ZCef))
        d2n = psub(pmul(ZDe, ZDf), pmul(ZG, ZDef))
        d2 = d2n[2:] + [0, 0]
        d2 = d2n[2:] if len(d2n) > 2 else [0]
        okA = all((d1[i] if i < len(d1) else 0) == (d2[i] if i < len(d2) else 0) for i in range(max(len(d1), len(d2)) + 2))
        if not okA:
            badA += 1
        # also compare with five_types delta
        A5, B5, Bp5, E5, D5 = five_types(n, edges, u, v, w)
        Z = A5 + B5 + Bp5 + E5 + D5
        dfive = psub(pmul(A5 + Bp5 + E5, A5 + B5 + E5), pmul(A5, Z))
        okA2 = all((d1[i] if i < len(d1) else 0) == (int(dfive[i]) if i < len(dfive) else 0) for i in range(max(len(d1), len(dfive))))
        if not okA2:
            badA += 1
        # electrical
        b_e = [Fr(0)] * n; b_e[u] += 1; b_e[v] -= 1
        b_f = [Fr(0)] * n; b_f[v] += 1; b_f[w] -= 1
        x_e = pinv_apply(n, edges, b_e)
        uef = sum(b_f[i] * x_e[i] for i in range(n))
        tau = ZG[n - 1] if n - 1 < len(ZG) else 0
        H0 = d1[2 * n - 4] if 2 * n - 4 < len(d1) else 0
        okB = (H0 == tau * tau * uef * uef)
        if not okB:
            badB += 1
        # Q values
        def Qof(cnt, nn):
            tau_ = cnt[nn - 1] if nn - 1 < len(cnt) else 0
            t2 = cnt[nn - 2] if nn - 2 < len(cnt) else 0
            if tau_ == 0:
                return None
            return Fr(t2, tau_)
        # RSW check
        def Q_rsw(nn, ee, o=0):
            s = Fr(0)
            for (a, b) in ee:
                ba = [Fr(0)] * nn; ba[a] += 1; ba[b] -= 1
                s += eff_resistance(nn, ee, ba) ** 2
            s4 = Fr(0)
            for (a, b) in ee:
                # r(x,o) = e_x^T L+ e_x + e_o^T L+ e_o - 2 e_x^T L+ e_o
                def rxo(x):
                    bx = [Fr(0)] * nn; bx[x] += 1; bx[o] -= 1
                    return eff_resistance(nn, ee, bx)
                d = rxo(a) - rxo(b)
                s4 += d * d
            return Fr(1, 4) * s + Fr(3, 4) * s4
        for (nn_, ee_, cnt_) in ((n, edges, ZG), (nce, ece, ZCe), (ncf, ecf, ZCf), (ncef, ecef, ZCef),
                                 (*delete_graph(n, edges, ie), ZDe), (*delete_graph(n, edges, jf), ZDf),
                                 (nd2, ed2, ZDef)):
            if not connected(nn_, ee_):
                continue
            q = Qof(cnt_, nn_)
            qr = Q_rsw(nn_, ee_)
            if q is None or q != qr:
                badD += 1
                print('RSW mismatch', nn_, ee_, q, qr)
                break
        # (C) H1 identity
        H1 = d1[2 * n - 5] if 2 * n - 5 < len(d1) else 0
        tauDe = ZDe[n - 1]; tauDf = ZDf[n - 1]; tauDef = ZDef[n - 1]
        QG, QDe, QDf, QDef = Qof(ZG, n), Qof(ZDe, n), Qof(ZDf, n), Qof(ZDef, n)
        pred = tauDe * tauDf * (QDe + QDf) - tau * tauDef * (QG + QDef)
        okC = (Fr(H1) == pred)
        if not okC:
            badC += 1
            print('H1 mismatch: H1', H1, 'pred', pred, 'n', n, 'edges', edges, 'e', (u, v), 'f', (v, w))
        if uef == 0:
            ti0 += 1
            print('u_e(f)=0 case:', n, edges, (u, v), (v, w), 'v-cut?', not connected(n, [e for e in edges if v not in e]))
    print('checked', nchk, 'badA', badA, 'badB', badB, 'badC', badC, 'badRSW', badD, 'ti0', ti0)

if __name__ == '__main__':
    main()
