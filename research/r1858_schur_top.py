# R1858: proof-check of the top-shell identity.
# Claim: for connected G, terminals u,v,w, R = V\{u,v,w}, A = det L[R]:
#   (i)   det L[R+S] = A * det Y[S] for S subset {u,v,w}, Y = Schur complement of L[R] onto T
#   (ii)  Y is symmetric, Y*1 = 0, rank<=2  =>  all three 2x2 principal minors equal kappa
#   (iii) 2(PQ+QR+RP) - (P^2+Q^2+R^2) = 4*A*tau   with P=det L[R+v], Q=det L[R+u], R=det L[R+w]
#   (iv)  this equals [t^(3n-5)] N, which therefore vanishes.
import json, random
from sympy import Matrix, Integer, symbols, Poly, expand, simplify, Rational

t = symbols('t')


def types5(n, edges, u, v, w):
    m = len(edges)
    c = [Integer(0)] * 5
    for mask in range(1 << m):
        par = list(range(n))

        def find(x):
            while par[x] != x:
                par[x] = par[par[x]]
                x = par[x]
            return x

        k = 0
        ok = True
        for i, (p, q) in enumerate(edges):
            if (mask >> i) & 1:
                rp, rq = find(p), find(q)
                if rp == rq:
                    ok = False
                    break
                par[rp] = rq
                k += 1
        if not ok:
            continue
        wgt = t ** k
        uv = find(u) == find(v)
        vw = find(v) == find(w)
        uw = find(u) == find(w)
        if uv and vw:
            c[4] += wgt
        elif uv:
            c[1] += wgt
        elif vw:
            c[2] += wgt
        elif uw:
            c[3] += wgt
        else:
            c[0] += wgt
    return c


def laplacian(n, edges):
    L = [[0] * n for _ in range(n)]
    for a, b in edges:
        L[a][a] += 1
        L[b][b] += 1
        L[a][b] -= 1
        L[b][a] -= 1
    return Matrix(L)


def sub(M, idx):
    return M.extract(idx, idx)


def check(name, n, edges, u=0, v=1, w=2):
    L = laplacian(n, edges)
    R = [x for x in range(n) if x not in (u, v, w)]
    T = [u, v, w]
    rec = {'name': name, 'n': n, 'm': len(edges)}
    if n == 3:
        A = Integer(1)
        Y = L
    else:
        A = sub(L, R).det()
        if A == 0:
            rec['skip'] = 'det L[R] = 0'
            return rec
        Y = sub(L, T) - L.extract(T, R) * L.extract(R, R).inv() * L.extract(R, T)
        Y = simplify(Y)
    # (i) Schur identity
    au = simplify(sub(L, R + [u]).det() - A * Y[0, 0]) if n > 3 else Integer(0)
    av = simplify(sub(L, R + [v]).det() - A * Y[1, 1]) if n > 3 else Integer(0)
    aw = simplify(sub(L, R + [w]).det() - A * Y[2, 2]) if n > 3 else Integer(0)
    rec['schur_identity_holds'] = (au == 0 and av == 0 and aw == 0)
    rec['schur_residuals'] = [str(au), str(av), str(aw)]
    # Y * 1 = 0
    rec['Y1_zero'] = all(simplify(sum(Y[i, j] for j in range(3))) == 0 for i in range(3))
    # (ii) equal 2x2 principal minors
    k1 = simplify(Y[1, 1] * Y[2, 2] - Y[1, 2] ** 2)
    k2 = simplify(Y[0, 0] * Y[2, 2] - Y[0, 2] ** 2)
    k3 = simplify(Y[0, 0] * Y[1, 1] - Y[0, 1] ** 2)
    rec['minors_equal'] = (simplify(k1 - k2) == 0 and simplify(k2 - k3) == 0)
    kap = simplify(k1)
    # tau
    tau = sub(L, [x for x in range(n) if x != 0]).det()
    rec['A_kappa_eq_tau'] = simplify(A * kap - tau) == 0
    rec['kappa'] = str(kap)
    # (iii) Heron identity ab initio from rooted forest counts (= principal minors)
    P = sub(L, [x for x in range(n) if x not in (u, w)]).det()   # rooted at {u,w} = B+B'
    Q = sub(L, [x for x in range(n) if x not in (v, w)]).det()   # rooted at {v,w} = B+E
    Rr = sub(L, [x for x in range(n) if x not in (u, v)]).det()  # rooted at {u,v} = B'+E
    AA = sub(L, [x for x in range(n) if x not in (u, v, w)]).det() if n > 3 else Integer(1)
    heron = 2 * (P * Q + Q * Rr + Rr * P) - (P ** 2 + Q ** 2 + Rr ** 2)
    rec['heron_eq_4Atau'] = simplify(heron - 4 * AA * tau) == 0
    rec['P_Q_R'] = [int(P), int(Q), int(Rr)]
    rec['A'] = int(AA)
    rec['tau'] = int(tau)
    # (iv) brute-force top shell
    Af, Bf, Bpf, Ef, Df = types5(n, edges, u, v, w)
    N = expand((Bf + Df) * (Bpf + Df) * (Ef + Df) - (Af + Bf + Bpf + Ef + Df) * Df * Df)
    top = 3 * n - 5
    tt = int(Poly(N, t).coeff_monomial(t ** top)) if N != 0 else 0
    rec['N_top'] = tt
    rec['top_shell_vanish'] = (tt == 0)
    # also verify the decomposition: N_top = tau*(BB'+BE+B'E - A*tau)
    def cf(p, k):
        return int(Poly(expand(p), t).coeff_monomial(t ** k))
    Bt, Bpt, Et, Dt, At = cf(Bf, n - 2), cf(Bpf, n - 2), cf(Ef, n - 2), cf(Df, n - 1), cf(Af, n - 3)
    rec['decomp'] = (tt == int(tau) * (Bt * Bpt + Bt * Et + Bpt * Et - int(AA) * int(tau)))
    rec['maxrank'] = {'A': At, 'B': Bt, 'Bp': Bpt, 'E': Et, 'D': Dt}
    rec['maxrank_matches_minors'] = (At == int(AA) and Bt + Bpt == int(P) and Bt + Et == int(Q) and Bpt + Et == int(Rr))
    return rec


def main():
    graphs = {}
    graphs['K4'] = (4, [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)])
    graphs['K5'] = (5, [(i, j) for i in range(5) for j in range(i + 1, 5)])
    graphs['K33'] = (6, [(i, 3 + j) for i in range(3) for j in range(3)])
    graphs['Petersen'] = (10, [(0, 1), (1, 2), (2, 3), (3, 4), (4, 0), (5, 6), (6, 7), (7, 8), (8, 9), (9, 5),
                              (0, 5), (1, 6), (2, 7), (3, 8), (4, 9)])
    graphs['K13'] = (4, [(0, 3), (1, 3), (2, 3)])
    graphs['C5'] = (5, [(i, (i + 1) % 5) for i in range(5)])
    graphs['C6'] = (6, [(i, (i + 1) % 6) for i in range(6)])
    graphs['T_path5'] = (5, [(i, i + 1) for i in range(4)])
    graphs['house'] = (5, [(0, 1), (1, 2), (2, 3), (3, 0), (1, 4), (2, 4)])
    graphs['K4ear'] = (5, [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3), (2, 4)])
    graphs['prism'] = (6, [(0, 1), (1, 2), (2, 0), (3, 4), (4, 5), (5, 3), (0, 3), (1, 4), (2, 5)])
    graphs['octa'] = (6, [(i, 3 + j) for i in range(3) for j in range(3)] +
                      [(0, 1), (1, 2), (2, 0), (3, 4), (4, 5), (5, 3)])
    graphs['K3+tail2'] = (6, [(0, 1), (1, 2), (2, 0), (1, 3), (3, 4), (4, 5)])
    graphs['bull'] = (5, [(0, 1), (1, 2), (2, 0), (0, 3), (1, 4)])
    graphs['K4minus'] = (4, [(0, 1), (0, 2), (1, 2), (1, 3), (2, 3)])
    # terminal triples: also test non-adjacent / asymmetric choices
    out = {}
    for nm, (n, e) in graphs.items():
        out[nm] = check(nm, n, e)
        r = out[nm]
        ok = (r.get('schur_identity_holds'), r.get('Y1_zero'), r.get('minors_equal'),
              r.get('A_kappa_eq_tau'), r.get('heron_eq_4Atau'), r.get('top_shell_vanish'),
              r.get('decomp'), r.get('maxrank_matches_minors'))
        print('%-9s n=%2d  checks=%s' % (nm, n, ok))
        print('        A=%s kappa=%s tau=%s  P,Q,R=%s  maxrank=%s  Ntop=%s'
              % (r.get('A'), r.get('kappa'), r.get('tau'), r.get('P_Q_R'), r.get('maxrank'), r.get('N_top')))
    # alternate triples
    print('\n--- alternate terminal triples ---')
    alt = {}
    for nm, (n, e) in [('K5', graphs['K5']), ('Petersen', graphs['Petersen']), ('C6', graphs['C6']),
                       ('prism', graphs['prism']), ('octa', graphs['octa'])]:
        for (u, v, w) in [(0, 1, 2), (0, 2, 4 if n > 4 else 2), (0, 3, 1), (2, 4, 0)]:
            if max(u, v, w) >= n or len({u, v, w}) < 3:
                continue
            r = check('alt', n, e, u, v, w)
            alt['%s_%d%d%d' % (nm, u, v, w)] = r
            ok = (r.get('schur_identity_holds'), r.get('Y1_zero'), r.get('minors_equal'),
                  r.get('A_kappa_eq_tau'), r.get('heron_eq_4Atau'), r.get('top_shell_vanish'),
                  r.get('decomp'), r.get('maxrank_matches_minors'))
            print('%-16s checks=%s  A=%s tau=%s Ntop=%s' % ('%s %d%d%d' % (nm, u, v, w), ok, r.get('A'), r.get('tau'), r.get('N_top')))
    # random battery
    rng = random.Random(1858)
    rows = []
    for _ in range(50):
        n = rng.choice([5, 6, 7, 8])
        all_edges = [(i, j) for i in range(n) for j in range(i + 1, n)]
        m = rng.randint(n - 1, min(len(all_edges), n + 4))
        e = rng.sample(all_edges, m)
        r = check('rnd', n, e)
        rows.append(r)
    good = [r for r in rows if 'skip' not in r]
    print('\nbattery: %d usable of %d' % (len(good), len(rows)))
    for key in ['schur_identity_holds', 'Y1_zero', 'minors_equal', 'A_kappa_eq_tau',
                'heron_eq_4Atau', 'top_shell_vanish', 'decomp', 'maxrank_matches_minors']:
        print('  %-22s %d / %d' % (key, sum(1 for r in good if r.get(key)), len(good)))
    bad = [r for r in good if not all(r.get(k) for k in
           ['schur_identity_holds', 'Y1_zero', 'minors_equal', 'A_kappa_eq_tau',
            'heron_eq_4Atau', 'top_shell_vanish', 'decomp', 'maxrank_matches_minors'])]
    for r in bad:
        print('  FAIL:', json.dumps(r))
    with open('decycling_results/finiten/r1858_schur_top.json', 'w', encoding='utf-8') as f:
        json.dump({'named': out, 'alt': alt, 'battery': rows}, f, indent=1)


if __name__ == '__main__':
    main()
