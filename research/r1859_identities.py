# R1859: check the new exact identities
#  (a) Delta = (B+D)(B'+D) - Z(D-E)                        [three pairings]
#  (b) N = D*Delta + E*(BB' - D(A+E))
#  (c) H/4 := BB'+BE+B'E = Delta - E(A+E) + AD
#  (d) determinantal representation: F(x)=det(tL+diag(x_T)) reproduces A,B,B',E,D
import json, random
from sympy import Integer, Poly, symbols, expand, Matrix, simplify, factor

t, xu, xv, xw = symbols('t x_u x_v x_w')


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


def check(name, n, edges, u=0, v=1, w=2):
    A, B, Bp, E, D = types5(n, edges, u, v, w)
    Z = A + B + Bp + E + D
    rec = {'name': name, 'n': n}
    # Delta via the four-quantity closed form
    Cuv, Cvw, Cuw, Cuvw = B + D, Bp + D, E + D, D
    Delta = expand(Cuv * Cvw + Z * Cuw - 2 * Z * Cuvw)
    forms = {
        'F1': expand((B + D) * (Bp + D) - Z * (D - E)),
        'F2': expand((B + E) * (Bp + E) - A * (D - E)),
        'F3': expand((B + D) * (B + E) - Z * (D - Bp)),
        'F4': expand((Bp + D) * (Bp + E) - Z * (D - B)),
    }
    rec['delta_forms'] = {k: (expand(f - Delta) == 0) for k, f in forms.items()}
    N = expand((B + D) * (Bp + D) * (E + D) - Z * D * D)
    N2 = expand(D * Delta + E * (B * Bp - D * (A + E)))
    rec['N_linear_in_Delta'] = (expand(N - N2) == 0)
    H4 = expand(B * Bp + B * E + Bp * E)
    rec['H4_relation'] = (expand(H4 - (Delta - E * (A + E) + A * D)) == 0)
    # determinantal representation
    L = [[0] * n for _ in range(n)]
    for a, b in edges:
        L[a][a] += 1
        L[b][b] += 1
        L[a][b] -= 1
        L[b][a] -= 1
    M = Matrix(n, n, lambda i, j: t * L[i][j])
    xs = {u: xu, v: xv, w: xw}
    for i, x in xs.items():
        M[i, i] += x
    F = expand(M.det())
    P = Poly(F, xu, xv, xw)
    c_uvw = P.coeff_monomial(xu * xv * xw)
    c_uv = P.coeff_monomial(xu * xv)
    c_uw = P.coeff_monomial(xu * xw)
    c_vw = P.coeff_monomial(xv * xw)
    c_u = P.coeff_monomial(xu)
    c_v = P.coeff_monomial(xv)
    c_w = P.coeff_monomial(xw)
    c_1 = P.coeff_monomial(1)
    rec['det_repr'] = {
        'A': expand(c_uvw - A) == 0,
        'B+Bp': expand(c_uw - (B + Bp)) == 0,
        "B'+E": expand(c_uv - (Bp + E)) == 0,
        'B+E': expand(c_vw - (B + E)) == 0,
        'D_u': expand(c_u - D) == 0,
        'D_v': expand(c_v - D) == 0,
        'D_w': expand(c_w - D) == 0,
        'const0': expand(c_1) == 0,
    }
    rec['N_coeff_nneg'] = min(int(Poly(N, t).coeff_monomial(t ** k)) for k in range(3 * n)) >= 0
    return rec


def main():
    G = {}
    G['K4'] = (4, [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)])
    G['K33'] = (6, [(i, 3 + j) for i in range(3) for j in range(3)])
    G['Petersen'] = (10, [(0, 1), (1, 2), (2, 3), (3, 4), (4, 0), (5, 6), (6, 7), (7, 8), (8, 9), (9, 5),
                          (0, 5), (1, 6), (2, 7), (3, 8), (4, 9)])
    G['house'] = (5, [(0, 1), (1, 2), (2, 3), (3, 0), (1, 4), (2, 4)])
    G['C5'] = (5, [(i, (i + 1) % 5) for i in range(5)])
    G['K4ear'] = (5, [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3), (2, 4)])
    G['prism'] = (6, [(0, 1), (1, 2), (2, 0), (3, 4), (4, 5), (5, 3), (0, 3), (1, 4), (2, 5)])
    G['K13'] = (4, [(0, 3), (1, 3), (2, 3)])
    G['T5'] = (5, [(i, i + 1) for i in range(4)])
    out = {}
    for nm, (n, e) in G.items():
        r = check(nm, n, e)
        out[nm] = r
        print('%-9s forms=%s  N=D*Delta+..:%s  H4:%s  det:%s  N>=0:%s'
              % (nm, r['delta_forms'], r['N_linear_in_Delta'], r['H4_relation'], r['det_repr'], r['N_coeff_nneg']))
    # asymmetric terminals
    print('\n--- asymmetric triples ---')
    for nm, triples in [('house', [(0, 2, 3), (4, 0, 1), (3, 1, 4)]),
                        ('Petersen', [(0, 2, 7), (5, 1, 9), (3, 6, 0)]),
                        ('prism', [(0, 4, 2), (1, 5, 3)]),
                        ('K4ear', [(4, 0, 1), (2, 4, 3)])]:
        n, e = G[nm]
        for (u, v, w) in triples:
            r = check(nm, n, e, u, v, w)
            out['%s_%d%d%d' % (nm, u, v, w)] = r
            print('%-6s %d%d%d forms=%s  N=D*Delta:%s  H4:%s  det:%s'
                  % (nm, u, v, w, r['delta_forms'], r['N_linear_in_Delta'], r['H4_relation'], r['det_repr']))
    # random battery
    rng = random.Random(1859)
    rows = []
    for _ in range(40):
        n = rng.choice([4, 5, 6, 7])
        all_edges = [(i, j) for i in range(n) for j in range(i + 1, n)]
        m = rng.randint(n - 1, min(len(all_edges), n + 3))
        e = rng.sample(all_edges, m)
        r = check('rnd', n, e)
        rows.append(r)
    keys = ['N_linear_in_Delta', 'H4_relation', 'N_coeff_nneg']
    for k in keys:
        print('%-20s %d / %d' % (k, sum(1 for r in rows if r[k]), len(rows)))
    for k in ['F1', 'F2', 'F3', 'F4']:
        print('%-20s %d / %d' % (k, sum(1 for r in rows if r['delta_forms'][k]), len(rows)))
    for k in ['A', 'B+Bp', "B'+E", 'B+E', 'D_u', 'D_v', 'D_w', 'const0']:
        print('det %-16s %d / %d' % (k, sum(1 for r in rows if r['det_repr'][k]), len(rows)))
    with open('decycling_results/finiten/r1859_identities.json', 'w', encoding='utf-8') as f:
        json.dump({'named': out, 'battery': rows}, f, indent=1)


if __name__ == '__main__':
    main()
