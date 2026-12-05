# R1857: exact degree of N = (B+D)(B'+D)(E+D) - Z D^2.
# Claim to test: deg N <= 3n-6 (i.e. the two top shells 3n-5, 3n-4 vanish identically),
# and locate the lowest nonzero shell.  Max ranks: deg A = n-3, deg B = deg B' = deg E = n-2,
# deg D = n-1, so 3n-5 is the largest degree any of the four terms can have.
import json, random
from sympy import Integer, Poly, symbols, expand, simplify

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


def analyze(name, n, edges, u=0, v=1, w=2):
    A, B, Bp, E, D = types5(n, edges, u, v, w)
    Z = A + B + Bp + E + D
    N = expand((B + D) * (Bp + D) * (E + D) - Z * D * D)
    N2 = expand(D * (B * Bp + B * E + Bp * E) + B * Bp * E - A * D * D)
    assert expand(N - N2) == 0
    degN = Poly(N, t).degree() if N != 0 else -1
    # top shells of each of the four terms
    def cf(p, k):
        return int(Poly(expand(p), t).coeff_monomial(t ** k))
    top = 3 * n - 5
    detail = {}
    for k in range(max(top - 2, 0), top + 3):
        detail[k] = {
            'D_BBp': cf(D * B * Bp, k),
            'D_BE_BpE': cf(D * (B + Bp) * E, k),
            'BBpE': cf(B * Bp * E, k),
            'neg_AD2': -cf(A * D * D, k),
            'N': cf(N, k),
        }
    nz = [k for k in range(0, top + 4) if cf(N, k) != 0]
    return {
        'name': name, 'n': n, 'm': len(edges),
        'A': str(A), 'B': str(B), 'Bp': str(Bp), 'E': str(E), 'D': str(D),
        'degN': degN, '3n-5': top, '3n-6': top - 1, '3n-7': top - 2,
        'lowest_shell': nz[0] if nz else None,
        'top2_vanish': all(cf(N, k) == 0 for k in (top, top - 1)),
        'top': detail,
        'coeffs_N': [cf(N, k) for k in range(0, top + 1)],
        'mincoef': min(cf(N, k) for k in range(0, top + 1)),
    }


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
    graphs['P5_path'] = (5, [(i, i + 1) for i in range(4)])
    graphs['house'] = (5, [(0, 1), (1, 2), (2, 3), (3, 0), (1, 4), (2, 4)])
    graphs['K4ear'] = (5, [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3), (2, 4)])
    graphs['K4+tale'] = (6, [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3), (2, 4), (4, 5)])
    graphs['prism'] = (6, [(0, 1), (1, 2), (2, 0), (3, 4), (4, 5), (5, 3), (0, 3), (1, 4), (2, 5)])
    graphs['octahedron'] = (6, [(i, 3 + j) for i in range(3) for j in range(3)] +
                            [(0, 1), (1, 2), (2, 0), (3, 4), (4, 5), (5, 3)])
    # triangle with a pendant path
    graphs['K3+tail2'] = (6, [(0, 1), (1, 2), (2, 0), (1, 3), (3, 4), (4, 5)])

    out = {}
    for nm, (n, e) in graphs.items():
        out[nm] = analyze(nm, n, e)
        r = out[nm]
        print('%-11s n=%2d m=%2d  degN=%2d  (3n-5=%2d)  top2 vanish=%s  lowest=%s  mincoef=%d'
              % (nm, n, len(e), r['degN'], r['3n-5'], r['top2_vanish'], r['lowest_shell'], r['mincoef']))

    print('\n--- top-shell detail (k, D_BBp, D_BE_BpE, BBpE, neg_AD2, N) ---')
    for nm, r in out.items():
        print('==', nm, ' A=', r['A'], ' B=', r['B'], " B'=", r['Bp'], ' E=', r['E'], ' D=', r['D'])
        for k in sorted(r['top']):
            d = r['top'][k]
            if any(d.values()):
                print('   k=%2d  %8d %8d %8d %8d -> %8d' % (k, d['D_BBp'], d['D_BE_BpE'], d['BBpE'], d['neg_AD2'], d['N']))

    # battery
    rng = random.Random(1857)
    rows = []
    for _ in range(80):
        n = rng.choice([5, 6, 7])
        all_edges = [(i, j) for i in range(n) for j in range(i + 1, n)]
        m = rng.randint(n - 1, min(len(all_edges), n + 3))
        edges = rng.sample(all_edges, m)
        r = analyze('rnd', n, edges)
        rows.append({'n': n, 'm': m, 'edges': edges, 'degN': r['degN'], 'top': r['3n-5'],
                     'top2_vanish': r['top2_vanish'], 'lowest': r['lowest_shell'], 'mincoef': r['mincoef']})
    ok = sum(1 for r in rows if r['top2_vanish'])
    print('\nbattery: top-2-shells vanish in %d / %d' % (ok, len(rows)))
    deghist = {}
    for r in rows:
        deghist[r['degN']] = deghist.get(r['degN'], 0) + 1
    print('degN histogram:', deghist)
    print('all mincoef >= 0:', all(r['mincoef'] >= 0 for r in rows))
    for r in rows:
        if not r['top2_vanish']:
            print('COUNTEREXAMPLE:', json.dumps(r))
    with open('decycling_results/finiten/r1857_top_shell.json', 'w', encoding='utf-8') as f:
        json.dump({'named': out, 'battery': rows}, f, indent=1)


if __name__ == '__main__':
    main()
