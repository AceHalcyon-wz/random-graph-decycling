# R1856: per-shell ledger of N = D(BB'+BE+B'E) + BB'E - A D^2 on K4,
# plus K3,3, Petersen, and a random battery.  Goal: locate per t-shell
# where the single negative term -A D^2 is compensated, and test
# shell-wise domination candidates.
import json, random
from sympy import Integer, Poly, symbols, expand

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


def coef(p, k):
    return int(Poly(expand(p), t).coeff_monomial(t ** k))


def ledger(name, n, edges, u, v, w):
    A, B, Bp, E, D = types5(n, edges, u, v, w)
    terms = [
        ('D_BBp', expand(D * B * Bp)),
        ('D_BE_BpE', expand(D * (B + Bp) * E)),
        ('BBpE', expand(B * Bp * E)),
        ('neg_AD2', expand(-A * D * D)),
    ]
    N = sum(p for _, p in terms)
    # sanity: N must equal D(BB'+BE+B'E)+BB'E-AD^2 and be >= 0 coefficientwise
    deg = 2 * (n - 1) + 2
    rows = []
    for k in range(deg + 1):
        row = {'k': k}
        s = 0
        for nm, p in terms:
            c = coef(p, k)
            row[nm] = c
            s += c
        row['total'] = s
        rows.append(row)
    ncoef = [r['total'] for r in rows]
    nz = [i for i, c in enumerate(ncoef) if c != 0]
    trunc = None if not nz else len(ncoef) - 1 - max(nz)
    return {
        'name': name,
        'A': str(A), 'B': str(B), 'Bp': str(Bp), 'E': str(E), 'D': str(D),
        'N': str(expand(N)),
        'mincoefN': min(ncoef),
        'rows': rows,
        'trunc': trunc,
    }


def shell_flags(res):
    """Which positive terms are active at the first shell where neg_AD2 != 0."""
    rows = res['rows']
    active = [r for r in rows if r['neg_AD2'] != 0]
    if not active:
        return {'first_neg': None}
    k0 = active[0]['k']
    r0 = rows[k0]
    return {
        'first_neg': k0,
        'at_first': {k: v for k, v in r0.items() if k != 'k'},
        'D_BBp_covers_all': all(r['neg_AD2'] == 0 or r['D_BBp'] >= -r['neg_AD2'] for r in rows),
        'deficit_max': max(((-r['neg_AD2']) - r['D_BBp']) for r in rows),
        'deficit_k': max(rows, key=lambda r: (-r['neg_AD2']) - r['D_BBp'])['k'],
    }


def random_battery(trials=120, seed=1856):
    rng = random.Random(seed)
    out = []
    for _ in range(trials):
        n = rng.choice([5, 6, 7])
        all_edges = [(i, j) for i in range(n) for j in range(i + 1, n)]
        m = rng.randint(n - 1, min(len(all_edges), n + 3))
        edges = rng.sample(all_edges, m)
        u, v, w = 0, 1, 2
        A, B, Bp, E, D = types5(n, edges, u, v, w)
        terms = [expand(D * B * Bp), expand(D * (B + Bp) * E), expand(B * Bp * E), expand(-A * D * D)]
        deg = 2 * (n - 1) + 2
        coefs = [[coef(p, k) for k in range(deg + 1)] for p in terms]
        tot = [sum(c[k] for c in coefs) for k in range(deg + 1)]
        negk = [k for k in range(deg + 1) if coefs[3][k] != 0]
        first = negk[0] if negk else None
        rec = {
            'n': n, 'm': m, 'edges': edges,
            'min_N': min(tot), 'first_neg': first,
            'D_BBp_covers': all(coefs[3][k] == 0 or coefs[0][k] >= -coefs[3][k] for k in range(deg + 1)),
            'BBpE_only_at_first': (first is not None and coefs[0][first] == 0 and coefs[1][first] == 0),
            'D_BE_at_first': (first is not None and coefs[1][first] != 0),
        }
        out.append(rec)
    return out


def main():
    res = {}
    K4 = [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)]
    res['K4'] = ledger('K4', 4, K4, 0, 1, 2)
    K33 = [(i, 3 + j) for i in range(3) for j in range(3)]
    res['K33'] = ledger('K3,3', 6, K33, 0, 1, 2)
    Pet = [(0, 1), (1, 2), (2, 3), (3, 4), (4, 0), (5, 6), (6, 7), (7, 8), (8, 9), (9, 5),
           (0, 5), (1, 6), (2, 7), (3, 8), (4, 9)]
    res['Petersen'] = ledger('Petersen', 10, Pet, 0, 1, 2)
    # star + edge (a tree with one Steiner center plus one extra vertex)
    star4 = [(0, 3), (1, 3), (2, 3)]
    res['K1,3'] = ledger('K1,3', 4, star4, 0, 1, 2)
    flags = {k: shell_flags(v) for k, v in res.items()}
    bat = random_battery()
    summary = {
        'first_neg_hist': {},
        'D_BBp_covers_count': sum(1 for r in bat if r['D_BBp_covers']),
        'BBpE_only_at_first': sum(1 for r in bat if r['BBpE_only_at_first']),
        'D_BE_at_first': sum(1 for r in bat if r['D_BE_at_first']),
        'min_N_min': min(r['min_N'] for r in bat),
        'trials': len(bat),
    }
    for r in bat:
        key = str(r['first_neg'])
        summary['first_neg_hist'][key] = summary['first_neg_hist'].get(key, 0) + 1
    out = {'ledger': res, 'flags': flags, 'battery': summary, 'battery_raw': bat}
    with open('decycling_results/finiten/r1856_shell_ledger.json', 'w', encoding='utf-8') as f:
        json.dump(out, f, indent=1)

    print('=== shell ledger ===')
    for nm, L in res.items():
        print('---', nm, ' A=', L['A'], ' B=', L['B'], " B'=", L['Bp'], ' E=', L['E'], ' D=', L['D'])
        hdr = ['k', 'D_BBp', 'D_BE_BpE', 'BBpE', 'neg_AD2', 'total']
        print(' '.join(hdr))
        for r in L['rows']:
            if any(r[h] != 0 for h in hdr[1:]):
                print(' '.join(str(r[h]) for h in hdr))
        print('mincoefN =', L['mincoefN'], ' truncation =', L['trunc'])
        print('flags:', flags[nm])
    print('=== battery ===')
    print(json.dumps(summary, indent=1))
    bad = [r for r in bat if not r['D_BBp_covers']]
    print('D_BBp fails to cover -AD2 shellwise in', len(bad), 'cases')
    for r in bad[:6]:
        print(json.dumps(r))


if __name__ == '__main__':
    main()
