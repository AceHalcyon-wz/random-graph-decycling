# -*- coding: utf-8 -*-
"""R1576 verify P4: sympy check of the four T(z) closed forms.

Doc definition (随机图去环数.md:1337, R1576-B):
    T(z) = sum_{A subset E} sgn(tau(A), tau(Abar)) z^{c_A + c_B}      (ALL A, not only forests)
    U(z) = sum_A sgn z^{beta_A+beta_B},  beta_A = |A| - n + c_A (cyclomatic number)
    identity T(z) = z^{2n-m} U(z),  Delta = [z^{2n-m}]T = U(0).
The task card's parenthetical "只取双森林染色" is checked separately: the double-forest-only
polynomial equals Delta * z^{2n-m} and would have ONLY a z^{2n-m} term, so it cannot reproduce
the claimed forms with z^5, z^6 terms; both variants are reported.

Self-written; sympy is used only for polynomial expansion/comparison.
"""
import json
import sympy as sp

OUT = 'research/r1576v_p4.json'
z = sp.symbols('z')
SGN = {(4, 0): 1, (3, 1): -1, (3, 2): -1, (1, 2): -1}
TERMS = (0, 1, 2)


def lab_of(n, edges, mask):
    par = list(range(n))

    def f(a):
        while par[a] != a:
            par[a] = par[par[a]]
            a = par[a]
        return a

    for k, (u, v) in enumerate(edges):
        if (mask >> k) & 1:
            a, b = f(u), f(v)
            if a != b:
                par[a] = b
    roots = {}
    out = []
    for v in range(n):
        r = f(v)
        if r not in roots:
            roots[r] = len(roots)
        out.append(roots[r])
    return out, len(roots)


def term_of(lab):
    t = [lab[q] for q in TERMS]
    if t[0] == t[1] == t[2]:
        return 0
    if t[0] == t[1]:
        return 1
    if t[0] == t[2]:
        return 2
    if t[1] == t[2]:
        return 3
    return 4


def T_polys(n, edges):
    m = len(edges)
    full = (1 << m) - 1
    T = sp.Integer(0)
    U = sp.Integer(0)
    Tdf = sp.Integer(0)
    delta = 0
    coeff_all = {}
    n_nonzero_colorings = 0
    for mask in range(1 << m):
        la, cA = lab_of(n, edges, mask)
        lb, cB = lab_of(n, edges, full ^ mask)
        s = SGN.get((term_of(la), term_of(lb)), 0)
        if not s:
            continue
        n_nonzero_colorings += 1
        d = cA + cB
        beta = d - (2 * n - m)
        assert beta >= 0
        T += s * z ** d
        U += s * z ** beta
        coeff_all[d] = coeff_all.get(d, 0) + s
        if d == 2 * n - m:      # both forests (R1574-B: tight iff both forests)
            Tdf += s * z ** d
            delta += s
    return {'T': sp.expand(T), 'U': sp.expand(U), 'Tdf': sp.expand(Tdf),
            'Delta': delta, 'coeff_all': dict(sorted(coeff_all.items())),
            'n_nonzero_colorings': n_nonzero_colorings}


GRAPHS = [
    ('g1', 5, [(0, 4), (2, 4), (0, 3), (2, 3), (1, 2), (3, 4)], sp.Integer(0)),
    ('g2', 5, [(0, 1), (0, 2), (0, 3), (0, 4), (1, 2), (3, 4)],
     sp.expand(6 * z ** 5 + 2 * z ** 6)),
    ('g3', 5, [(0, 3), (0, 4), (1, 3), (1, 4), (2, 3), (2, 4)],
     sp.expand(6 * z ** 5 + z ** 6)),
    ('g4', 5, [(0, 1), (1, 3), (2, 4), (3, 4), (0, 2), (1, 4), (2, 3)],
     sp.expand(6 * z ** 4 + 5 * z ** 5 + z ** 6)),
]


def main():
    out = {'definition': 'T(z)=sum_A sgn(tau(A),tau(Abar)) z^{cA+cB} over ALL A (doc R1576-B)',
           'graphs': [], 'verdicts': {}}
    all_ok = True
    for name, n, edges, claim in GRAPHS:
        m = len(edges)
        st = T_polys(n, edges)
        T, U, Tdf, delta = st['T'], st['U'], st['Tdf'], st['Delta']
        base = 2 * n - m
        ok_claim = sp.expand(T - claim) == 0
        ok_identity = sp.expand(T - z ** base * U) == 0
        ok_df = sp.expand(Tdf - delta * z ** base) == 0
        ok_df_zero = sp.expand(Tdf) == 0
        # coefficient of the lowest layer and one above
        c0 = sp.Poly(T, z).coeff_monomial(z ** base) if T != 0 else 0
        c1 = sp.Poly(T, z).coeff_monomial(z ** (base + 1)) if T != 0 else 0
        rec = {'name': name, 'n': n, 'm': m, 'edges': [list(e) for e in edges],
               '2n-m': base, 'n_nonzero_colorings': st['n_nonzero_colorings'],
               'T': str(sp.expand(T)), 'U': str(U),
               'T_double_forest_only': str(sp.expand(Tdf)),
               'Delta': delta,
               'coeff_all': st['coeff_all'],
               'claimed_T': str(claim),
               'ok_claim_full_T': bool(ok_claim),
               'ok_T_eq_zbase_times_U': bool(ok_identity),
               'ok_Tdf_eq_Delta_zbase': bool(ok_df),
               'Tdf_identically_zero': bool(ok_df_zero),
               'coeff_z_base': int(c0), 'coeff_z_base_plus_1': int(c1)}
        out['graphs'].append(rec)
        all_ok = all_ok and ok_claim and ok_identity and ok_df
        print(name, 'n=%d m=%d 2n-m=%d' % (n, m, base))
        print('  T   =', sp.expand(T))
        print('  claim=', claim, ' match:', ok_claim)
        print('  U   =', U, ' T == z^{2n-m}U:', ok_identity)
        print('  Tdf(only both-forests) =', sp.expand(Tdf), ' Delta =', delta,
              ' Tdf==Delta*z^base:', ok_df)
        print('  coeff_all:', st['coeff_all'], ' coeff[z^base]=', int(c0),
              ' coeff[z^{base+1}]=', int(c1))
        print()
    out['verdicts'] = {
        'all_four_closed_forms_match_full_T': all_ok,
        'card_parenthetical_double_forest_only_would_be_zero': all(
            g['Tdf_identically_zero'] for g in out['graphs']),
    }
    print('VERDICT:', out['verdicts'])
    with open(OUT, 'w', encoding='utf-8') as f:
        json.dump(out, f, ensure_ascii=False, indent=1, default=str)
    print('->', OUT)


if __name__ == '__main__':
    main()
