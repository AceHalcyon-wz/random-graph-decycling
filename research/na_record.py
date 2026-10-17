"""Write the R1186 (GAP-43 multi-cycle) probe summary to JSON."""
import json, os
from fractions import Fraction
from na_probe import check_graph, unlabeled_graphs
from na_poly import poly_num, is_2conn

def run(n, ts):
    graphs = unlabeled_graphs(n) or []
    checked = 0
    worst = None
    for E in graphs:
        if len(E) < n or not is_2conn(n, E):
            continue
        r = check_graph(n, E, ts, quad_only=False)
        if r is None:
            continue
        checked += 1
        d, t, e, p = r
        if worst is None or d < worst[0]:
            worst = (d, sorted(E), str(t), e, p)
    return checked, worst

def scan_n(n):
    """lowest-order coefficient sign scan over all 2-connected labelled configs."""
    graphs = unlabeled_graphs(n) or []
    total = 0; neg = 0; worst = None
    for E in graphs:
        if len(E) < n or not is_2conn(n, E):
            continue
        Eset = set(E)
        pairs = [(i, j) for i in range(n) for j in range(i + 1, n)]
        for e in [x for x in pairs if x not in Eset]:
            for uv in pairs:
                total += 1
                N = poly_num(n, E, e, uv)
                if not N:
                    continue
                L = 0
                while N[L] == 0:
                    L += 1
                if worst is None or N[L] < worst[0]:
                    worst = (N[L], n, sorted(E), e, uv, L)
                if N[L] < 0:
                    neg += 1
                deg = len(N) - 1
                for q in (1000, 100, 20):
                    for p in range(1, q):
                        s = 0
                        for k in range(deg + 1):
                            if N[k]:
                                s += N[k] * (p ** k) * (q ** (deg - k))
                        if s < 0:
                            neg += 1
    return total, neg, worst

if __name__ == '__main__':
    ts = [Fraction(j, 20) for j in range(1, 20)] + [Fraction(1, 100), Fraction(99, 100), Fraction(1, 2)]
    out = {'object': 'gap43_multicycle_gamma_ge_alpha',
           'equivalent_forms': ['gamma>=alpha', 'connectivity monotone under edge addition',
                                'connectivity monotone under vertex identification',
                                'Cov_mu(X,Y) <= mu(G1) (compensated NA)'],
           'literature_anchor': {
               'Kahn_conjecture_edge_NA_uniform_forest': 'OPEN (general); Grimmett-Winkler RSA 2004 verified n<=8 and n=9,m<=18',
               'Stark_AnnComb_2011': 'K_n large n only',
               'Ravichandran_Ciceksiz_2026': 'most graphs, lambda large; mean-field K_n',
               'Grimmett_Winkler_conjecture_RC_q_lt_1': 'edge negative correlation, conjectural'},
           'exhaustive_2connected': {}}
    for n in (4, 5, 6, 7):
        checked, worst = run(n, ts)
        if n <= 6:
            tot, neg, wlead = scan_n(n)
        else:
            tot, neg, wlead = None, None, None
        out['exhaustive_2connected'][str(n)] = {
            'graphs_checked': checked,
            'min_gamma_minus_alpha': None if worst is None else float(worst[0]),
            'argmin': None if worst is None else {'E': worst[1], 't': worst[2], 'e': worst[3], 'uv': worst[4]},
            'configs_scanned_leading': tot,
            'neg_sign_readings': neg,
            'worst_leading_coeff': None if wlead is None else wlead[0]}
        print(n, checked, None if worst is None else float(worst[0]), 'configs', tot, 'neg', neg, flush=True)
    path = os.path.join(os.path.dirname(__file__), '..', 'research', 'na_gap43_probe.json')
    with open(path, 'w', encoding='utf-8') as f:
        json.dump(out, f, ensure_ascii=False, indent=1)
    print('written', os.path.abspath(path))
