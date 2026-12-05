# -*- coding: utf-8 -*-
"""Adversarial search for a counterexample to multivariate coefficientwise
nonnegativity of T_c on PURE STAR graphs (the compressed bottleneck A_Xi).
More extreme parameters: up to 5 non-terminal stars, multiplicities 0..3,
non-terminal subgraph U dense (up to 6 edges, may contain cycles/triangles).
"""
import json
import os
import random
from pure_star_mtp import build, classes, add, sub, mul


def main():
    rng = random.Random(20261116)
    rep = {'checked': 0, 'nonnegative': 0, 'negative': [],
           'max_terms': 0, 'max_min': None}
    for case in range(700):
        n_nt = rng.randint(2, 5)
        pure = [tuple(rng.randint(0, 3) for _ in range(3))
                for _ in range(n_nt)]
        poss = [(i, j) for i in range(n_nt) for j in range(i+1, n_nt)]
        ne = rng.randint(1, min(6, len(poss)))
        nt_edges = rng.sample(poss, ne)
        edges = build(pure, nt_edges, n_nt)
        if len(edges) > 15:
            continue
        n, aa, bb, cc, ee = classes(edges, ne)
        Z = add(n, aa, bb, cc, ee)
        Tc = sub(mul(add(n, bb, cc), add(n, aa, cc)), mul(n, Z))
        vals = [v for v in Tc.values() if v != 0]
        rep['checked'] += 1
        rep['max_terms'] = max(rep['max_terms'], len(vals))
        mn = min(vals) if vals else 0
        rep['max_min'] = mn if rep['max_min'] is None else min(rep['max_min'], mn)
        if mn < 0:
            rep['negative'].append({'pure': pure, 'nt_edges': nt_edges,
                                    'min': mn,
                                    'n_neg': sum(1 for v in vals if v < 0)})
            if len(rep['negative']) >= 5:
                break
        else:
            rep['nonnegative'] += 1
        if case % 100 == 0:
            print('case', case, 'ok', rep['nonnegative'],
                  'neg', len(rep['negative']), flush=True)
    rep['summary'] = {'checked': rep['checked'],
                      'nonnegative': rep['nonnegative'],
                      'negative_cases': len(rep['negative']),
                      'max_terms': rep['max_terms'],
                      'worst_min_coefficient': rep['max_min']}
    fn = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                      'pure_star_mtp2.json')
    with open(fn, 'w', encoding='utf-8') as f:
        json.dump(rep, f, ensure_ascii=False, indent=1)
    print(json.dumps(rep['summary'], ensure_ascii=False), flush=True)
    for x in rep['negative'][:3]:
        print('NEG', x, flush=True)


if __name__ == '__main__':
    main()
