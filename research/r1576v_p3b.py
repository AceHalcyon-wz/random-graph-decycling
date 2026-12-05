# -*- coding: utf-8 -*-
"""R1576 verify P3 supplementary: exhaustive layer tables + replication of the doc's
lexicographic-prefix 5000-graph samples (research/r1576d_law.py uses itertools.combinations
lex order and stops at 5000 graphs per layer, so the doc's n=6 nonzero counts are prefix samples).

Self-written from scratch; only the sampling *convention* mirrors the reference script's.
"""
import json, itertools

OUT = 'research/r1576v_p3b.json'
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


def delta(n, edges):
    m = len(edges)
    full = (1 << m) - 1
    tot = 0
    for mask in range(1 << m):
        la, cA = lab_of(n, edges, mask)
        lb, cB = lab_of(n, edges, full ^ mask)
        if cA + cB != 2 * n - m:
            continue
        tot += SGN.get((term_of(la), term_of(lb)), 0)
    return tot


def layer(n, m):
    allp = [(i, j) for i in range(n) for j in range(i + 1, n)]
    total = 0
    nz_full = 0
    mx_full = 0
    hist_full = {}
    nz_pre = 0
    mx_pre = 0
    hist_pre = {}
    pre = 0
    for comb in itertools.combinations(allp, m):
        d = delta(n, list(comb))
        total += 1
        if d:
            nz_full += 1
            hist_full[d] = hist_full.get(d, 0) + 1
        mx_full = max(mx_full, abs(d))
        if pre < 5000:
            pre += 1
            if d:
                nz_pre += 1
                hist_pre[d] = hist_pre.get(d, 0) + 1
            mx_pre = max(mx_pre, abs(d))
    return {'n': n, 'm': m, '2n-m': 2 * n - m, 'total_graphs': total,
            'prefix5000_nonzero': nz_pre, 'prefix5000_maxabs': mx_pre,
            'prefix5000_hist': {str(k): v for k, v in sorted(hist_pre.items())},
            'full_nonzero': nz_full, 'full_maxabs': mx_full,
            'full_hist': {str(k): v for k, v in sorted(hist_full.items())}}


def main():
    out = {'note': 'prefix5000 = first 5000 graphs in itertools.combinations lex order, '
                   'the same sampling convention as research/r1576d_law.py (limit=5000).',
           'n5': [], 'n6': []}
    print('--- n=5 exhaustive layers m=3..10 ---')
    for m in range(3, 11):
        rec = layer(5, m)
        out['n5'].append(rec)
        print('n=5 m=%2d total=%4d nonzero=%3d max|D|=%d hist=%s' %
              (m, rec['total_graphs'], rec['full_nonzero'], rec['full_maxabs'], rec['full_hist']))
    print('--- n=6 exhaustive layers m=3..8, prefix-5000 m=9 ---')
    for m in range(3, 10):
        rec = layer(6, m)
        out['n6'].append(rec)
        print('n=6 m=%2d total=%4d prefix(nz=%3d,max=%d)  full(nz=%4d,max=%d)' %
              (m, rec['total_graphs'], rec['prefix5000_nonzero'], rec['prefix5000_maxabs'],
               rec['full_nonzero'], rec['full_maxabs']))
    with open(OUT, 'w', encoding='utf-8') as f:
        json.dump(out, f, ensure_ascii=False, indent=1)
    print('->', OUT)


if __name__ == '__main__':
    main()
