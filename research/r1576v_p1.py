# -*- coding: utf-8 -*-
"""R1576 verify P1 (independent): R1575-A double-partition identity.

Claim: for any (multi)graph G=(V,E) and indeterminates x,y,
  sum_{A subset E} x^{c_A} y^{c_B}
    = sum_{pi,sigma in Pi(V)} (x)_{|pi|} (y)_{|sigma|} 2^{|E(pi) cap E(sigma)|} [E subset E(pi) cup E(sigma)]
where c_A = #components of (V,A), (q)_j = q(q-1)...(q-j+1), E(pi) = edges inside blocks of pi.

Everything here is written from scratch (RGS partition enumeration, DSU, falling factorial).
No import from research/r*.py.
"""
import json, random
import sympy as sp

X, Y = sp.symbols('x y')
SEED = 20261023
OUT_PATH = 'research/r1576v_p1.json'


def partitions(n):
    """All set partitions of {0,...,n-1} as restricted-growth strings."""
    res = []

    def rec(i, cur, mx):
        if i == n:
            res.append(tuple(cur))
            return
        for b in range(mx + 2):
            cur.append(b)
            rec(i + 1, cur, max(mx, b))
            cur.pop()

    rec(0, [], -1)
    return res


def comp_labels(n, edges, mask):
    """DSU. Returns (canonical component labels of all n vertices, #components)."""
    par = list(range(n))

    def find(a):
        while par[a] != a:
            par[a] = par[par[a]]
            a = par[a]
        return a

    for k, (u, v) in enumerate(edges):
        if (mask >> k) & 1:
            a, b = find(u), find(v)
            if a != b:
                par[a] = b
    roots = {}
    labs = []
    for v in range(n):
        r = find(v)
        if r not in roots:
            roots[r] = len(roots)
        labs.append(roots[r])
    return labs, len(roots)


def edge_bitmask_of_partition(pi, edges):
    s = 0
    for k, (u, v) in enumerate(edges):
        if pi[u] == pi[v]:
            s |= 1 << k
    return s


def falling_num(j, q):
    r = 1
    for i in range(j):
        r *= (q - i)
    return r


def falling_poly(j):
    r = sp.Integer(1)
    for i in range(j):
        r *= (X - i)
    return sp.expand(r)


def falling_poly_y(j):
    r = sp.Integer(1)
    for i in range(j):
        r *= (Y - i)
    return sp.expand(r)


def coeffdict(expr):
    p = sp.Poly(sp.expand(expr), X, Y)
    return {tuple(mo): int(c) for mo, c in p.terms()}


def check_graph(name, n, edges, numeric_pairs):
    m = len(edges)
    full = (1 << m) - 1
    P = partitions(n)
    blk = [len(set(pi)) for pi in P]
    epi = [edge_bitmask_of_partition(pi, edges) for pi in P]
    # ---- LHS: count colorings by (c_A, c_B) ----
    cntL = {}
    cA_of_mask = [0] * (1 << m)
    cB_of_mask = [0] * (1 << m)
    for mask in range(1 << m):
        _, ca = comp_labels(n, edges, mask)
        _, cb = comp_labels(n, edges, full ^ mask)
        cA_of_mask[mask] = ca
        cB_of_mask[mask] = cb
        cntL[(ca, cb)] = cntL.get((ca, cb), 0) + 1
    # ---- RHS: group (|pi|,|sigma|,overlap) over feasible pairs ----
    cntR = {}
    for i in range(len(P)):
        ei = epi[i]
        for j in range(len(P)):
            if full & ~(ei | epi[j]):
                continue
            ov = bin(ei & epi[j]).count('1')
            key = (blk[i], blk[j], ov)
            cntR[key] = cntR.get(key, 0) + 1
    lhs = sp.expand(sum(c * X ** a * Y ** b for (a, b), c in cntL.items()))
    rhsterms = []
    for (j1, j2, ov), c in cntR.items():
        rhsterms.append(c * 2 ** ov * falling_poly(j1) * falling_poly_y(j2))
    rhs = sp.expand(sum(rhsterms))
    diff = sp.expand(lhs - rhs)
    ok_sym = (diff == 0)
    cl, cr = coeffdict(lhs), coeffdict(rhs)
    ok_coef = (cl == cr)
    # ---- numeric path, no sympy ----
    num = {}
    for (xv, yv) in numeric_pairs:
        lv = 0
        for mask in range(1 << m):
            lv += (xv ** cA_of_mask[mask]) * (yv ** cB_of_mask[mask])
        rv = 0
        for (j1, j2, ov), c in cntR.items():
            rv += c * falling_num(j1, xv) * falling_num(j2, yv) * 2 ** ov
        num['%d,%d' % (xv, yv)] = {'lhs': lv, 'rhs': rv, 'equal': lv == rv}
    rec = {
        'name': name, 'n': n, 'm': m,
        'edges': [list(e) for e in edges],
        'is_multigraph': len(set(tuple(sorted(e)) for e in edges)) != m,
        'sympy_expand_diff_zero': bool(ok_sym),
        'coefficient_dicts_equal': bool(ok_coef),
        'lhs_num_monomials': len(cl),
        'lhs_total_degree_support': sorted(set(sum(k) for k in cl)),
        'numeric': num,
    }
    if not (ok_sym and ok_coef and all(v['equal'] for v in num.values())):
        rec['WITNESS_diff_str'] = sp.sstr(diff)[:400]
    return rec


def main():
    rng = random.Random(SEED)
    cases = []

    def add(name, n, edges):
        cases.append((name, n, [tuple(e) for e in edges]))

    # n=5: 6 random simple graphs
    pairs5 = [(i, j) for i in range(5) for j in range(i + 1, 5)]
    for t, m in enumerate([4, 5, 6, 7, 8, 9]):
        add('rand_n5_%d' % t, 5, rng.sample(pairs5, m))
    # n=6: 3 random simple graphs
    pairs6 = [(i, j) for i in range(6) for j in range(i + 1, 6)]
    for t, m in enumerate([6, 9, 12]):
        add('rand_n6_%d' % t, 6, rng.sample(pairs6, m))
    # multigraphs (parallel edges)
    add('multi_n4', 4, [(0, 1), (0, 1), (1, 2), (2, 3), (3, 0), (0, 2)])
    add('multi_n5', 5, [(0, 1), (1, 2), (2, 0), (0, 3), (3, 4), (4, 0), (1, 3), (1, 3)])
    add('multi_n3_triple', 3, [(0, 1), (0, 1), (0, 1), (1, 2), (0, 2)])

    numeric_pairs = [(1, 1), (0, 2), (2, 3)]
    results = [check_graph(name, n, edges, numeric_pairs) for name, n, edges in cases]

    nbad = 0
    for r in results:
        ok = r['sympy_expand_diff_zero'] and r['coefficient_dicts_equal'] and \
            all(v['equal'] for v in r['numeric'].values())
        if not ok:
            nbad += 1
        print('%-16s n=%d m=%d mult=%d  sympy_zero=%s coefs_eq=%s numeric=%s'
              % (r['name'], r['n'], r['m'], int(r['is_multigraph']),
                 r['sympy_expand_diff_zero'], r['coefficient_dicts_equal'],
                 'OK' if ok else 'FAIL'))
    out = {'seed': SEED, 'identity': 'R1575-A double partition',
           'cases': results, 'n_cases': len(results), 'n_failing': nbad,
           'numeric_pairs': [list(p) for p in numeric_pairs]}
    with open(OUT_PATH, 'w', encoding='utf-8') as f:
        json.dump(out, f, ensure_ascii=False, indent=1)
    print('CASES', len(results), 'FAILING', nbad, '->', OUT_PATH)


if __name__ == '__main__':
    main()
