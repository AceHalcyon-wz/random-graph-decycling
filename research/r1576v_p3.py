# -*- coding: utf-8 -*-
"""R1576 verify P3 (independent): audit the Delta table.

Terminals 0=g, 1=a, 2=b.  For a coloring A | Abar of E with BOTH sides forests,
type by (tau(A), tau(Abar)) where tau = terminal partition:
  I  = all three terminals merged          (c >= 1)
  T1 = {g,a} merged, b separate            (c >= 2)
  T2 = {g,b} merged, a separate            (c >= 2)
  P  = {a,b} merged, g separate            (c >= 2)
  S  = all three pairwise separate         (c >= 3)
Ordered sign  sgn = +[S,I] - [P,T1] - [P,T2] - [T1,T2]  (ordered pair convention, as in doc).
Delta := sum over double-forest colorings A|Abar of sgn(tau(A),tau(Abar)).
Also computed independently in the unordered (symmetric) convention to cross-check.

Audit:
 (a) n=5, m=6: ALL 210 graphs, Delta = 0.
 (b) n=6 m=8 random 300 graphs, n=7 m=10 random 300 graphs, Delta = 0.
 (c) positive controls: n=5 m=5 x50, n=6 m=7 x50, n=7 m=9 x50 -> report #nonzero, max|Delta|.
     (supplemented by exhaustive n=5 m=5 and n=6 m=7 runs, which are affordable)
 (d) pigeonhole proposition: m >= 2n-3 => Delta = 0.  Own proof + sampled check.

Self-written: RGS partitions, DSU, no import from research/r*.py.
"""
import json, random, itertools

SEED_A = 20261023
SEED_B1 = 20261024
SEED_B2 = 20261025
SEED_C1 = 20261026
SEED_C2 = 20261027
SEED_C3 = 20261028
SEED_D = 20261029
OUT_PATH = 'research/r1576v_p3.json'


def partitions(n):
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


P3LIST = partitions(3)  # I, T1, T2, P, S
TYPE_IDX = {p: i for i, p in enumerate(P3LIST)}
TYPE_NAME = ['I', 'T1', 'T2', 'P', 'S']
# ordered (tau(A) , tau(Abar)) sign table, exactly as stated
SIGN_ORD = {(4, 0): 1, (3, 1): -1, (3, 2): -1, (1, 2): -1}
# unordered counterpart, for the complement-symmetry cross-check
SIGN_SYM = {frozenset((4, 0)): 1, frozenset((3, 1)): -1,
            frozenset((3, 2)): -1, frozenset((1, 2)): -1}


def canon(t):
    mp = {}
    out = []
    for a in t:
        if a not in mp:
            mp[a] = len(mp)
        out.append(mp[a])
    return tuple(out)


def comp_labels(n, edges, mask):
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


TERMS = (0, 1, 2)


def delta_stats(n, edges):
    """Return dict with Delta (ordered), Delta_sym, #double-forest colorings, tight-info."""
    m = len(edges)
    full = (1 << m) - 1
    ncomp = [0] * (1 << m)
    forest = [False] * (1 << m)
    typ = [0] * (1 << m)
    blk = [0] * (1 << m)   # number of terminal blocks of tau
    nbfact = [1] * 6
    for i in range(1, 6):
        nbfact[i] = nbfact[i - 1] * i
    for mask in range(1 << m):
        labs, c = comp_labels(n, edges, mask)
        ncomp[mask] = c
        forest[mask] = (bin(mask).count('1') == n - c)
        t = canon(tuple(labs[q] for q in TERMS))
        typ[mask] = TYPE_IDX[t]
        blk[mask] = len(set(t))
    d_ord = 0
    d_sym = 0
    n_pair = 0
    tight_ok = True
    dist = {}
    for mask in range(1 << m):
        if not (forest[mask] and forest[full ^ mask]):
            continue
        n_pair += 1
        a = typ[mask]
        b = typ[full ^ mask]
        ca, cb = ncomp[mask], ncomp[full ^ mask]
        assert ca + cb == 2 * n - m, (ca, cb, n)
        so = SIGN_ORD.get((a, b), 0)
        ss = SIGN_SYM.get(frozenset((a, b)), 0)
        d_ord += so
        d_sym += ss
        if so or ss:
            # sign-supported colorings: must be tight (every component has a terminal)
            if not (ca == blk[mask] and cb == blk[full ^ mask]):
                tight_ok = False
            dist[(TYPE_NAME[a], TYPE_NAME[b])] = dist.get((TYPE_NAME[a], TYPE_NAME[b]), 0) + 1
    return {'delta_ordered': d_ord, 'delta_sym': d_sym,
            'n_double_forest_colorings': n_pair,
            'sign_supported_tight': tight_ok,
            'sign_dist': {'%s/%s' % k: v for k, v in dist.items()},
            'm': m, 'n': n}


def summarize(n, m, graphs, label, tag):
    nz = []
    mx = 0
    tot_pairs = 0
    mism = 0
    tight_viol = 0
    dist_total = {}
    for gi, E in enumerate(graphs):
        st = delta_stats(n, E)
        d = st['delta_ordered']
        tot_pairs += st['n_double_forest_colorings']
        if d != st['delta_sym']:
            mism += 1
        if not st['sign_supported_tight']:
            tight_viol += 1
        for k, v in st['sign_dist'].items():
            dist_total[k] = dist_total.get(k, 0) + v
        if d != 0:
            nz.append({'graph_index': gi, 'edges': [list(e) for e in E], 'delta': d})
        mx = max(mx, abs(d))
    rec = {'label': label, 'tag': tag, 'n': n, 'm': m, 'n_graphs': len(graphs),
           'n_nonzero': len(nz), 'max_abs_delta': mx,
           'total_double_forest_colorings': tot_pairs,
           'ordered_vs_symmetric_mismatch': mism,
           'tightness_violations_at_sign_support': tight_viol,
           'sign_type_distribution': dict(sorted(dist_total.items())),
           'nonzero_examples': nz[:5]}
    return rec


def random_simple(n, m, rng):
    pairs = [(i, j) for i in range(n) for j in range(i + 1, n)]
    return rng.sample(pairs, m)


def random_multi(n, m, rng):
    pairs = [(i, j) for i in range(n) for j in range(i + 1, n)]
    return [rng.choice(pairs) for _ in range(m)]


def run_a():
    pairs = [(i, j) for i in range(5) for j in range(i + 1, 5)]
    graphs = [list(c) for c in itertools.combinations(pairs, 6)]
    return summarize(5, 6, graphs, 'exhaustive n=5 m=6', 'a')


def run_b():
    out = []
    rng = random.Random(SEED_B1)
    graphs = [random_simple(6, 8, rng) for _ in range(300)]
    out.append(summarize(6, 8, graphs, 'random n=6 m=8 x300 seed=%d' % SEED_B1, 'b'))
    rng = random.Random(SEED_B2)
    graphs = [random_simple(7, 10, rng) for _ in range(300)]
    out.append(summarize(7, 10, graphs, 'random n=7 m=10 x300 seed=%d' % SEED_B2, 'b'))
    return out


def run_c():
    out = []
    rng = random.Random(SEED_C1)
    out.append(summarize(5, 5, [random_simple(5, 5, rng) for _ in range(50)],
                         'random n=5 m=5 x50 seed=%d' % SEED_C1, 'c'))
    rng = random.Random(SEED_C2)
    out.append(summarize(6, 7, [random_simple(6, 7, rng) for _ in range(50)],
                         'random n=6 m=7 x50 seed=%d' % SEED_C2, 'c'))
    rng = random.Random(SEED_C3)
    out.append(summarize(7, 9, [random_simple(7, 9, rng) for _ in range(50)],
                         'random n=7 m=9 x50 seed=%d' % SEED_C3, 'c'))
    # --- supplementary positive controls (affordable exhaustive / larger samples) ---
    pairs5 = [(i, j) for i in range(5) for j in range(i + 1, 5)]
    out.append(summarize(5, 5, [list(c) for c in itertools.combinations(pairs5, 5)],
                         'EXHAUSTIVE n=5 m=5 (all 252)', 'c-supp'))
    pairs6 = [(i, j) for i in range(6) for j in range(i + 1, 6)]
    out.append(summarize(6, 7, [list(c) for c in itertools.combinations(pairs6, 7)],
                         'EXHAUSTIVE n=6 m=7 (all 6435)', 'c-supp'))
    rng = random.Random(SEED_C3 + 17)
    out.append(summarize(7, 9, [random_simple(7, 9, rng) for _ in range(1000)],
                         'random n=7 m=9 x1000 seed=%d' % (SEED_C3 + 17), 'c-supp'))
    return out


def run_d():
    """Pigeonhole proposition m >= 2n-3 => Delta = 0: sampled verification."""
    samples = []
    # n=5: m=7..10 exhaustive (C(10,m) graphs)
    pairs5 = [(i, j) for i in range(5) for j in range(i + 1, 5)]
    for m in range(7, 11):
        graphs = [list(c) for c in itertools.combinations(pairs5, m)]
        samples.append(summarize(5, m, graphs, 'EXHAUSTIVE n=5 m=%d (all %d)' % (m, len(graphs)), 'd'))
    # n=6: m=9..15 sample 10 each
    rng = random.Random(SEED_D)
    for m in range(9, 16):
        graphs = [random_simple(6, m, rng) for _ in range(10)]
        samples.append(summarize(6, m, graphs, 'random n=6 m=%d x10 seed=%d' % (m, SEED_D), 'd'))
    # n=7: m=11..14 sample 5 each
    rng = random.Random(SEED_D + 1)
    for m in range(11, 15):
        graphs = [random_simple(7, m, rng) for _ in range(5)]
        samples.append(summarize(7, m, graphs, 'random n=7 m=%d x5 seed=%d' % (m, SEED_D + 1), 'd'))
    # n=8: m=13..15 sample 3 each
    rng = random.Random(SEED_D + 2)
    for m in range(13, 16):
        graphs = [random_simple(8, m, rng) for _ in range(3)]
        samples.append(summarize(8, m, graphs, 'random n=8 m=%d x3 seed=%d' % (m, SEED_D + 2), 'd'))
    # multigraph spot checks (parallel edges allowed): n=5 m=7, n=6 m=9
    rng = random.Random(SEED_D + 3)
    samples.append(summarize(5, 7, [random_multi(5, 7, rng) for _ in range(20)],
                             'random multigraph n=5 m=7 x20 seed=%d' % (SEED_D + 3), 'd'))
    samples.append(summarize(6, 9, [random_multi(6, 9, rng) for _ in range(20)],
                             'random multigraph n=6 m=9 x20 seed=%d' % (SEED_D + 3), 'd'))
    all_zero = all(s['n_nonzero'] == 0 for s in samples)
    return {'self_proof': (
        'For a coloring with both A and Abar forests, |A| = n-cA and |B| = n-cB, '
        'hence cA+cB = 2n-m (independent of the coloring). In every sign-supported ordered '
        'type pair the number of terminal blocks satisfies bA+bB >= 4: (S,I)->3+1, '
        '(P,T1)->2+2, (P,T2)->2+2, (T1,T2)->2+2. Since every component contains at most one '
        'terminal block, bA <= cA and bB <= cB, so 4 <= bA+bB <= cA+cB = 2n-m, i.e. m <= 2n-4. '
        'Therefore for m >= 2n-3 we get 2n-m <= 3 < 4, no double-forest coloring can have a '
        'sign-supported type pair, and Delta = 0 identically. At the boundary m = 2n-4 the same '
        'inequalities force cA = bA and cB = bB: every sign-supporting coloring is tight '
        '(each component contains a terminal).'),
        'samples': samples, 'all_samples_zero': all_zero}


def main():
    print('--- (a) exhaustive n=5 m=6 ---')
    ra = run_a()
    print(ra)
    print('--- (b) m=2n-4 layers ---')
    rb = run_b()
    for r in rb:
        print(r['label'], 'graphs', r['n_graphs'], 'nonzero', r['n_nonzero'],
              'max|D|', r['max_abs_delta'], 'pairs', r['total_double_forest_colorings'],
              'ord/sym mismatch', r['ordered_vs_symmetric_mismatch'])
    print('--- (c) positive controls ---')
    rc = run_c()
    for r in rc:
        print(r['label'], 'graphs', r['n_graphs'], 'nonzero', r['n_nonzero'],
              'max|D|', r['max_abs_delta'], 'pairs', r['total_double_forest_colorings'])
    print('--- (d) pigeonhole m>=2n-3 ---')
    rd = run_d()
    for r in rd['samples']:
        print(r['label'], 'graphs', r['n_graphs'], 'nonzero', r['n_nonzero'], 'max|D|', r['max_abs_delta'])
    print('all d samples zero:', rd['all_samples_zero'])
    out = {'seeds': dict(A=SEED_A, B1=SEED_B1, B2=SEED_B2, C1=SEED_C1, C2=SEED_C2,
                         C3=SEED_C3, D=SEED_D),
           'a': ra, 'b': rb, 'c': rc, 'd': rd,
           'verdict_a': ra['n_nonzero'] == 0,
           'verdict_b': all(r['n_nonzero'] == 0 for r in rb),
           'verdict_c_positive_control_works': any(r['n_nonzero'] > 0 for r in rc),
           'verdict_d': rd['all_samples_zero']}
    with open(OUT_PATH, 'w', encoding='utf-8') as f:
        json.dump(out, f, ensure_ascii=False, indent=1)
    print('->', OUT_PATH)


if __name__ == '__main__':
    main()
