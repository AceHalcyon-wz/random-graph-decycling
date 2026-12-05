"""R2012: vertex-elimination expansion of Delta and the (0,1,2)-port structure.

Checks, for adjacent e=(u,v), f=(v,w):
  H = G - v, sums over forests F0 of H with d_C(v) = |N_G(v) cap C|:
  S      = sum_{u~w} t^{|F0|} prod_{C != C*} (1+d_C t)
  D1     = sum_{u!~w} t^{|F0|} prod_{C != Cu,Cw}(1+d_C t)
  Dx     = same as D1 with extra weight x in {a_u, a_w, a_u a_w}
  E      = sum_{u~w} a_{C*} t^{|F0|} prod_{C != C*}(1+d_C t)
  then  Delta = S^2 + S D1 + t S (D_{a_u}+D_{a_w}) - t D1 E
                + t^2 (D_{a_u} D_{a_w} - D1 D_{a_u a_w}).
"""
import sys, random, itertools
sys.path.insert(0, '.')
from b_c_structure import contract_labels, Zof, delta_of, pmul, padd, psub

def pscale(p, c):
    return [c * x for x in p]

def forest_list(n, edges):
    """enumerate all forests of a simple graph as (frozenset of edge idx, bitmask)."""
    m = len(edges)
    out = []
    for mask in range(1 << m):
        par = list(range(n))
        def find(x):
            while par[x] != x:
                par[x] = par[par[x]]
                x = par[x]
            return x
        ok = True
        for i in range(m):
            if (mask >> i) & 1:
                a, b = edges[i]
                ra, rb = find(a), find(b)
                if ra == rb:
                    ok = False
                    break
                par[ra] = rb
        if ok:
            out.append(mask)
    return out

def comps_of(n, edges, mask):
    par = list(range(n))
    def find(x):
        while par[x] != x:
            par[x] = par[par[x]]
            x = par[x]
        return x
    for i, (a, b) in enumerate(edges):
        if (mask >> i) & 1:
            ra, rb = find(a), find(b)
            if ra != rb:
                par[ra] = rb
    comp = {}
    for x in range(n):
        comp.setdefault(find(x), []).append(x)
    return list(comp.values())

def poly_prod(factors):
    out = [1]
    for f in factors:
        out = pmul(out, f)
    return out

def delta_parts(n, edges, u, v, w):
    """edges: list of (a,b); e=(u,v)=edge at index ei, f=(v,w) index fi.
    Return dict of polynomials S,D1,Dau,Daw,Dauw,E and len(P) check."""
    ei = edges.index((u, v)) if (u, v) in edges else edges.index((v, u))
    fi = edges.index((v, w)) if (v, w) in edges else edges.index((w, v))
    # H = G - v
    remap = [x for x in range(n) if x != v]
    idx = {x: i for i, x in enumerate(remap)}
    H_edges = [(idx[a], idx[b]) for (a, b) in edges if a != v and b != v]
    nH = len(remap)
    # neighbour set of v in each H-vertex
    nbr = set()
    for (a, b) in edges:
        if a == v:
            nbr.add(b)
        elif b == v:
            nbr.add(a)
    nbr.discard(v)
    ii = idx_of = idx  # alias
    # u,w positions in H
    pu, pw = idx_of[u], idx_of[w]
    S = [0]
    D1 = [0]
    Dau = [0]
    Daw = [0]
    Dauw = [0]
    E = [0]
    for mask in forest_list(nH, H_edges):
        comps = comps_of(nH, H_edges, mask)
        # component of u, of w
        cu = next(C for C in comps if pu in C)
        cw = next(C for C in comps if pw in C)
        d = {}
        for C in comps:
            d[id(C)] = sum(1 for x in C if remap[x] in nbr)
        k = bin(mask).count('1')
        tk = [0] * (k + 1)
        tk[k] = 1
        if cu is cw or cu == cw:
            a = d[id(cu)]
            rest = poly_prod([[1, d[id(C)] * 1] and [1, d[id(C)]] for C in comps if C is not cu])
            # product over other comps of (1 + d_C t)
            S = padd(S, pmul(tk, rest))
            E = padd(E, pmul(tk, pscale(rest, a)))
        else:
            rest = poly_prod([[1, d[id(C)]] for C in comps if C is not cu and C is not cw])
            au = d[id(cu)]
            aw = d[id(cw)]
            D1 = padd(D1, pmul(tk, rest))
            Dau = padd(Dau, pmul(tk, pscale(rest, au)))
            Daw = padd(Daw, pmul(tk, pscale(rest, aw)))
            Dauw = padd(Dauw, pmul(tk, pscale(rest, au * aw)))
    return dict(S=S, D1=D1, Dau=Dau, Daw=Daw, Dauw=Dauw, E=E)

def delta_formula(parts):
    S, D1, Dau, Daw, Dauw, E = parts['S'], parts['D1'], parts['Dau'], parts['Daw'], parts['Dauw'], parts['E']
    tS = [0] + S
    tD1 = [0] + D1
    term1 = pmul(S, S)
    term2 = pmul(S, D1)
    term3 = pmul(tS, padd(Dau, Daw))
    term4 = pscale(pmul(tD1, E), -1)
    bracket = psub(pmul(Dau, Daw), pmul(D1, Dauw))
    term5 = [0, 0] + bracket
    out = padd(padd(term1, term2), padd(term3, padd(term4, term5)))
    return out

def delta_ref(n, edges, u, v, w):
    lab = [(a, b, i) for i, (a, b) in enumerate(edges)]
    ei = next(i for i, (a, b) in enumerate(edges) if (a, b) == (u, v) or (a, b) == (v, u))
    fi = next(i for i, (a, b) in enumerate(edges) if (a, b) == (v, w) or (a, b) == (w, v))
    return delta_of(n, lab, ei, fi)

def is_forest_of(n, edges, mask):
    m = len(edges)
    par = list(range(n))
    def find(x):
        while par[x] != x:
            par[x] = par[par[x]]
            x = par[x]
        return x
    for i in range(m):
        if (mask >> i) & 1:
            a, b = edges[i]
            ra, rb = find(a), find(b)
            if ra == rb:
                return False
            par[ra] = rb
    return True

def rand_conn(rng, n, m):
    while True:
        es = set()
        while len(es) < m:
            a, b = rng.sample(range(n), 2)
            es.add((min(a, b), max(a, b)))
        edges = sorted(es)
        # connected check
        par = list(range(n))
        def find(x):
            while par[x] != x:
                par[x] = par[par[x]]
                x = par[x]
            return x
        for a, b in edges:
            ra, rb = find(a), find(b)
            if ra != rb:
                par[ra] = rb
        if len({find(x) for x in range(n)}) == 1:
            return edges

def check_identity(trials=200, seed=2012):
    rng = random.Random(seed)
    good = 0
    bad = []
    for trial in range(trials):
        n = rng.randint(4, 7)
        m = rng.randint(n, min(n * (n - 1) // 2, n + 4))
        edges = rand_conn(rng, n, m)
        # pick v with degree>=2 and two neighbours u,w
        cand = [x for x in range(n) if sum(1 for (a, b) in edges if a == x or b == x) >= 2]
        if not cand:
            continue
        v = rng.choice(cand)
        nb = [y for (a, b) in edges for y in ((b,) if a == v else (a,) if b == v else ())]
        if len(nb) < 2:
            continue
        u, w = rng.sample(nb, 2)
        if (u, w) in edges or (w, u) in edges:
            pass  # uw may exist (triangle); both cases fine
        ref = delta_ref(n, edges, u, v, w)
        parts = delta_parts(n, edges, u, v, w)
        got = delta_formula(parts)
        L = max(len(ref), len(got))
        ref = ref + [0] * (L - len(ref))
        got = got + [0] * (L - len(got))
        if ref == got:
            good += 1
        else:
            bad.append((n, edges, v, u, w, ref, got))
    return good, bad

def show_factors(name, edges, n, u, v, w):
    import sympy as sp
    t = sp.symbols('t')
    d = delta_ref(n, edges, u, v, w)
    P = sum(c * t ** i for i, c in enumerate(d))
    return name, d, sp.factor(P)

K4 = [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)]
K5 = [(a, b) for a in range(5) for b in range(a + 1, 5)]
K6 = [(a, b) for a in range(6) for b in range(a + 1, 6)]
K33 = [(a, 3 + b) for a in range(3) for b in range(3)]
K34 = [(a, 3 + b) for a in range(3) for b in range(4)]
K44 = [(a, 4 + b) for a in range(4) for b in range(4)]
Petersen = [(0, 1), (1, 2), (2, 3), (3, 4), (4, 0), (5, 7), (7, 9), (9, 6), (6, 8), (8, 5),
            (0, 5), (1, 6), (2, 7), (3, 8), (4, 9)]
# wheel W5 = hub 5 + cycle C5
W5 = [(i, (i + 1) % 5) for i in range(5)] + [(i, 5) for i in range(5)]
W6 = [(i, (i + 1) % 6) for i in range(6)] + [(i, 6) for i in range(6)]
Q3 = []
for x in range(8):
    for b in range(3):
        y = x ^ (1 << b)
        if x < y:
            Q3.append((x, y))

if __name__ == '__main__':
    good, bad = check_identity(300, 2012)
    print('vertex-elim identity:', good, '/', good + len(bad))
    for rec in bad[:3]:
        print('BAD', rec[0], rec[1], rec[2], rec[3], rec[4], rec[5], rec[6])
    print()
    cases = [
        ('K4', 4, K4, 0, 1, 2),
        ('K5', 5, K5, 0, 1, 2),
        ('K33', 6, K33, 0, 3, 1),
        ('K34', 7, K34, 0, 3, 1),
        ('K44', 8, K44, 0, 4, 1),
        ('Petersen', 10, Petersen, 0, 1, 2),
        ('W5', 6, W5, 0, 1, 2),
        ('W6', 7, W6, 0, 1, 2),
        ('Q3', 8, Q3, 0, 1, 3),
        ('K6', 6, K6, 0, 1, 2),
    ]
    for name, n, E, u, v, w in cases:
        nm, d, fac = show_factors(name, E, n, u, v, w)
        print(nm, d)
        print('   factor:', fac)
