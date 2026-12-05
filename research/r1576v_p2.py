# -*- coding: utf-8 -*-
"""R1576 verify P2 (independent): R1576-A typed graded double-partition identity.

Definitions (k terminals T = (0,...,k-1)):
  tau(A)   = terminal partition of the component partition of (V,A), restricted to T
  V(a,b)   = sum_{A subset E} [tau(A)=a][tau(Abar)=b] x^{cA} y^{cB}
  g_rho(pi;x) = sum_{tau >= pi} mu_V(pi,tau) x^{|tau|} [tau|_T >= rho]
  W(rho,sig)  = sum_{pi,pi'} g_rho(pi;x) g_sig(pi';y) 2^{|E(pi) cap E(pi')|} [E subset E(pi) cup E(pi')]
Claim: V(a,b) = sum_{rho>=a, sig>=b} mu_k(a,rho) mu_k(b,sig) W(rho,sig).

Three-stage check: (i) pointwise x^{cA} Phi_rho(A) = sum_{pi superset A} g_rho(pi;x)
                     (ii) W(rho,sig) = sum_A x^{cA} y^{cB} Phi_rho(A) Phi_sig(Abar)
                    (iii) V identity.

Self-written: RGS partitions, DSU, partition-lattice Mobius, restricted-growth restriction.
No import from research/r*.py.
"""
import json, random
import sympy as sp

X, Y = sp.symbols('x y')
SEED = 20261023
OUT_PATH = 'research/r1576v_p2.json'


# ---------------------------------------------------------------- partitions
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


def nblocks(pi):
    return len(set(pi))


def finer_or_equal(a, b):
    """a <= b in the partition lattice (a refines b)."""
    n = len(a)
    for i in range(n):
        for j in range(n):
            if a[i] == a[j] and b[i] != b[j]:
                return False
    return True


def mobius(pi, tau):
    """mu(pi,tau) of the partition lattice on len(pi) elements; 0 unless pi <= tau."""
    n = len(pi)
    for i in range(n):
        for j in range(n):
            if pi[i] == pi[j] and tau[i] != tau[j]:
                return 0
    blocks = {}
    for i, b in enumerate(tau):
        blocks.setdefault(b, []).append(i)
    fact = [1] * (n + 2)
    for i in range(1, n + 2):
        fact[i] = fact[i - 1] * i
    val = 1
    for b, vs in blocks.items():
        m = len({pi[v] for v in vs})
        val *= ((-1) ** (m - 1)) * fact[m - 1]
    return val


def canon(t):
    mp = {}
    out = []
    for a in t:
        if a not in mp:
            mp[a] = len(mp)
        out.append(mp[a])
    return tuple(out)


def restrict(pi, terms):
    return canon(tuple(pi[q] for q in terms))


# ---------------------------------------------------------------- DSU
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


def edge_bitmask_of_partition(pi, edges):
    s = 0
    for k, (u, v) in enumerate(edges):
        if pi[u] == pi[v]:
            s |= 1 << k
    return s


def falling_poly(j, var):
    r = sp.Integer(1)
    for i in range(j):
        r *= (var - i)
    return sp.expand(r)


# ---------------------------------------------------------------- polynomial dicts
def pdict_to_sympy(d):
    e = sp.Integer(0)
    for (dx, dy), c in d.items():
        e += c * X ** dx * Y ** dy
    return sp.expand(e)


def lin_to_sympy(d, var):
    e = sp.Integer(0)
    for dx, c in d.items():
        e += c * var ** dx
    return sp.expand(e)


def add_into(d, key, val):
    d[key] = d.get(key, 0) + val


# ---------------------------------------------------------------- stage machinery
def prepare_graph(n, edges, terms):
    """Static data for a graph: partitions of V, restrictions, feasibility/overlap."""
    P = partitions(n)
    np_ = len(P)
    blk = [nblocks(pi) for pi in P]
    epi = [edge_bitmask_of_partition(pi, edges) for pi in P]
    m = len(edges)
    full = (1 << m) - 1
    rest = [restrict(pi, terms) for pi in P]
    k = len(terms)
    Pk = partitions(k)
    idx = {p: i for i, p in enumerate(Pk)}
    rest_idx = [idx[r] for r in rest]
    feas = [[0] * np_ for _ in range(np_)]
    for i in range(np_):
        for j in range(np_):
            if full & ~(epi[i] | epi[j]):
                feas[i][j] = 0
            else:
                feas[i][j] = 2 ** bin(epi[i] & epi[j]).count('1')
    return dict(P=P, np=np_, blk=blk, epi=epi, rest=rest, rest_idx=rest_idx,
                Pk=Pk, k=k, feas=feas, full=full, m=m)


def build_g(n, edges, terms, G, var):
    """g_rho(pi; var) as univariate coefficient dicts, for all rho in Pi_k and pi in Pi(V)."""
    P, np_, Pk = G['P'], G['np'], G['Pk']
    out = []
    for rho in Pk:
        row = []
        for pi in P:
            ac = {}
            for tau in P:
                mu = mobius(pi, tau)
                if mu == 0:
                    continue
                if not finer_or_equal(rho, restrict(tau, terms)):
                    continue
                add_into(ac, nblocks(tau), mu)
            row.append({d: c for d, c in ac.items() if c})
        out.append(row)
    return out


def check_symbolic(name, n, edges, terms):
    G = prepare_graph(n, edges, terms)
    P, np_, Pk, k = G['P'], G['np'], G['Pk'], G['k']
    rest_idx, feas, full, m = G['rest_idx'], G['feas'], G['full'], G['m']
    # two independent copies: gx in x, gy in y
    gx = build_g(n, edges, terms, G, X)
    gy = build_g(n, edges, terms, G, Y)
    npk = len(Pk)
    ok = {}
    # sanity: bottom decoration rho = discrete partition gives (x)_{|pi|}
    bot = len(Pk) - 1  # RGS (0,1,...,k-1) is last
    fall = [falling_poly(j, X) for j in range(n + 1)]
    gbot_ok = 0
    for pi in range(np_):
        pd = sp.Poly(fall[G['blk'][pi]], X)
        wantd = {mo[0]: int(c) for mo, c in pd.terms()}
        if gx[bot][pi] == wantd:
            gbot_ok += 1
    ok['g_bottom_equals_falling'] = '%d/%d' % (gbot_ok, np_)
    # stage (i) pointwise, for x and y separately
    pwx = 0
    pwy = 0
    tot_pw = len(Pk) * (1 << m)
    for ri, rho in enumerate(Pk):
        for mask in range(1 << m):
            labs, cA = comp_labels(n, edges, mask)
            r = restrict(labs, terms)
            phi = 1 if finer_or_equal(rho, r) else 0
            lhs = {cA: 1} if phi else {}
            rhs = {}
            for pi in range(np_):
                if mask & ~G['epi'][pi]:
                    continue
                for d, c in gx[ri][pi].items():
                    add_into(rhs, d, c)
            rhs = {d: c for d, c in rhs.items() if c}
            if lhs == rhs:
                pwx += 1
            # y copy of the same statement
            rhs_y = {}
            for pi in range(np_):
                if mask & ~G['epi'][pi]:
                    continue
                for d, c in gy[ri][pi].items():
                    add_into(rhs_y, d, c)
            rhs_y = {d: c for d, c in rhs_y.items() if c}
            if lhs == rhs_y:
                pwy += 1
    ok['pointwise_x'] = '%d/%d' % (pwx, tot_pw)
    ok['pointwise_y'] = '%d/%d' % (pwy, tot_pw)
    # W(rho,sig) two ways
    W_form = [[{} for _ in range(npk)] for _ in range(npk)]
    for ri in range(npk):
        for si in range(npk):
            acc = {}
            for pi in range(np_):
                g1 = gx[ri][pi]
                if not g1:
                    continue
                for pj in range(np_):
                    if not feas[pi][pj]:
                        continue
                    g2 = gy[si][pj]
                    if not g2:
                        continue
                    ov = feas[pi][pj]
                    for dx, cx in g1.items():
                        for dy, cy in g2.items():
                            add_into(acc, (dx, dy), cx * cy * ov)
            W_form[ri][si] = {key: c for key, c in acc.items() if c}
    W_dir = [[{} for _ in range(npk)] for _ in range(npk)]
    for mask in range(1 << m):
        labsA, cA = comp_labels(n, edges, mask)
        labsB, cB = comp_labels(n, edges, full ^ mask)
        rA = restrict(labsA, terms)
        rB = restrict(labsB, terms)
        for ri, rho in enumerate(Pk):
            if not finer_or_equal(rho, rA):
                continue
            for si, sig in enumerate(Pk):
                if not finer_or_equal(sig, rB):
                    continue
                add_into(W_dir[ri][si], (cA, cB), 1)
    w_ok = 0
    for ri in range(npk):
        for si in range(npk):
            if W_form[ri][si] == W_dir[ri][si]:
                w_ok += 1
    ok['W_entries'] = '%d/%d' % (w_ok, npk * npk)
    # stage (iii): V identity
    muK = [[mobius(a, b) for b in Pk] for a in Pk]
    V_form = [[{} for _ in range(npk)] for _ in range(npk)]
    for ai, a in enumerate(Pk):
        for bi, b in enumerate(Pk):
            acc = {}
            for ri, rho in enumerate(Pk):
                if not finer_or_equal(a, rho):
                    continue
                ma = muK[ai][ri]
                if ma == 0:
                    continue
                for si, sig in enumerate(Pk):
                    if not finer_or_equal(b, sig):
                        continue
                    mb = muK[bi][si]
                    if mb == 0:
                        continue
                    for key, c in W_form[ri][si].items():
                        add_into(acc, key, ma * mb * c)
            V_form[ai][bi] = {key: c for key, c in acc.items() if c}
    V_dir = [[{} for _ in range(npk)] for _ in range(npk)]
    for mask in range(1 << m):
        labsA, cA = comp_labels(n, edges, mask)
        labsB, cB = comp_labels(n, edges, full ^ mask)
        ta = restrict(labsA, terms)
        tb = restrict(labsB, terms)
        Pk_idx = {p: i for i, p in enumerate(Pk)}
        ia, ib = Pk_idx[ta], Pk_idx[tb]
        add_into(V_dir[ia][ib], (cA, cB), 1)
    v_ok = 0
    for ai in range(npk):
        for bi in range(npk):
            if V_form[ai][bi] == V_dir[ai][bi]:
                v_ok += 1
    ok['V_pairs'] = '%d/%d' % (v_ok, npk * npk)
    # keep compact evidence: V matrices as sympy strings
    names = ['I', 'T1', 'T2', 'P', 'S'] if k == 3 else [str(p) for p in Pk]
    Vdir_s = {}
    Vform_s = {}
    for ai in range(npk):
        for bi in range(npk):
            key = '%s/%s' % (names[ai], names[bi])
            Vdir_s[key] = sp.sstr(pdict_to_sympy(V_dir[ai][bi]))
            Vform_s[key] = sp.sstr(pdict_to_sympy(V_form[ai][bi]))
    def _full(s):
        a, b = s.split('/')
        return a == b
    all_ok = (_full(ok['pointwise_x']) and _full(ok['pointwise_y'])
              and w_ok == npk * npk and v_ok == npk * npk)
    return {'name': name, 'n': n, 'm': m, 'terminals': list(terms),
            'edges': [list(e) for e in edges],
            'g_bottom_equals_falling': ok['g_bottom_equals_falling'],
            'pointwise_x': ok['pointwise_x'], 'pointwise_y': ok['pointwise_y'],
            'W_entries': ok['W_entries'], 'V_pairs': ok['V_pairs'],
            'all_pass': bool(all_ok),
            'V_direct': Vdir_s, 'V_formula': Vform_s}


def check_numeric_k4(name, n, edges, terms, xv, yv):
    G = prepare_graph(n, edges, terms)
    P, np_, Pk, k = G['P'], G['np'], G['Pk'], G['k']
    npk = len(Pk)
    feas, full, m = G['feas'], G['full'], G['m']
    Mu = [[mobius(a, b) for b in P] for a in P]
    cond = [[1 if finer_or_equal(rho, restrict(tau, terms)) else 0 for tau in P] for rho in Pk]
    # Gx[pi][rho], Gy
    Gx = [[0] * npk for _ in range(np_)]
    Gy = [[0] * npk for _ in range(np_)]
    for pi in range(np_):
        row = Mu[pi]
        for ri in range(npk):
            s = 0
            for tau in range(np_):
                mu = row[tau]
                if mu and cond[ri][tau]:
                    s += mu * (xv ** G['blk'][tau])
            Gx[pi][ri] = s
            s = 0
            for tau in range(np_):
                mu = row[tau]
                if mu and cond[ri][tau]:
                    s += mu * (yv ** G['blk'][tau])
            Gy[pi][ri] = s
    # stage (i) numeric
    pw = 0
    tot_pw = npk * (1 << m)
    for ri in range(npk):
        for mask in range(1 << m):
            labs, cA = comp_labels(n, edges, mask)
            r = restrict(labs, terms)
            phi = 1 if finer_or_equal(Pk[ri], r) else 0
            lhs = (xv ** cA) if phi else 0
            rhs = 0
            for pi in range(np_):
                if mask & ~G['epi'][pi]:
                    continue
                rhs += Gx[pi][ri]
            if lhs == rhs:
                pw += 1
    # stage (ii): W numeric
    A = [[0] * npk for _ in range(np_)]  # A = M_feas @ Gy
    for pi in range(np_):
        rowf = feas[pi]
        for pj in range(np_):
            ov = rowf[pj]
            if not ov:
                continue
            gyj = Gy[pj]
            for si in range(npk):
                A[pi][si] += ov * gyj[si]
    W = [[0] * npk for _ in range(npk)]
    for ri in range(npk):
        for si in range(npk):
            s = 0
            for pi in range(np_):
                s += Gx[pi][ri] * A[pi][si]
            W[ri][si] = s
    W_dir = [[0] * npk for _ in range(npk)]
    for mask in range(1 << m):
        labsA, cA = comp_labels(n, edges, mask)
        labsB, cB = comp_labels(n, edges, full ^ mask)
        rA = restrict(labsA, terms)
        rB = restrict(labsB, terms)
        wA = (xv ** cA) * (yv ** cB)
        for ri in range(npk):
            if not finer_or_equal(Pk[ri], rA):
                continue
            for si in range(npk):
                if finer_or_equal(Pk[si], rB):
                    W_dir[ri][si] += wA
    w_ok = sum(1 for ri in range(npk) for si in range(npk) if W[ri][si] == W_dir[ri][si])
    # stage (iii): V
    muK = [[mobius(a, b) for b in Pk] for a in Pk]
    V_form = [[0] * npk for _ in range(npk)]
    for ai in range(npk):
        for bi in range(npk):
            s = 0
            for ri in range(npk):
                if not finer_or_equal(Pk[ai], Pk[ri]):
                    continue
                ma = muK[ai][ri]
                if not ma:
                    continue
                for si in range(npk):
                    if not finer_or_equal(Pk[bi], Pk[si]):
                        continue
                    mb = muK[bi][si]
                    if not mb:
                        continue
                    s += ma * mb * W[ri][si]
            V_form[ai][bi] = s
    Pk_idx = {p: i for i, p in enumerate(Pk)}
    V_dir = [[0] * npk for _ in range(npk)]
    for mask in range(1 << m):
        labsA, cA = comp_labels(n, edges, mask)
        labsB, cB = comp_labels(n, edges, full ^ mask)
        ia = Pk_idx[restrict(labsA, terms)]
        ib = Pk_idx[restrict(labsB, terms)]
        V_dir[ia][ib] += (xv ** cA) * (yv ** cB)
    v_ok = sum(1 for ai in range(npk) for bi in range(npk) if V_form[ai][bi] == V_dir[ai][bi])
    return {'name': name, 'n': n, 'm': m, 'terminals': list(terms),
            'edges': [list(e) for e in edges], 'x': xv, 'y': yv,
            'pointwise_numeric': '%d/%d' % (pw, tot_pw),
            'W_entries_numeric': '%d/%d' % (w_ok, npk * npk),
            'V_pairs_numeric': '%d/%d' % (v_ok, npk * npk),
            'all_pass': bool(pw == tot_pw and w_ok == npk * npk and v_ok == npk * npk)}


def main():
    rng = random.Random(SEED)
    # ---------- k=3 symbolic, 2 graphs, n=5 ----------
    pairs5 = [(i, j) for i in range(5) for j in range(i + 1, 5)]
    g1 = [(0, 4), (2, 4), (0, 3), (2, 3), (1, 2), (3, 4)]
    g2 = [(0, 1), (0, 2), (0, 3), (0, 4), (1, 2), (3, 4)]
    sym_res = [check_symbolic('k3_G1', 5, g1, (0, 1, 2)),
               check_symbolic('k3_G2', 5, g2, (0, 1, 2))]
    for r in sym_res:
        print('%-8s n=%d m=%d  g_bottom=%s pointwise_x=%s pointwise_y=%s W=%s V=%s all=%s'
              % (r['name'], r['n'], r['m'], r['g_bottom_equals_falling'],
                 r['pointwise_x'], r['pointwise_y'], r['W_entries'], r['V_pairs'], r['all_pass']))
    # ---------- k=4 numeric, 3 graphs, 3 (x,y) ----------
    pairs6 = [(i, j) for i in range(6) for j in range(i + 1, 6)]
    num_res = []
    for t in range(3):
        E = rng.sample(pairs6, 8)
        for (xv, yv) in [(3, 2), (1, 1), (2, 5)]:
            r = check_numeric_k4('k4_g%d' % t, 6, E, (0, 1, 2, 3), xv, yv)
            num_res.append(r)
            print('%-8s n=%d m=%d (x,y)=(%d,%d) pointwise=%s W=%s V=%s all=%s'
                  % (r['name'], r['n'], r['m'], xv, yv, r['pointwise_numeric'],
                     r['W_entries_numeric'], r['V_pairs_numeric'], r['all_pass']))
    out = {'seed': SEED, 'identity': 'R1576-A graded typed double-partition',
           'k3_symbolic': sym_res, 'k4_numeric': num_res,
           'n_failing': sum(1 for r in sym_res if not r['all_pass']) +
                        sum(1 for r in num_res if not r['all_pass'])}
    with open(OUT_PATH, 'w', encoding='utf-8') as f:
        json.dump(out, f, ensure_ascii=False, indent=1)
    print('K3 failing', sum(1 for r in sym_res if not r['all_pass']),
          'K4 failing', sum(1 for r in num_res if not r['all_pass']), '->', OUT_PATH)


if __name__ == '__main__':
    main()
