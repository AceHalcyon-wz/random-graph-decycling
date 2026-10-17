"""
R1212: VALUE-level Rayleigh for the FOREST (independent-set) polynomial at
GENERAL positive weights.

Hand derivation verified here:
    Z = Z00 + w_e*Z10 + w_f*Z01 + w_e*w_f*Z11
    Delta_ef := (d_e Z)(d_f Z) - Z*(d_e d_f Z) = Z10*Z01 - Z00*Z11
    Rayleigh  <=>  Delta_ef(w) >= 0 for all w > 0
    <=>  odds_f(G/e) <= odds_f(G\e)

TWO-STAGE DECISION (cheap and rigorous):
  stage 1  exact multivariate Delta; if ALL coefficients >= 0  -> PROVED >= 0
           (no numerics needed).
  stage 2  otherwise, numeric global hunt over w = exp(theta) for a NEGATIVE
           value.  A negative value is a genuine counterexample.

Discipline D-103: R1211-E's "general weights fail at K4" was a COEFFICIENT-level
reading; Rayleigh is a VALUE statement.  This file separates the two.
"""
import itertools, random, json, time
import numpy as np
import sympy as sp
import networkx as nx
from scipy.optimize import minimize


# ---------------------------------------------------------------- primitives
def is_forest(nv, edges, A):
    par = list(range(nv))
    def find(x):
        while par[x] != x:
            par[x] = par[par[x]]; x = par[x]
        return x
    for i in A:
        a, b = edges[i]
        ra, rb = find(a), find(b)
        if ra == rb:
            return False
        par[ra] = rb
    return True


def quad_graph(nv, edges, ie, iff):
    """exact (Z00, Z01, Z10, Z11) as sympy polys in the edge weights."""
    m = len(edges)
    w = sp.symbols('w0:%d' % m)
    Z = {(0, 0): sp.Integer(0), (0, 1): sp.Integer(0),
         (1, 0): sp.Integer(0), (1, 1): sp.Integer(0)}
    for A in range(1 << m):
        idx = [i for i in range(m) if (A >> i) & 1]
        if not is_forest(nv, edges, idx):
            continue
        se = 1 if ie in idx else 0
        sf = 1 if iff in idx else 0
        t = sp.Integer(1)
        for i in idx:
            t *= w[i]
        Z[(se, sf)] += t
    return w, Z


def quad_matroid(indep, m, ie, iff):
    w = sp.symbols('w0:%d' % m)
    Z = {(0, 0): sp.Integer(0), (0, 1): sp.Integer(0),
         (1, 0): sp.Integer(0), (1, 1): sp.Integer(0)}
    for I in indep:
        se = 1 if ie in I else 0
        sf = 1 if iff in I else 0
        t = sp.Integer(1)
        for i in I:
            t *= w[i]
        Z[(se, sf)] += t
    return w, Z


def delta_poly(w, Z):
    return sp.Poly(sp.expand(Z[(1, 0)] * Z[(0, 1)] - Z[(0, 0)] * Z[(1, 1)]), w)


def coeffs(D):
    return list(D.as_dict().values())


# ---------------------------------------------------------------- numeric hunt
def hunt(D, w, ntry=200, seed=0, scale=5.0):
    m = len(w)
    fn = sp.lambdify(w, D.as_expr(), 'numpy')

    def val(th):
        ww = np.exp(np.clip(th, -25, 25))
        try:
            v = float(fn(*ww))
        except Exception:
            return 1e18
        if not np.isfinite(v):
            return 1e18
        return v

    rng = np.random.default_rng(seed)
    best = (val(np.zeros(m)), np.zeros(m))
    for k in range(ntry):
        th0 = np.zeros(m) if k == 0 else rng.normal(0.0, scale, m)
        r = minimize(val, th0, method='Nelder-Mead',
                     options={'maxiter': 3000, 'xatol': 1e-10, 'fatol': 1e-16})
        if r.fun < best[0]:
            best = (float(r.fun), r.x)
        if best[0] < -1e-8:
            break
    return best[0], np.exp(np.clip(best[1], -25, 25))


# ---------------------------------------------------------------- graphs
def unlabeled_connected(nv):
    E = list(itertools.combinations(range(nv), 2))
    reps = []
    gxs = []
    for mask in range(1 << len(E)):
        edges = [E[i] for i in range(len(E)) if (mask >> i) & 1]
        if len(edges) < nv - 1:
            continue
        G = nx.Graph()
        G.add_nodes_from(range(nv))
        G.add_edges_from(edges)
        if not nx.is_connected(G):
            continue
        ok = False
        for H in gxs:
            if nx.is_isomorphic(G, H):
                ok = True
                break
        if not ok:
            gxs.append(G)
            reps.append(edges)
    return reps


def rand_multigraph(nv, m, rng):
    edges = []
    for _ in range(m):
        a, b = rng.sample(range(nv), 2)
        edges.append((min(a, b), max(a, b)))
    return edges


# ---------------------------------------------------------------- matroids
def uniform_indep(n, r):
    return [frozenset(c) for k in range(r + 1)
            for c in itertools.combinations(range(n), k)]


def fano_indep():
    lines = [(0,1,2),(0,3,4),(0,5,6),(1,3,5),(1,4,6),(2,3,6),(2,4,5)]
    E = list(range(7))
    bad = [frozenset(L) for L in lines] + [frozenset(E) - frozenset(L) for L in lines]
    out = []
    for k in range(4):
        for c in itertools.combinations(E, k):
            fs = frozenset(c)
            if any(b <= fs for b in bad):
                continue
            out.append(fs)
    return out


# ---------------------------------------------------------------- driver
def decide(name, D, w, stats, ntry=200, seed=0):
    """stage 1 coefficients; stage 2 numeric only if needed."""
    if D.is_zero:
        stats['identically_zero'] += 1
        return 'ZERO', 0.0, None
    cs = coeffs(D)
    nneg = sum(1 for v in cs if v < 0)
    stats['tested'] += 1
    if nneg == 0:
        stats['coef_proved'] += 1
        return 'PROVED-BY-COEFFS', 0.0, None
    stats['needs_numeric'] += 1
    stats['max_neg_coeffs'] = max(stats['max_neg_coeffs'], nneg)
    t0 = time.time()
    mv, mw = hunt(D, w, ntry=ntry, seed=seed, scale=5.0)
    stats['numeric_seconds'] += time.time() - t0
    if mv < -1e-8:
        stats['value_violations'] += 1
        stats['worst_value'] = min(stats['worst_value'], mv)
        return 'VALUE-COUNTEREXAMPLE', mv, mw
    stats['worst_value'] = min(stats['worst_value'], mv)
    return 'numeric-no-violation(min=%.3e)' % mv, mv, mw


def fresh():
    return {'tested': 0, 'coef_proved': 0, 'needs_numeric': 0,
            'value_violations': 0, 'identically_zero': 0,
            'max_neg_coeffs': 0, 'worst_value': 0.0, 'numeric_seconds': 0.0}


def main():
    out = {}
    print("=" * 76)
    print("R1212  Delta_ef = Z10*Z01 - Z00*Z11  for the FOREST polynomial")
    print("       stage1 = coefficient-wise proof;  stage2 = numeric value hunt")
    print("=" * 76)

    # ---- (A) K4 opposite pair, exact display ------------------------------
    K4 = [(0,1),(0,2),(0,3),(1,2),(1,3),(2,3)]
    print("\n[A] K4  (edges 01,02,03,12,13,23)")
    for (ie, iff, tag) in [(0, 3, 'opposite 01/23'), (0, 1, 'adjacent 01/02')]:
        w, Z = quad_graph(4, K4, ie, iff)
        D = delta_poly(w, Z)
        st = fresh()
        verdict, mv, mw = decide(tag, D, w, st, ntry=260, seed=7)
        print("    %-18s #terms=%-4d negcoeffs=%-3d -> %s"
              % (tag, len(D.as_dict()), st['max_neg_coeffs'], verdict))
        out.setdefault('K4', {})[tag] = {'terms': len(D.as_dict()),
                                         'negcoeffs': st['max_neg_coeffs'],
                                         'verdict': verdict, 'min_value': mv}
        if mw is not None and mv < -1e-8:
            print("        at w =", np.array2string(mw, precision=5))

    # ---- (B) all connected unlabeled simple graphs nv = 3..5 -------------
    for nv in (3, 4, 5):
        G = unlabeled_connected(nv)
        st = fresh()
        ex = []
        for gi, edges in enumerate(G):
            m = len(edges)
            if m < 2:
                continue
            for ie, iff in itertools.combinations(range(m), 2):
                w, Z = quad_graph(nv, edges, ie, iff)
                D = delta_poly(w, Z)
                v, mv, mw = decide('', D, w, st, ntry=120, seed=gi * 97 + ie * 7 + iff)
                if v == 'VALUE-COUNTEREXAMPLE':
                    ex.append((edges, ie, iff, mv))
        print("\n[B] nv=%d : %d unlabeled connected graphs" % (nv, len(G)))
        print("    Delta nonzero pairs tested = %d" % st['tested'])
        print("    proved by coefficient sign = %d" % st['coef_proved'])
        print("    needed numeric hunt        = %d   (max #neg coeffs = %d)"
              % (st['needs_numeric'], st['max_neg_coeffs']))
        print("    VALUE counterexamples      = %d" % st['value_violations'])
        print("    worst Delta value seen     = %.6e   (%.1fs numeric)"
              % (st['worst_value'], st['numeric_seconds']))
        for e in ex[:5]:
            print("      !!", e)
        out['nv%d' % nv] = st

    # ---- (C) random multigraphs nv=6,7,8 ---------------------------------
    rng = random.Random(20260920)
    st = fresh(); ex = []
    for trial in range(70):
        nv = rng.choice([6, 7, 8])
        m = rng.randint(nv, nv + 6)
        edges = rand_multigraph(nv, m, rng)
        pairs = list(itertools.combinations(range(len(edges)), 2))
        for ie, iff in (pairs if len(pairs) <= 6 else rng.sample(pairs, 6)):
            w, Z = quad_graph(nv, edges, ie, iff)
            D = delta_poly(w, Z)
            v, mv, mw = decide('', D, w, st, ntry=80, seed=trial * 31 + ie + iff)
            if v == 'VALUE-COUNTEREXAMPLE':
                ex.append((nv, edges, ie, iff, mv))
    print("\n[C] random multigraphs nv=6..8, 70 trials x <=6 pairs")
    print("    tested=%d coef-proved=%d numeric=%d VALUE-COUNTEREXAMPLES=%d"
          % (st['tested'], st['coef_proved'], st['needs_numeric'], st['value_violations']))
    print("    worst Delta value = %.6e" % st['worst_value'])
    for e in ex[:5]:
        print("      !!", e)
    out['random'] = st

    # ---- (D) abstract matroids (non-graphic included) --------------------
    print("\n[D] abstract matroids, general weights")
    for name, indep, m in [('U_2,4', uniform_indep(4, 2), 4),
                           ('U_3,6', uniform_indep(6, 3), 6),
                           ('U_4,7', uniform_indep(7, 4), 7),
                           ('Fano', fano_indep(), 7)]:
        st = fresh(); ex = []
        for ie, iff in itertools.combinations(range(m), 2):
            w, Z = quad_matroid(indep, m, ie, iff)
            D = delta_poly(w, Z)
            v, mv, mw = decide('', D, w, st, ntry=140, seed=ie * 13 + iff)
            if v == 'VALUE-COUNTEREXAMPLE':
                ex.append((ie, iff, mv))
        print("    %-7s tested=%d coef-proved=%d numeric=%d VIOL=%d worst=%.4e"
              % (name, st['tested'], st['coef_proved'], st['needs_numeric'],
                 st['value_violations'], st['worst_value']))
        for e in ex[:4]:
            print("        !!", e)
        out['matroid_' + name] = st

    with open('research/r1212_general_weights.json', 'w') as fh:
        json.dump(out, fh, indent=1, default=str)
    print("\nwrote research/r1212_general_weights.json")


if __name__ == '__main__':
    main()
