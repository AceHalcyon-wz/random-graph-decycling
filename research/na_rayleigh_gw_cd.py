"""
R1212 continuation: sections [C] random multigraphs nv=6..8 and [D] abstract
matroids, at GENERAL positive weights, VALUE level.

Fix vs na_rayleigh_general_weights.py: evaluate Delta from its monomial dict with
numpy (no sp.lambdify -> no RecursionError on large polynomials).
"""
import itertools, random, json, sys, time
import numpy as np
import sympy as sp
from scipy.optimize import minimize

sys.setrecursionlimit(100000)


# ------------------------------------------------------------------ primitives
def forests_on(nv, edges, idxs):
    out = []
    for k in range(len(idxs) + 1):
        for S in itertools.combinations(idxs, k):
            p = list(range(nv))
            def f(x):
                while p[x] != x:
                    p[x] = p[p[x]]; x = p[x]
                return x
            ok = True
            for i in S:
                a, b = edges[i]; ra, rb = f(a), f(b)
                if ra == rb:
                    ok = False; break
                p[ra] = rb
            if ok:
                out.append(frozenset(S))
    return out


def delta_dict(nv, edges, ie, iff):
    """exact Delta_ef as {exponent-tuple over remaining edges: integer coeff}."""
    rest = [i for i in range(len(edges)) if i not in (ie, iff)]
    pos = {j: k for k, j in enumerate(rest)}
    sym = sp.symbols('x0:%d' % len(rest))
    allidx = list(range(len(edges)))
    Z = {(0, 0): sp.Integer(0), (0, 1): sp.Integer(0),
         (1, 0): sp.Integer(0), (1, 1): sp.Integer(0)}
    for F in forests_on(nv, edges, allidx):
        se = 1 if ie in F else 0
        sf = 1 if iff in F else 0
        t = sp.Integer(1)
        for j in F:
            if j in pos:
                t *= sym[pos[j]]
        Z[(se, sf)] += t
    D = sp.expand(Z[(1, 0)] * Z[(0, 1)] - Z[(0, 0)] * Z[(1, 1)])
    if D == 0:
        return None, rest
    return sp.Poly(D, *sym).as_dict(), rest


def delta_dict_matroid(indep, m, ie, iff):
    rest = [i for i in range(m) if i not in (ie, iff)]
    pos = {j: k for k, j in enumerate(rest)}
    sym = sp.symbols('x0:%d' % len(rest))
    Z = {(0, 0): sp.Integer(0), (0, 1): sp.Integer(0),
         (1, 0): sp.Integer(0), (1, 1): sp.Integer(0)}
    for I in indep:
        se = 1 if ie in I else 0
        sf = 1 if iff in I else 0
        t = sp.Integer(1)
        for j in I:
            if j in pos:
                t *= sym[pos[j]]
        Z[(se, sf)] += t
    D = sp.expand(Z[(1, 0)] * Z[(0, 1)] - Z[(0, 0)] * Z[(1, 1)])
    if D == 0:
        return None, rest
    return sp.Poly(D, *sym).as_dict(), rest


# ------------------------------------------------------------------ fast evaluator
def make_eval(dd, n):
    mons = np.array([k for k in dd.keys()], dtype=np.int64).reshape(len(dd), n)
    coefs = np.array([float(v) for v in dd.values()], dtype=np.float64)
    neg = sum(1 for v in dd.values() if v < 0)
    def ev(th):
        thc = np.clip(th, -25.0, 25.0)
        expo = mons @ thc
        if expo.max() > 600.0:      # overflow guard: Delta -> +inf there
            return 1e300
        pw = np.exp(expo)
        v = float(coefs @ pw)
        return v if np.isfinite(v) else 1e300
    return ev, neg


def hunt(ev, n, ntry=90, seed=0, scale=5.0):
    rng = np.random.default_rng(seed)
    best = (ev(np.zeros(n)), np.zeros(n))
    for k in range(ntry):
        th0 = np.zeros(n) if k == 0 else rng.normal(0.0, scale, n)
        r = minimize(ev, th0, method='Nelder-Mead',
                     options={'maxiter': 4000, 'xatol': 1e-11, 'fatol': 1e-16})
        if np.isfinite(r.fun) and r.fun < best[0]:
            best = (float(r.fun), r.x)
        if best[0] < -1e-8:
            break
    # coarse log grid as an independent sweep
    g = np.array([-8.0, -4.0, -2.0, -1.0, 0.0, 1.0, 2.0, 4.0, 8.0])
    if n <= 4:
        for pt in itertools.product(g, repeat=n):
            v = ev(np.array(pt))
            if v < best[0]:
                best = (v, np.array(pt))
    return best[0], np.exp(np.clip(best[1], -25, 25))


def decide(dd, n, seed, ntry):
    ev, neg = make_eval(dd, n)
    if neg == 0:
        return 'PROVED-BY-COEFFS', 0.0, 0
    mv, mw = hunt(ev, n, ntry=ntry, seed=seed)
    if mv < -1e-8:
        return 'VALUE-COUNTEREXAMPLE', mv, neg
    return 'numeric-ok', mv, neg


# ------------------------------------------------------------------ matroids
def uniform_indep(nn, r):
    return [frozenset(c) for k in range(r + 1) for c in itertools.combinations(range(nn), k)]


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


def main():
    out = {}
    print("=" * 74, flush=True)
    print("R1212 [C]/[D]  general weights, VALUE level (monomial-dict evaluator)", flush=True)
    print("=" * 74, flush=True)

    # ---------------- [C] random multigraphs ----------------
    rng = random.Random(20260920)
    tot = coef = num = viol = 0
    worst = 0.0; wex = None; t0 = time.time()
    for trial in range(80):
        nv = rng.choice([6, 7, 8])
        m = rng.randint(nv, nv + 6)
        edges = []
        for _ in range(m):
            a, b = rng.sample(range(nv), 2)
            edges.append((min(a, b), max(a, b)))
        pairs = list(itertools.combinations(range(m), 2))
        for ie, iff in (pairs if len(pairs) <= 5 else rng.sample(pairs, 5)):
            dd, rest = delta_dict(nv, edges, ie, iff)
            if dd is None:
                continue
            tot += 1
            v, mv, neg = decide(dd, len(rest), trial * 31 + ie + iff, ntry=70)
            if v == 'PROVED-BY-COEFFS':
                coef += 1
            else:
                num += 1
                if mv < worst:
                    worst = mv; wex = (nv, tuple(edges), ie, iff)
                if v == 'VALUE-COUNTEREXAMPLE':
                    viol += 1
                    print("  !! VIOLATION nv=%d edges=%s pair=(%d,%d) min=%.4e"
                          % (nv, edges, ie, iff, mv), flush=True)
        if trial % 20 == 19:
            print("   .. %d trials: pairs=%d coefproved=%d numeric=%d viol=%d worst=%.3e (%.0fs)"
                  % (trial + 1, tot, coef, num, viol, worst, time.time() - t0), flush=True)
    print("\n[C] random multigraphs nv=6..8 : pairs=%d  coef-proved=%d  numeric=%d  "
          "VALUE-COUNTEREXAMPLES=%d  worst=%.6e" % (tot, coef, num, viol, worst), flush=True)
    out['C_random'] = {'pairs': tot, 'coef_proved': coef, 'numeric': num,
                       'violations': viol, 'worst': worst, 'worst_case': str(wex)}

    # ---------------- [D] matroids ----------------
    print("\n[D] abstract matroids at GENERAL weights (scope: graphic vs general)", flush=True)
    for name, indep, m in [('U_2,4', uniform_indep(4, 2), 4),
                           ('U_3,6', uniform_indep(6, 3), 6),
                           ('U_4,7', uniform_indep(7, 4), 7),
                           ('U_5,8', uniform_indep(8, 5), 8),
                           ('Fano', fano_indep(), 7)]:
        t = c = nu = vi = 0; wo = 0.0; wex = None
        for ie, iff in itertools.combinations(range(m), 2):
            dd, rest = delta_dict_matroid(indep, m, ie, iff)
            if dd is None:
                continue
            t += 1
            v, mv, neg = decide(dd, len(rest), hash(name) % 997 + ie * 13 + iff, ntry=90)
            if v == 'PROVED-BY-COEFFS':
                c += 1
            else:
                nu += 1
                if mv < wo:
                    wo = mv; wex = (ie, iff)
                if v == 'VALUE-COUNTEREXAMPLE':
                    vi += 1
                    print("    !! %s pair (%d,%d) min=%.4e" % (name, ie, iff, mv), flush=True)
        print("    %-7s pairs=%3d coef-proved=%3d numeric=%3d VIOL=%d worst=%.4e %s"
              % (name, t, c, nu, vi, wo, wex or ''), flush=True)
        out['D_' + name] = {'pairs': t, 'coef': c, 'numeric': nu, 'viol': vi, 'worst': wo}

    with open('research/r1212_cd.json', 'w') as fh:
        json.dump(out, fh, indent=1, default=str)
    print("\nwrote research/r1212_cd.json", flush=True)


if __name__ == '__main__':
    main()
