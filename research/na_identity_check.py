"""R1190 decisive checks (exact rational arithmetic).

(A) mu_G(u<->v) = (mu_H[B0] + t*mu_H[B1 W]) / (1 + t*mu_H[W]),  G = H + e.
(B) mu_H[B1 W] - mu_H[W]*mu_H[B0]  ==  mu_H[D W] - Cov_mu(X,Y),
    where D = B1 \ B0, X = 1{u<->v}, Y = 1{a<->b}.
Hence  gamma >= alpha  <=>  Cov_mu(X,Y) <= mu_H[D W]  ("compensated" form),
and since mu_H[D W] >= 0:  NA (Cov <= 0)  ==>  gamma >= alpha.
(C) Report the sign of Cov_mu(X,Y) itself (NA probe for the pair (u<->v, a<->b)).
"""
import random
from fractions import Fraction
from na_probe import try_forest, unlabeled_graphs, random_graphs
from na_poly import is_2conn


def stats(n, H, e, uv, t):
    """Exact forest-measure readouts of H at weight t."""
    m = len(H)
    a, b = e
    u, v = uv
    Z = ZB0 = ZB1W = ZW = ZXY = ZX = ZY = ZDW = XW = Fraction(0)
    for mask in range(1 << m):
        es = [H[i] for i in range(m) if (mask >> i) & 1]
        part = try_forest(n, es)
        if part is None:
            continue
        w = t ** len(es)
        Z += w

        def cn(p, q):
            return part[p] == part[q]

        B0 = cn(u, v)
        Y = cn(a, b)
        W = not Y
        B1 = B0 or (cn(u, a) and cn(v, b)) or (cn(u, b) and cn(v, a))
        if B0:
            ZB0 += w
        if B1 and W:
            ZB1W += w
        if W:
            ZW += w
        if B0 and Y:
            ZXY += w
        if B0:
            ZX += w
        if Y:
            ZY += w
        if (B1 and not B0) and W:
            ZDW += w
        if B0 and W:
            XW += w
    X = ZB0 / Z
    Y = ZY / Z
    return dict(Z=Z, B0=X, B1W=ZB1W / Z, W=ZW / Z, X=X, Y=Y,
                XY=ZXY / Z, Cov=ZXY / Z - X * Y,
                CovXW=XW / Z - X * (ZW / Z), DW=ZDW / Z)


def mu_G_conn(n, G, uv, t):
    """Direct mu_G(u<->v) on G = H + e (exact)."""
    m = len(G)
    num = den = Fraction(0)
    for mask in range(1 << m):
        es = [G[i] for i in range(m) if (mask >> i) & 1]
        part = try_forest(n, es)
        if part is None:
            continue
        w = t ** len(es)
        den += w
        if part[uv[0]] == part[uv[1]]:
            num += w
    return num / den


def main():
    random.seed(11)
    tests = []
    for n in (4, 5):
        for E in (unlabeled_graphs(n) or []):
            if len(E) >= n and is_2conn(n, E):
                tests.append((n, sorted(E)))
    for n in (6, 7, 8):
        for _ in range(80):
            allp = [(i, j) for i in range(n) for j in range(i + 1, n)]
            p = random.choice([0.3, 0.4, 0.5, 0.6, 0.7])
            E = sorted(x for x in allp if random.random() < p)
            if n <= len(E) <= 14:
                tests.append((n, E))

    ts = [Fraction(1, 8), Fraction(1, 4), Fraction(1, 2), Fraction(4, 5),
          Fraction(1), Fraction(2), Fraction(8), Fraction(64)]
    n_cfg = 0
    bad_A = bad_B = 0
    add_pos = add_neg = add_zero = mism_equiv = 0
    add_neg_ex = []
    cov_pos = cov_nonpos = n_eq = 0
    eqex = []
    eqex_tight = []
    worst_ratio = None
    worst_cov = None
    worst_comp = None
    worst_slack = None
    for (n, H) in tests:
        Hset = set(H)
        pairs = [(i, j) for i in range(n) for j in range(i + 1, n)]
        nonedges = [x for x in pairs if x not in Hset]
        if not nonedges:
            continue
        cfgs_q = [(e, uv) for e in nonedges for uv in pairs
                  if len({e[0], e[1], uv[0], uv[1]}) == 4]
        cfgs_r = [(e, uv) for e in nonedges for uv in pairs
                  if len({e[0], e[1], uv[0], uv[1]}) < 4]
        random.shuffle(cfgs_q)
        random.shuffle(cfgs_r)
        for (e, uv) in cfgs_q[:10] + cfgs_r[:6]:
            for t in ts:
                s = stats(n, H, e, uv, t)
                if s['W'] == 0:
                    continue
                n_cfg += 1
                # (A) formula vs direct computation on G = H + e
                G = sorted(set(H) | {tuple(sorted(e))})
                direct = mu_G_conn(n, G, uv, t)
                formula = (s['B0'] + t * s['B1W']) / (1 + t * s['W'])
                if direct != formula:
                    bad_A += 1
                    if bad_A <= 3:
                        print('BAD-A', n, H, e, uv, t, direct, formula)
                ga = s['B1W'] / s['W'] - s['B0']            # gamma - alpha
                comp = s['DW'] - s['Cov']                    # signed compensation
                # (C) DECISIVE: does 加边单调 (mu_G(X) >= mu_H(X)) agree with gamma >= alpha?
                p_add = direct - s['X']          # mu_{H+e}(u<->v) - mu_H(u<->v)
                if p_add != t * (s['CovXW'] + s['DW']) / (1 + t * s['W']):
                    print('BAD-ID', n, H, e, uv, t, p_add, s['CovXW'], s['DW'])
                if p_add != t * s['W'] * ga / (1 + t * s['W']):
                    print('BAD-SCALE', n, H, e, uv, t, p_add, ga, s['W'])
                if p_add > 0:
                    add_pos += 1
                elif p_add < 0:
                    add_neg += 1
                    if len(add_neg_ex) < 3:
                        add_neg_ex.append((n, list(H), e, uv, t, float(p_add),
                                           float(s['Cov']), float(s['DW']), float(s['CovXW'])))
                else:
                    add_zero += 1
                if (p_add > 0) != (ga > 0) or (p_add < 0) != (ga < 0):
                    mism_equiv += 1
                    if mism_equiv <= 3:
                        print('EQUIV-MISMATCH n=%d H=%s e=%s uv=%s t=%s p_add=%s ga=%s Cov=%s DW=%s'
                              % (n, H, e, uv, t, float(p_add), float(ga),
                                 float(s['Cov']), float(s['DW'])))
                # (D) compensation identity
                lhs = s['B1W'] - s['W'] * s['B0']
                rhs = s['DW'] - s['Cov']
                if lhs != rhs:
                    bad_B += 1
                    if bad_B <= 3:
                        print('BAD-B', n, H, e, uv, t, lhs, rhs)
                if (ga > 0) != (comp > 0) or (ga < 0) != (comp < 0):
                    print('MISMATCH-EQUIV', n, H, e, uv, t, float(ga), float(comp))
                if s['DW'] < 0:
                    print('NEG-DW', n, H, e, uv, t)
                if s['Cov'] > 0:
                    cov_pos += 1
                    if worst_cov is None or s['Cov'] > worst_cov[0]:
                        worst_cov = (s['Cov'], n, list(H), e, uv, t)
                else:
                    cov_nonpos += 1
                slack = s['DW'] - s['Cov']
                if worst_slack is None or slack < worst_slack[0]:
                    worst_slack = (slack, n, list(H), e, uv, t, s['Cov'], s['DW'])
                if ga == 0:
                    n_eq += 1
                    if s['Cov'] > 0 and len(eqex_tight) < 3:
                        eqex_tight.append((n, list(H), e, uv, t, float(s['Cov']), float(s['DW'])))
                    if len(eqex) < 3:
                        eqex.append((n, list(H), e, uv, t))
                if s['DW'] > 0:
                    r = s['Cov'] / s['DW']
                    if worst_ratio is None or r > worst_ratio[0]:
                        worst_ratio = (r, n, list(H), e, uv, t, float(s['Cov']),
                                       float(s['DW']), float(ga))
                if worst_comp is None or ga < worst_comp[0]:
                    worst_comp = (ga, n, list(H), e, uv, t)

    print('configs=%d  bad_A=%d  bad_B=%d' % (n_cfg, bad_A, bad_B))
    print('加边单调 mu_G(X)-mu_H(X): >0 %d, <0 %d, ==0 %d   (tilt identity p_add = tCov(X,W)/(1+t mu[W]))'
          % (add_pos, add_neg, add_zero))
    for x in add_neg_ex:
        print('  DECREASE: n=%d H=%s e=%s uv=%s t=%s p_add=%.4e Cov(X,Y)=%.4f mu[DW]=%.4f Cov(X,W)=%.4e'
              % x)
    print('sign(mu_G(X)-mu_H(X)) vs sign(gamma-alpha) MISMATCHES = %d' % mism_equiv)
    print('quad configs: Cov>0 = %d, Cov<=0 = %d, gamma-alpha==0 exactly: %d'
          % (cov_pos, cov_nonpos, n_eq))
    for x in eqex:
        print('  equality case: n=%d H=%s e=%s uv=%s t=%s' % x)
    print('  of which NON-DEGENERATE (Cov>0, slack=0): %d' % len(eqex_tight))
    for x in eqex_tight:
        print('  tight-nondeg: n=%d H=%s e=%s uv=%s t=%s Cov=%.4f mu[DW]=%.4f' % x)
    if worst_ratio:
        print('max Cov/mu[DW] = %.4f  (n=%d H=%s e=%s uv=%s t=%s: Cov=%.4f DW=%.4f ga=%.4f)'
              % worst_ratio)
    if worst_cov:
        print('max Cov = %.6f at n=%d H=%s e=%s uv=%s t=%s' % worst_cov)
    print('min slack mu[DW]-Cov = %.6f at n=%d H=%s e=%s uv=%s t=%s (Cov=%.4f, mu[DW]=%.4f)'
          % worst_slack)
    print('min (gamma-alpha) = %.3e at n=%d H=%s e=%s uv=%s t=%s' % worst_comp)


if __name__ == '__main__':
    main()