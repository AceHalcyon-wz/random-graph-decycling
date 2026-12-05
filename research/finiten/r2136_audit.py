"""R2136 audit: exact identification of the class form of Delta_ef.

Ground truth (R1720-A, multigraph safe):
    Delta_ef(G) = z10*z01 - z00*z11,   z_S = sum_{F forest of H=G-{e,f}, F+S acyclic} t^{|F|}
Candidate class forms (a=Z_uv, b=Z_vw, c=Z_uw, e=Z_5, n=Z_1, Z=n+a+b+c+e):
  C1  ab+ac+bc+c^2+ce-ne            (doc T_c as printed)
  C2  ab+ac+bc+c^2+cn-ne            (claimed correct)
  C3  (n+b+c)(n+a+c) - e*Z          (doc "separation event" form)
  C4  (a+e)(b+e) + Z*(c-e)          (connection form R2034-A)
  C5  ab+ac+bc+cn-ne                (old T_s, D-349)
Also: multivariate cell audit (per-monomial sign table), and coefficient signs of Delta.

Run: python r2136_audit.py  (in research/finiten, sys.path has cwd=..)
"""
import sys
from itertools import combinations

sys.path.insert(0, '.')


def dsu_ok(n, E, S):
    par = list(range(n))

    def f(x):
        while par[x] != x:
            par[x] = par[par[x]]
            x = par[x]
        return x
    for i in S:
        a, b = E[i]
        ra, rb = f(a), f(b)
        if ra == rb:
            return False
        par[ra] = rb
    return True


def comps(n, E, F):
    par = list(range(n))

    def f(x):
        while par[x] != x:
            par[x] = par[par[x]]
            x = par[x]
        return x
    for i in F:
        a, b = E[i]
        ra, rb = f(a), f(b)
        if ra != rb:
            par[ra] = rb
    return [f(x) for x in range(n)]


def cls_of(n, E, F, u, v, w):
    cp = comps(n, E, F)
    x = cp[u] == cp[v]
    y = cp[v] == cp[w]
    z = cp[u] == cp[w]
    if x and y:
        return '5'
    if x:
        return 'uv'
    if y:
        return 'vw'
    if z:
        return 'uw'
    return '1'


def forests(n, E, allowed):
    out = []
    idx = sorted(allowed)
    for r in range(len(idx) + 1):
        for S in combinations(idx, r):
            if dsu_ok(n, E, S):
                out.append(frozenset(S))
    return out


def poly_add(P, Q, sgn=1):
    R = dict(P)
    for d, x in Q.items():
        R[d] = R.get(d, 0) + sgn * x
    return {d: x for d, x in R.items() if x}


def poly_mul(P, Q):
    R = {}
    for d1, x1 in P.items():
        for d2, x2 in Q.items():
            R[d1 + d2] = R.get(d1 + d2, 0) + x1 * x2
    return {d: x for d, x in R.items() if x}


def shift(P, k):
    return {d + k: x for d, x in P.items()}


def audit(n, E, u, v, w, ei, fi):
    """ei=index of e=uv, fi=index of f=vw."""
    H = [i for i in range(len(E)) if i not in (ei, fi)]
    Fs = forests(n, E, H)
    n_ = {}; a_ = {}; b_ = {}; c_ = {}; e_ = {}
    z00 = {}
    z10 = {}
    z01 = {}
    z11 = {}
    for F in Fs:
        cl = cls_of(n, E, F, u, v, w)
        P = {len(F): 1}
        z00 = poly_add(z00, P)
        if cl in ('1', 'uw', 'vw'):
            z10 = poly_add(z10, P)
        if cl in ('1', 'uv', 'uw'):
            z01 = poly_add(z01, P)
        if cl == '1':
            z11 = poly_add(z11, P)
        if cl == '1':
            n_ = poly_add(n_, P)
        elif cl == 'uv':
            a_ = poly_add(a_, P)
        elif cl == 'vw':
            b_ = poly_add(b_, P)
        elif cl == 'uw':
            c_ = poly_add(c_, P)
        else:
            e_ = poly_add(e_, P)
    Z = poly_add(poly_add(poly_add(n_, a_), poly_add(b_, c_)), e_)
    Delta = poly_add(poly_mul(z10, z01), poly_mul(z00, z11), -1)
    # candidates
    C1 = poly_add(poly_add(poly_add(poly_mul(a_, b_), poly_mul(c_, Z)),
                           poly_mul(e_, n_)), {}, -1)  # placeholder replaced below
    ab = poly_mul(a_, b_)
    ac = poly_mul(a_, c_)
    bc = poly_mul(b_, c_)
    c2 = poly_mul(c_, c_)
    cn = poly_mul(c_, n_)
    ce = poly_mul(c_, e_)
    ne = poly_mul(n_, e_)
    def sp(*Ps):
        R = {}
        for P in Ps:
            R = poly_add(R, P)
        return R
    C1 = sp(sp(ab, ac, bc, c2, ce), {d: -x for d, x in ne.items()})
    C2 = sp(sp(ab, ac, bc, c2, cn), {d: -x for d, x in ne.items()})
    C5 = sp(sp(ab, ac, bc, cn), {d: -x for d, x in ne.items()})
    ZC3 = poly_add(poly_add(cn, ac), poly_add(bc, c2), 0)
    # C3 = (n+b+c)(n+a+c) - e*Z
    nbc = poly_add(n_, poly_add(b_, c_))
    nac = poly_add(n_, poly_add(a_, c_))
    C3 = poly_add(poly_mul(nbc, nac), poly_mul(e_, Z), -1)
    # C4 = (a+e)(b+e) + Z*(c-e)
    ae = poly_add(a_, e_)
    be = poly_add(b_, e_)
    cme = poly_add(c_, e_, -1)
    C4 = poly_add(poly_mul(ae, be), poly_mul(Z, cme))
    return dict(Z=Z, n=n_, a=a_, b=b_, c=c_, e=e_, z10=z10, z01=z01, z11=z11,
                Delta=Delta, C1=C1, C2=C2, C3=C3, C4=C4, C5=C5, Fs=Fs)


def all_graphs(nv):
    pairs = list(combinations(range(nv), 2))
    for mask in range(1 << len(pairs)):
        E = [pairs[i] for i in range(len(pairs)) if (mask >> i) & 1]
        yield E


def report(tag, n, E, u, v, w, ei, fi, out):
    r = audit(n, E, u, v, w, ei, fi)
    D = r['Delta']
    ok = {k: (D == r[k]) for k in ('C1', 'C2', 'C3', 'C4', 'C5')}
    neg = sum(1 for d, x in D.items() if x < 0)
    out['pairs'] += 1
    for k, vv in ok.items():
        out[k + '_ok'] += 1 if vv else 0
        if not vv and out.get(k + '_ex') is None:
            degs = sorted(set(D) | set(r[k]))
            diff = [(d, r[k].get(d, 0), D.get(d, 0)) for d in degs if r[k].get(d, 0) != D.get(d, 0)]
            out[k + '_ex'] = (tag, u, v, w, sorted(E), ei, fi, diff, sorted(D.items()))
    if neg:
        out['Delta_neg'] += 1
        if out.get('Delta_neg_ex') is None:
            out['Delta_neg_ex'] = (tag, u, v, w, sorted(D.items()))
    return r


def main():
    import time
    t0 = time.time()
    out = {'pairs': 0, 'C1_ok': 0, 'C2_ok': 0, 'C3_ok': 0, 'C4_ok': 0, 'C5_ok': 0,
           'Delta_neg': 0}
    # exhaustive n<=4
    for nv in (3, 4):
        for E in all_graphs(nv):
            for u in range(nv):
                for v in range(nv):
                    if u == v:
                        continue
                    for w in range(nv):
                        if w == v or w == u:
                            continue
                        for ei in range(len(E)):
                            for fi in range(len(E)):
                                if ei == fi:
                                    continue
                                if set(E[ei]) != {u, v} or set(E[fi]) != {v, w}:
                                    continue
                                report(f'n{nv}', nv, E, u, v, w, ei, fi, out)
    print('exhaustive n<=4:', out, f'{time.time()-t0:.1f}s')
    # exhaustive n=5 (labeled graphs on 5 vertices, all ordered triples with uv,vw present)
    out5 = {'pairs': 0, 'C1_ok': 0, 'C2_ok': 0, 'C3_ok': 0, 'C4_ok': 0, 'C5_ok': 0,
            'Delta_neg': 0}
    t1 = time.time()
    for E in all_graphs(5):
        m = len(E)
        if m < 2:
            continue
        idx = {}
        for i, e in enumerate(E):
            idx.setdefault(frozenset(e), []).append(i)
        for u in range(5):
            for v in range(5):
                if u == v:
                    continue
                for w in range(5):
                    if w in (u, v):
                        continue
                    if frozenset((u, v)) not in idx or frozenset((v, w)) not in idx:
                        continue
                    ei = idx[frozenset((u, v))][0]
                    fi = idx[frozenset((v, w))][0]
                    if ei == fi:
                        continue
                    report(f'n5', 5, E, u, v, w, ei, fi, out5)
    print('exhaustive n=5:', out5, f'{time.time()-t1:.1f}s')
    print('C1 example mismatch:', out.get('C1_ex'))
    print('C3 example mismatch:', out.get('C3_ex'))
    print('C2 example mismatch:', out.get('C2_ex'))
    print('C4 example mismatch:', out.get('C4_ex'))
    print('Delta negative example:', out5.get('Delta_neg_ex') or out.get('Delta_neg_ex'))


if __name__ == '__main__':
    main()
