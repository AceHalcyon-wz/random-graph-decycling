"""R2014 probe: port-sum decomposition of Delta and the two candidate inequalities.

Delta = S^2 + S D1 + S(Du+Dw) - D1 E + (Du Dw - D1 Duw),   E = Gu + Gw.
Candidate (i):  Du Dw - D1 Duw  >= 0  (coefficientwise)
Candidate (ii): S (Du+Dw) - D1 (Gu+Gw) >= 0
If both hold then MTP.

All quantities as multivariate polynomials in the weights of star edges at v
other than e,f; e,f unweighted (weight 1).
"""
import random, sys
from collections import defaultdict
sys.path.insert(0, '.')

def forests(n, E):
    out = []
    for m in range(1 << len(E)):
        par = list(range(n))
        def find(z):
            while par[z] != z:
                par[z] = par[par[z]]; z = par[z]
            return z
        ok = True
        for i, (a, b) in enumerate(E):
            if (m >> i) & 1:
                ra, rb = find(a), find(b)
                if ra == rb:
                    ok = False; break
                par[ra] = rb
        if ok:
            out.append(m)
    return out

def pmul(A, B):
    out = defaultdict(int)
    for ka, va in A.items():
        for kb, vb in B.items():
            out[tuple(x + y for x, y in zip(ka, kb))] += va * vb
    return {k: v for k, v in out.items() if v}

def padd(*As):
    out = defaultdict(int)
    for A in As:
        for k, v in A.items():
            out[k] += v
    return {k: v for k, v in out.items() if v}

def pscale(A, c):
    return {k: v * c for k, v in A.items() if v * c}

def psub(A, B):
    return padd(A, pscale(B, -1))

def nonneg(A):
    return all(v >= 0 for v in A.values())

def port_sums(n, E, ie, jf, nvar, slot):
    """v = common vertex of e=E[ie], f=E[jf]; variables = star edges at v except e,f."""
    e1, e2 = E[ie], E[jf]
    com = set(e1) & set(e2)
    assert len(com) == 1
    v = next(iter(com))
    u = e1[0] if e1[1] == v else e1[1]
    w = e2[0] if e2[1] == v else e2[1]
    remap = [x for x in range(n) if x != v]
    idx = {x: i for i, x in enumerate(remap)}
    H = [(idx[a], idx[b]) for (a, b) in E if a != v and b != v]
    nH = len(remap)
    # star edges at v (excluding e,f) with their variable slots
    star = []
    for i, (a, b) in enumerate(E):
        if i in (ie, jf):
            continue
        if a == v or b == v:
            z = b if a == v else a
            star.append((idx[z], slot[i]))
    pu, pw = idx[u], idx[w]
    zero = tuple([0] * nvar)
    one = {zero: 1}
    S = defaultdict(int); D1 = defaultdict(int)
    Du = defaultdict(int); Dw = defaultdict(int); Duw = defaultdict(int)
    Gu = defaultdict(int); Gw = defaultdict(int)
    for m in forests(nH, H):
        par = list(range(nH))
        def find(z):
            while par[z] != z:
                par[z] = par[par[z]]; z = par[z]
            return z
        for i, (a, b) in enumerate(H):
            if (m >> i) & 1:
                ra, rb = find(a), find(b)
                if ra != rb:
                    par[ra] = rb
        comps = defaultdict(list)
        for x in range(nH):
            comps[find(x)].append(x)
        # sigma_C as polynomials
        sig = {}
        for root, C in comps.items():
            p = defaultdict(int)
            for (z, s) in star:
                if z in C:
                    p[tuple(1 if j == s else 0 for j in range(nvar))] += 1
            sig[root] = dict(p)
        cu, cw = find(pu), find(pw)
        k = bin(m).count('1')
        tk = {tuple([0] * nvar): 1}
        # weight t^{|F0|} as monomial on a dedicated slot? use nvar slot with exponent k:
        # simpler: multiply coefficient by t^k is impossible without a t-slot; instead scale later
        # -> we keep an extra "t count" by storing (exponent tuple, k) pairs; here: track k as a separate key
        # We encode t-power in an extra slot index nvar.
        tkey = tuple([0] * (nvar + 1))
        # use nvar+1 slots: last slot = t
        def withexp(key, k):
            return key + (k,)
        def lift(P):
            return {k2 + (0,): v2 for k2, v2 in P.items()}
        def prod_over(others):
            P = {tuple([0] * (nvar + 1)): 1}
            for r in others:
                fac = padd(lift(sig[r]), {tuple([0] * (nvar + 1)): 1})   # 1 + sigma
                P = pmul(P, fac)
            return P
        if cu == cw:
            others = [r for r in comps if r != cu]
            rest = prod_over(others)
            Su = pmul(lift(tk), rest)
            sigcu = lift(sig[cu])
            Gu_add = pmul(lift(tk), pmul(sigcu, rest))
            for kk, vv in Su.items():
                S[kk] += vv
            for kk, vv in Gu_add.items():
                Gu[kk] += vv
        else:
            others = [r for r in comps if r not in (cu, cw)]
            rest = prod_over(others)
            base = pmul(lift(tk), rest)
            Du_add = pmul(base, lift(sig[cu]))
            Dw_add = pmul(base, lift(sig[cw]))
            Duw_add = pmul(base, pmul(lift(sig[cu]), lift(sig[cw])))
            for kk, vv in base.items():
                D1[kk] += vv
            for kk, vv in Du_add.items():
                Du[kk] += vv
            for kk, vv in Dw_add.items():
                Dw[kk] += vv
            for kk, vv in Duw_add.items():
                Duw[kk] += vv
    return dict(S=dict(S), D1=dict(D1), Du=dict(Du), Dw=dict(Dw), Duw=dict(Duw),
                Gu=dict(Gu), Gw=dict(Gw), u=u, w=w, v=v)

def test(n, E, ie, jf):
    nvar = sum(1 for i in range(len(E)) if i not in (ie, jf))
    slot = {}
    cnt = 0
    for i in range(len(E)):
        if i not in (ie, jf):
            slot[i] = cnt; cnt += 1
    P = port_sums(n, E, ie, jf, nvar, slot)
    i1 = psub(pmul(P['Du'], P['Dw']), pmul(P['D1'], P['Duw']))
    i2 = psub(pmul(P['S'], padd(P['Du'], P['Dw'])), pmul(P['D1'], P['Gu']))
    i3 = padd(pmul(P['S'], P['D1']), i2)
    return (nonneg(i1), nonneg(i2), nonneg(i3)), (i1, i2, i3)

if __name__ == '__main__':
    tests = [
        ('K4', 4, [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)]),
        ('C4', 4, [(0, 1), (1, 2), (2, 3), (3, 0)]),
        ('C5', 5, [(i, (i + 1) % 5) for i in range(5)]),
        ('Dia', 4, [(0, 2), (2, 3), (3, 1), (0, 1), (1, 2)]),
        ('W4', 5, [(0, 1), (1, 2), (2, 3), (3, 0), (0, 4), (1, 4), (2, 4), (3, 4)]),
        ('K33', 6, [(a, 3 + b) for a in range(3) for b in range(3)]),
    ]
    rng = random.Random(21)
    for _ in range(8):
        n = rng.randint(5, 6)
        allp = [(a, b) for a in range(n) for b in range(a + 1, n)]
        E = rng.sample(allp, rng.randint(n, min(len(allp), n + 3)))
        tests.append(('r%d_%d' % (n, len(E)), n, E))
    tot = ok1 = ok2 = ok3 = 0
    bads = []
    for nm, n, E in tests:
        for ie in range(len(E)):
            for jf in range(len(E)):
                if jf <= ie:
                    continue
                a, b = E[ie]; c, d = E[jf]
                if len({a, b, c, d}) != 3:
                    continue
                tot += 1
                (g1, g2, g3), _ = test(n, E, ie, jf)
                ok1 += g1; ok2 += g2; ok3 += g3
                if not (g1 and g2 and g3):
                    bads.append((nm, ie, jf, g1, g2, g3))
    print('pairs', tot, '(i) DuDw>=D1Duw:', ok1, '(ii) S(Du+Dw)>=D1E:', ok2, '(iii) SD1+S(Du+Dw)>=D1E:', ok3)
    for b in bads[:8]:
        print('VIOL', b)
