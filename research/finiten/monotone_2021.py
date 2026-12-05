"""R2021: coefficient-level check of defect monotonicity in the star-edge set.

Port sums as polynomials with monomials keyed by ORIGINAL edge indices (star edges)
plus 'T' (the exponent of t = |F0|).  Then X(G) and X(G-s) live in comparable rings
and X(G) - X(G-s) >= 0 can be checked coefficientwise.
"""
import random
from collections import defaultdict

TKEY = -1  # slot for t

def forests_masks(n, E):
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

def padd(*Ps):
    o = defaultdict(int)
    for P in Ps:
        for k, v in P.items():
            o[k] += v
    return {k: v for k, v in o.items() if v}

def pscale(P, c):
    return {k: v * c for k, v in P.items() if v * c}

def psub(A, B):
    return padd(A, pscale(B, -1))

def pmul(A, B):
    o = defaultdict(int)
    for ka, va in A.items():
        for kb, vb in B.items():
            d = defaultdict(int)
            for key, e in ka:
                d[key] += e
            for key, e in kb:
                d[key] += e
            kk = tuple(sorted(((k, e) for k, e in d.items() if e)))
            o[kk] += va * vb
    return {k: v for k, v in o.items() if v}

def nonneg(P):
    return all(v >= 0 for v in P.values())

def port_sums(n, E, ie, jf):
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
    star = []   # (H-vertex, original edge index)
    for i, (a, b) in enumerate(E):
        if i in (ie, jf):
            continue
        if a == v:
            star.append((idx[b], i))
        elif b == v:
            star.append((idx[a], i))
    pu, pw = idx[u], idx[w]
    S = defaultdict(int); Ee = defaultdict(int); D1 = defaultdict(int)
    Du = defaultdict(int); Dw = defaultdict(int); Duw = defaultdict(int)
    for m in forests_masks(nH, H):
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
        sig = {}
        for r, C in comps.items():
            P = defaultdict(int)
            for (z, oi) in star:
                if z in C:
                    P[((oi, 1),)] += 1
            sig[r] = dict(P)
        cu, cw = find(pu), find(pw)
        k = bin(m).count('1')
        tmono = ((TKEY, k),) if k else ()
        def rest_of(exclude):
            R = {tmono: 1}
            for r in comps:
                if r in exclude:
                    continue
                fac = padd(sig[r], {tmono: 1})
                R = pmul(R, fac)
            return R
        if cu == cw:
            R = rest_of({cu})
            S = padd(S, R)
            Ee = padd(Ee, pmul(R, sig[cu]))
        else:
            R = rest_of({cu, cw})
            D1 = padd(D1, R)
            Du = padd(Du, pmul(R, sig[cu]))
            Dw = padd(Dw, pmul(R, sig[cw]))
            Duw = padd(Duw, pmul(R, pmul(sig[cu], sig[cw])))
    return dict(S=dict(S), E=dict(Ee), D1=dict(D1), Du=dict(Du), Dw=dict(Dw), Duw=dict(Duw))

def defect(P):
    return psub(pmul(P['Du'], P['Dw']), pmul(P['D1'], P['Duw']))

if __name__ == '__main__':
    rng = random.Random(31415)
    tot = ok = 0
    bad = []
    for trial in range(120):
        n = rng.randint(5, 6)
        allp = [(a, b) for a in range(n) for b in range(a + 1, n)]
        E = rng.sample(allp, rng.randint(n - 1, min(len(allp), n + 1)))
        for v in range(n):
            inc = [i for i, (a, b) in enumerate(E) if a == v or b == v]
            if len(inc) < 3 or len(inc) > 4:
                continue
            ie, jf = inc[0], inc[1]
            if len(set(E[ie]) | set(E[jf])) != 3:
                continue
            s = inc[2]
            E2 = [e for i, e in enumerate(E) if i != s]
            pos_of_orig = {(p if p < s else p + 1): p for p in range(len(E2))}
            ie2, jf2 = pos_of_orig[ie], pos_of_orig[jf]
            Xf = defect(port_sums(n, E, ie, jf))
            Xs = defect(port_sums(n, E2, ie2, jf2))
            tot += 1
            if nonneg(psub(Xf, Xs)):
                ok += 1
            else:
                bad.append((n, E, v, ie, jf, s))
    print('coefficientwise defect monotonicity X(G)-X(G-s) >= 0:', ok, '/', tot)
    for b in bad[:3]:
        print('FAIL', b)
