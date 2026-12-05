import sympy as sp

t, n = sp.symbols('t n', positive=True)


def partitions(k):
    out = []
    def rec(i, blocks):
        if i == k:
            out.append(tuple(blocks)); return
        for b in range(max(blocks) + 2 if blocks else 1):
            rec(i + 1, blocks + [b])
    rec(0, [])
    return out


def canon(p):
    d = {}; out = []
    for x in p:
        if x not in d: d[x] = len(d)
        out.append(d[x])
    return tuple(out)


def build(m):
    PARTS = partitions(m)
    IDX = {p: i for i, p in enumerate(PARTS)}
    NST = len(PARTS)
    Mrows = []
    for pi, part in enumerate(PARTS):
        acc = {}
        for Tmask in range(1 << m):
            T = [k for k in range(m) if (Tmask >> k) & 1]
            blocks = [part[k] for k in T]
            if len(blocks) != len(set(blocks)): continue
            rep = part[T[0]] if T else None
            newp = list(part)
            for k in T:
                newp = [rep if x == part[k] else x for x in newp]
            q = IDX[canon(tuple(newp))]
            acc[q] = acc.get(q, 0) + t**len(T)
        Mrows.append(acc)

    def vmulM(v):
        out = [sp.Integer(0)] * NST
        for i, co in enumerate(v):
            if co == 0: continue
            for j, w in Mrows[i].items():
                out[j] = sp.expand(out[j] + co * w)
        return out

    def vmulN(v, lam):
        w = vmulM(v)
        return [sp.expand(w[j] - lam * v[j]) for j in range(NST)]

    def fixed_step(v, a_, b_):
        out = [sp.expand(x) for x in v]
        for pi, part in enumerate(PARTS):
            if part[a_] == part[b_]: continue
            q = canon(tuple(part[i] if part[i] != part[b_] else part[a_] for i in range(m)))
            out[IDX[q]] = sp.expand(out[IDX[q]] + t * v[pi])
        return out

    def expand_block(v0, k, lam):
        vs = [v0]
        for j in range(1, m):
            vs.append(vmulN(vs[-1], lam))
        out = []
        for st in range(NST):
            e = sp.Integer(0)
            for j in range(m):
                e += sp.binomial(k, j) * vs[j][st] / lam**j
            out.append(sp.expand(lam**k * e))
        return out

    def project5(vec):
        res = {}
        for pi, part in enumerate(PARTS):
            r = canon(part[:3])
            res[r] = sp.expand(res.get(r, sp.Integer(0)) + vec[pi])
        return [res.get(k, sp.Integer(0)) for k in
                [(0, 1, 2), (0, 0, 1), (0, 1, 1), (0, 1, 0), (0, 0, 0)]]

    def Qf(v):
        A_, B_, Bp, E_, D_ = v
        return sp.expand(B_ * Bp + B_ * E_ + Bp * E_ + E_**2 + A_ * E_ - A_ * D_)

    def polar(u, v):
        return sp.expand((Qf([sp.expand(u[i] + v[i]) for i in range(5)]) - Qf(u) - Qf(v)) / 2)

    lam = 1 + m * t
    eA = [sp.Integer(0)] * NST
    eA[IDX[tuple(range(m))]] = sp.Integer(1)
    vH = project5(expand_block(eA, n, lam))
    out = []
    for x in range(m):
        v0 = eA[:]
        for q in range(m):
            if q != x:
                v0 = fixed_step(v0, x, q)
        vG = project5(expand_block(v0, n - 1, lam))
        out.append(sp.expand(2 * polar(vH, vG)))
    return out


def coeffs_poly(expr):
    P = sp.Poly(sp.cancel(sp.expand(expr)), t)
    return [sp.expand(c) for c in P.all_coeffs()[::-1]]
