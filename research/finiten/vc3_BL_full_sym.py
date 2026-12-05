import sympy as sp, itertools, sys, json, os

t = sp.symbols('t')
PARTS = [(0, 1, 2), (0, 0, 1), (0, 1, 1), (0, 1, 0), (0, 0, 0)]
IDX = {p: i for i, p in enumerate(PARTS)}
S_LIST = [(0,), (1,), (2,), (0, 1), (0, 2), (1, 2), (0, 1, 2)]
NAMES = ['u', 'v', 'w', 'uv', 'uw', 'vw', 'uvw']
CS = {S: sp.Symbol('n_' + nm) for S, nm in zip(S_LIST, NAMES)}


def canon(p):
    d = {}; out = []
    for x in p:
        if x not in d: d[x] = len(d)
        out.append(d[x])
    return tuple(out)


def Mmat(S):
    lam = 1 + t * len(S)
    M = sp.zeros(5, 5)
    for pi, part in enumerate(PARTS):
        for r in range(len(S) + 1):
            for T in itertools.combinations(S, r):
                blocks = [part[k] for k in T]
                if len(blocks) != len(set(blocks)):
                    continue
                rep = part[T[0]] if T else None
                newp = list(part)
                for k in T:
                    newp = [rep if x == part[k] else x for x in newp]
                M[pi, IDX[canon(tuple(newp))]] += t ** r
    return M


MS = {S: Mmat(S) for S in S_LIST}
LAM = {S: 1 + t * len(S) for S in S_LIST}
ZS = {S: MS[S] - LAM[S] * sp.eye(5) for S in S_LIST}
I5 = sp.eye(5)


def edge_step(v, a, b):
    out = [sp.expand(x) for x in v]
    for st, part in enumerate(PARTS):
        if part[a] == part[b]:
            continue
        q = canon(tuple(part[i] if part[i] != part[b] else part[a] for i in range(3)))
        out[IDX[q]] = sp.expand(out[IDX[q]] + t * v[st])
    return out


def apply_fixed(edges):
    v = [sp.Integer(1), sp.Integer(0), sp.Integer(0), sp.Integer(0), sp.Integer(0)]
    for (a, b) in edges:
        v = edge_step(v, a, b)
    return v


def cvec(counts, fixed):
    pref = sp.Integer(1)
    for S in S_LIST:
        pref *= LAM[S] ** counts[S]
    Y = {S: ZS[S] / LAM[S] for S in S_LIST}
    B = I5 * 1
    for S in S_LIST:
        B += counts[S] * Y[S]
        B += (counts[S]*(counts[S]-1)/2) * (Y[S] * Y[S])
    for i, S in enumerate(S_LIST):
        for T in S_LIST[i + 1:]:
            B += counts[S] * counts[T] * (Y[S] * Y[T])
    v = apply_fixed(fixed)
    w = [sum(v[i] * B[i, j] for i in range(5)) for j in range(5)]
    return [sp.expand(pref * x) for x in w]


def Qf(v):
    A, B, Bp, E, D = v
    return sp.expand(B * Bp + B * E + Bp * E + E ** 2 + A * E - A * D)


def polar(u, v):
    return sp.expand((Qf([sp.expand(u[i] + v[i]) for i in range(5)]) - Qf(u) - Qf(v)) / 2)


def phi_case(x, S, uw):
    counts0 = {T: CS[T] for T in S_LIST}
    counts1 = dict(counts0)
    counts1[S] = counts1[S] - 1
    fixed0 = [(0, 2)] if uw else []
    fixed1 = fixed0 + [(x, s) for s in S if s != x]
    c0 = cvec(counts0, fixed0)
    c1 = cvec(counts1, fixed1)
    return sp.expand(2 * polar(c0, c1))


if __name__ == '__main__':
    syms = [CS[S] for S in S_LIST] + [t]
    res = {}
    nbad = 0
    for x in range(3):
        for S in S_LIST:
            if x not in S:
                continue
            for uw in (False, True):
                key = 'x%d_S%s_uw%d' % (x, ''.join(map(str, S)), int(uw))
                Phi = phi_case(x, S, uw)
                # shift counts so that every lambda exponent is >= its symbolic part
                shift = {T: (3 if T == S else 2) for T in S_LIST}
                Phis = sp.expand(Phi.subs({CS[T]: CS[T] + shift[T] for T in S_LIST}))
                denom = sp.Integer(1)
                for T in S_LIST:
                    denom *= LAM[T] ** CS[T]
                Bcore = sp.cancel(sp.expand(Phis / denom))
                pod = True
                try:
                    P = sp.Poly(sp.expand(Bcore), *syms)
                    neg = [m for m, c in zip(P.monoms(), P.coeffs()) if c < 0]
                except sp.PolynomialError:
                    pod = False
                    neg = ['NONPOLY']
                # small-count numeric sweep (each count 0/1, contracted >=1)
                small_bad = 0
                tested = 0
                for bits in itertools.product([0, 1], repeat=7):
                    inp = dict(zip(S_LIST, bits))
                    if inp[S] < 1:
                        continue
                    subs = {CS[T]: inp[T] for T in S_LIST}
                    Pv = sp.Poly(sp.cancel(sp.expand(Phi.subs(subs))), t)
                    tested += 1
                    if any(c < 0 for c in Pv.all_coeffs()):
                        small_bad += 1
                res[key] = {'poly': bool(pod), 'nneg_coeffs': len(neg), 'small_tested': tested, 'small_bad': small_bad}
                if neg or small_bad:
                    nbad += 1
                    print(key, 'poly=%s neg=%s small_bad=%d' % (pod, neg[:3], small_bad), flush=True)
                else:
                    print(key, 'core coefficients nonneg; small counts %d ok' % tested, flush=True)
    print('cases', len(res), 'bad', nbad, flush=True)
    os.makedirs('decycling_results', exist_ok=True)
    with open('decycling_results/vc3_BL_full_sym.json', 'w') as f:
        json.dump(res, f, indent=1)
