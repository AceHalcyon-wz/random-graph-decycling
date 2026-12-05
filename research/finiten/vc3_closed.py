import numpy as np, random, json, sys, itertools
sys.path.insert(0, 'research/finiten')
from type_engine import five_types

# Closed forms claimed for graphs H with vertex cover {u,v,w} (terminals u,v,w; uv,vw non-edges).
# a=#{N={u,v}}, b=#{N={v,w}}, c=#{N={u,w}}, d=#{N={u,v,w}}, s=#{|N|=1}.
# uw absent:
#   Delta = t^2 (1+2t)^{2(a+b+c)-2} (1+3t)^{2d-2} [ t^2 ( c(1+3t) + d(1+2t) )^2
#                                                  + c (1+3t)^2 (1+2t) + d (1+2t)^3 ]
# uw present:
#   Delta = t (1+2t)^{2(a+b+c)-2} (1+3t)^{2d-2} * R(a,c,d;t)   (R printed by sympy; coefficients >= 0)

def poly_mul(p, q):
    out = [0] * (len(p) + len(q) - 1)
    for i, x in enumerate(p):
        if x == 0: continue
        for j, y in enumerate(q):
            out[i + j] += x * y
    return out

def poly_pow(p, k):
    r = [1]
    for _ in range(k):
        r = poly_mul(r, p)
    return r

def poly_add(*ps):
    L = max(len(p) for p in ps)
    out = [0] * L
    for p in ps:
        for i, x in enumerate(p): out[i] += x
    return out

def poly_scale(p, s):
    return [s * x for x in p]

T = [0, 1]
X = [1, 2]
Y = [1, 3]

def delta_formula(a, b, c, d, uw):
    npc = a + b + c
    if not uw:
        bracket = poly_add(poly_mul(poly_pow(T, 2), poly_pow(poly_add(poly_scale(Y, c), poly_scale(X, d)), 2)),
                           poly_scale(poly_mul(poly_pow(Y, 2), X), c),
                           poly_scale(poly_pow(X, 3), d))
        # multiply by t^2 X^{2npc-2} Y^{2d-2}; handle negative exponents by exact division
        p = poly_mul(poly_pow(T, 2), bracket)
        p = poly_mul(p, poly_pow(X, 2 * npc - 2) if 2 * npc - 2 >= 0 else [1])
        if 2 * npc - 2 < 0:
            # divide by X^{-(2npc-2)}: exact division expected
            div = poly_pow(X, -(2 * npc - 2))
            p = poly_div(p, div)
        p = poly_mul(p, poly_pow(Y, 2 * d - 2) if 2 * d - 2 >= 0 else [1])
        if 2 * d - 2 < 0:
            div = poly_pow(Y, -(2 * d - 2))
            p = poly_div(p, div)
        return p
    else:
        # R(a,c,d;t) from sympy factorisation (coefficients all >=0)
        R = [0] * 6
        # 9c^2 t^5 + 6c^2 t^4 + c^2 t^3 + 12cd t^5 + 10cd t^4 + 2cd t^3
        # + 36c t^5 + 60c t^4 + 37c t^3 + 10c t^2 + c t
        # + 4d^2 t^5 + 4d^2 t^4 + d^2 t^3 + 24d t^5 + 40d t^4 + 26d t^3 + 8d t^2 + d t
        # + 36 t^5 + 96 t^4 + 97 t^3 + 47 t^2 + 11 t + 1
        def addc(k, v): R[k] += v
        addc(5, 9*c*c + 12*c*d + 36*c + 4*d*d + 24*d + 36)
        addc(4, 6*c*c + 10*c*d + 60*c + 4*d*d + 40*d + 96)
        addc(3, c*c + 2*c*d + 37*c + d*d + 26*d + 97)
        addc(2, 10*c + 8*d + 47)
        addc(1, c + d + 11)
        addc(0, 1)
        p = poly_mul([0, 1], R)
        p = poly_mul(p, poly_pow(X, 2 * npc - 2) if 2 * npc - 2 >= 0 else [1])
        if 2 * npc - 2 < 0: p = poly_div(p, poly_pow(X, -(2 * npc - 2)))
        p = poly_mul(p, poly_pow(Y, 2 * d - 2) if 2 * d - 2 >= 0 else [1])
        if 2 * d - 2 < 0: p = poly_div(p, poly_pow(Y, -(2 * d - 2)))
        return p

def poly_div(p, q):
    p = list(p); q = list(q)
    assert q[-1] != 0
    out = [0] * (len(p) - len(q) + 1)
    while len(p) >= len(q):
        coef = p[-1] // q[-1]
        assert coef * q[-1] == p[-1]
        shift = len(p) - len(q)
        out[shift] = coef
        for i, qq in enumerate(q):
            p[i + shift] -= coef * qq
        while p and p[-1] == 0:
            p.pop()
    assert all(x == 0 for x in p), 'not exact division'
    return out

def build(profile, uw):
    edges = []; nxt = 3
    if uw: edges.append((0, 2))
    for S, cnt in profile.items():
        for _ in range(cnt):
            for ch in S:
                a = {'u': 0, 'v': 1, 'w': 2}[ch]
                edges.append((a, nxt))
            nxt += 1
    return nxt, edges

def test(profile, uw):
    n, edges = build(profile, uw)
    if len(edges) > 13: return None
    A, B, Bp, E, D = five_types(n, edges, 0, 1, 2)
    L = max(map(len, [A, B, Bp, E, D]))
    def pad(p): return np.pad(p, (0, L - len(p)))
    A, B, Bp, E, D = map(pad, [A, B, Bp, E, D])
    d1 = np.convolve(B + E, Bp + E); d2 = np.convolve(A, D - E)
    L2 = max(len(d1), len(d2))
    direct = np.pad(d1, (0, L2 - len(d1))) - np.pad(d2, (0, L2 - len(d2)))
    a = profile.get('uv', 0); b = profile.get('vw', 0); c = profile.get('uw', 0); dd = profile.get('uvw', 0)
    s = profile.get('u', 0) + profile.get('v', 0) + profile.get('w', 0)
    pred = delta_formula(a, b, c, dd, uw)
    pred = poly_mul(pred, poly_pow([1, 1], 2 * s))
    L3 = max(len(direct), len(pred))
    p1 = np.pad(direct, (0, L3 - len(direct)))
    p2 = np.array(pred + [0] * (L3 - len(pred)), dtype=object)
    match = all(int(p1[i]) == int(p2[i]) for i in range(L3))
    return match, [int(x) for x in direct], pred

if __name__ == '__main__':
    rng = random.Random(int(sys.argv[1]) if len(sys.argv) > 1 else 0)
    subs = ['', 'u', 'v', 'w', 'uv', 'vw', 'uw', 'uvw']
    bad = 0; tested = 0; ex = None; negcoef = 0
    for trial in range(int(sys.argv[2]) if len(sys.argv) > 2 else 120):
        profile = {s: rng.randint(0, 2) for s in subs}
        if sum(profile.values()) == 0: continue
        if sum(profile.values()) > 6: continue
        uw = rng.random() < 0.5
        r = test(profile, uw)
        if r is None: continue
        tested += 1
        match, direct, pred = r
        if not match:
            bad += 1
            if ex is None: ex = {'profile': profile, 'uw': uw, 'direct': direct, 'pred': pred}
        if any(x < 0 for x in pred):
            negcoef += 1
            if ex is None: ex = {'profile': profile, 'uw': uw, 'negcoef': pred}
    print(json.dumps({'tested': tested, 'mismatch': bad, 'neg_coef': negcoef, 'ex': ex}, default=str))
