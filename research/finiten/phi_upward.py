"""R1949: Phi upward closure under terminal-attached extensions (any H; engine gate).
Identity: for H VC-3 and a new vertex v adjacent only to S subset {u,v,w},
  Phi(H+v,g) = (1+K t)^2 Phi(H,g) + [R(H) - R(H-g) + t^2 R(H/g)]/t,
where R(c) = A^2 t^2 (1+t)^2 + 2 A E t^2 (2t+1) [S contains {u,w} and |S|=2],
             A^2 t^2 (1+t)^2 + 2 A E t^2 (3t+1) [S = {u,v,w}], else 0.
Since R = alpha(t) A^2 + beta(t) A E with alpha,beta >= 0, the bracket equals
  2 B_R(c(H-g), c(H/g)) + 2t R(c(H/g)) >= 0,
so Phi(H+v,g) >= Phi(H,g) given Phi >= 0 (R1940-A).
"""
import sys, random
sys.path.insert(0, 'research/finiten')
from type_engine import five_types, delta_poly

t = None

def dpol(n, edges):
    return [int(x) for x in delta_poly(n, edges, 0, 1, 2)[0]]

def ftypes(n, edges):
    return [[int(x) for x in p] for p in five_types(n, edges, 0, 1, 2)]

def padd(a, b):
    L = max(len(a), len(b)); return [(a[i] if i < len(a) else 0) + (b[i] if i < len(b) else 0) for i in range(L)]

def psub(a, b):
    L = max(len(a), len(b)); return [(a[i] if i < len(a) else 0) - (b[i] if i < len(b) else 0) for i in range(L)]

def pmul(a, b):
    out = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                out[i + j] += x * y
    return out

def shift(a, k): return [0] * k + a

def nonneg(a): return all(c >= 0 for c in a)

def contract(n, edges, gi):
    a, b = edges[gi]
    mp = {x: x for x in range(n)}; mp[b] = a
    order = [x for x in range(n) if x != b]; idx = {x: i for i, x in enumerate(order)}
    e2 = []
    for i, (x, y) in enumerate(edges):
        if i == gi: continue
        x2, y2 = mp[x], mp[y]
        if x2 == y2: continue
        e2.append((idx[x2], idx[y2]))
    return len(order), e2

def Rvec(n, edges, S):
    if S == (0, 2):
        coefAE = [0, 0, 2, 4]
    elif S == (0, 1, 2):
        coefAE = [0, 0, 2, 6]
    else:
        return [0]
    A, B, Bp, E, D = ftypes(n, edges)
    term1 = pmul(pmul(A, A), [0, 0, 1, 2, 1])
    term2 = pmul(pmul(A, E), coefAE)
    return padd(term1, term2)

def run(trials=250, seed=83):
    rng = random.Random(seed)
    subs = [(0,), (1,), (2,), (0,1), (0,2), (1,2), (0,1,2)]
    bad_id = bad_mono = tot = totm = 0
    for _ in range(trials):
        k = rng.randint(1, 3); n0 = 3 + k
        edges = []
        for z in range(3, n0):
            S = rng.choice(subs)
            for s in S: edges.append((s, z))
        for _ in range(rng.randint(1, 2)):
            a = rng.choice(range(3, n0)); b = rng.choice(range(3, n0))
            if a != b: edges.append((a, b))
        if not edges or len(edges) > 8: continue
        cand = [i for i, (a, b) in enumerate(edges) if (a < 3) != (b < 3)]
        if not cand: continue
        gi = rng.choice(cand); a, b = edges[gi]
        n2, e2 = contract(n0, edges, gi)
        e3 = [e for i, e in enumerate(edges) if i != gi]
        Sphi = psub(padd(dpol(n0, edges), shift(dpol(n2, e2), 2)), dpol(n0, e3))
        if Sphi[0] != 0: continue
        PhiH = Sphi[1:]
        S = rng.choice(subs); kk = len(S)
        nv = n0
        edgesV = edges + [(nv, s) for s in S]
        e3v = e3 + [(nv, s) for s in S]
        nv2, e2v = contract(nv + 1, edgesV, gi)
        Sv = psub(padd(dpol(nv + 1, edgesV), shift(dpol(nv2, e2v), 2)), dpol(nv + 1, e3v))
        if Sv[0] != 0: continue
        PhiHv = Sv[1:]
        tot += 1
        RH = Rvec(n0, edges, S); RHg = Rvec(n0, e3, S); RHq = Rvec(n2, e2, S)
        Rbr = psub(padd(RH, shift(RHq, 2)), RHg)
        if Rbr[0] != 0:
            bad_id += 1; continue
        pred = pmul([1, kk], [1, kk])
        L1 = pmul(pred, PhiH)
        L2 = Rbr[1:]
        L = max(len(PhiHv), len(L1), len(L2))
        pad = lambda x: x + [0] * (L - len(x))
        if not nonneg(psub(psub(pad(PhiHv), pad(L1)), pad(L2))):
            bad_id += 1
        if nonneg(PhiH):
            M = max(len(PhiHv), len(PhiH))
            pad2 = lambda x: x + [0] * (M - len(x))
            mon = psub(pad2(PhiHv), pad2(PhiH))
            totm += 1
            if not nonneg(mon): bad_mono += 1
    print('identity tests', tot, 'fail', bad_id)
    print('monotonicity tests', totm, 'fail', bad_mono)

if __name__ == '__main__':
    run()
