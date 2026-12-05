"""R1940 gates: VC-3 edge monotonicity and (BL) for edges with exactly one terminal endpoint.

c(H) = prod_z M_{S_z} c(G_0), G_0 = terminal-triangle base graph.
Edge g=(t,z): H-g replaces M_{S_z} by M_{S_z - t}; H/g contracts z into t,
turning z's other terminal edges into terminal-terminal edges of the base.
"""
import itertools, random, sys
import sympy as sp
sys.path.insert(0, 'research/finiten')
from type_engine import five_types

t = sp.symbols('t')
PARTS3 = [(0, 1, 2), (0, 0, 1), (0, 1, 1), (0, 1, 0), (0, 0, 0)]
IDX3 = {p: i for i, p in enumerate(PARTS3)}

def canon(p):
    m = {}; o = []
    for x in p:
        if x not in m: m[x] = len(m)
        o.append(m[x])
    return tuple(o)

def join3(part, T):
    if len(T) <= 1: return tuple(part)
    labs = {part[s] for s in T}; lab = part[min(T)]
    return canon(tuple(lab if part[i] in labs else part[i] for i in range(3)))

def indep(part, T):
    return len({part[s] for s in T}) == len(T)

def J3(T):
    M = sp.zeros(5, 5)
    for pi, p in enumerate(PARTS3):
        if indep(p, T): M[IDX3[join3(p, T)], pi] += 1
    return M

def M_of(S):
    M = sp.zeros(5, 5)
    for k in range(len(S) + 1):
        for T in itertools.combinations(sorted(S), k):
            M = M + t ** k * J3(T)
    return M

def Q(c):
    a, b, bp, e, d = c
    return sp.expand((b + e) * (bp + e) - a * (d - e))

SUBS = [(0,), (1,), (2,), (0, 1), (0, 2), (1, 2), (0, 1, 2)]
MS = {S: M_of(S) for S in SUBS}

def basec(extra=()):
    eng = five_types(3, list(extra), 0, 1, 2)
    return [sum(sp.Integer(int(co)) * t ** k for k, co in enumerate(p)) for p in eng]

def cvec(counts, base=()):
    c = sp.Matrix(5, 1, basec(base))
    for S, k in zip(SUBS, counts):
        for _ in range(k):
            c = MS[S] * c
    return c

def nonneg(expr):
    e = sp.expand(expr)
    if e == 0: return True
    return all(c >= 0 for c in sp.Poly(e, t).all_coeffs())

def pick(counts):
    cands = [(i, tt) for i, S in enumerate(SUBS) for tt in S if counts[i] > 0]
    return cands

def run(trials=150, seed=17):
    rng = random.Random(seed)
    tot = bad = 0
    tot2 = bad2 = 0
    for _ in range(trials):
        counts = [rng.choice([0, 0, 1, 1, 2, 3]) for _ in SUBS]
        base = []
        if rng.random() < 0.5: base.append((0, 1))
        if rng.random() < 0.5: base.append((1, 2))
        if rng.random() < 0.4: base.append((0, 2))
        cands = pick(counts)
        if not cands: continue
        i0, tt = rng.choice(cands); S = SUBS[i0]
        cnt2 = counts[:]; cnt2[i0] -= 1
        S2 = tuple(x for x in S if x != tt)
        if S2 == ():
            cHg = cvec(cnt2, base)
        else:
            cnt3 = counts[:]; cnt3[i0] -= 1; cnt3[SUBS.index(S2)] += 1
            cHg = cvec(cnt3, base)
        cH = cvec(counts, base)
        dD = sp.expand(Q(list(cH)) - Q(list(cHg)))
        tot2 += 1
        if not nonneg(dD):
            bad2 += 1; print('EDGE DIFF NEG', counts, S, tt, base)
        others = [x for x in S if x != tt]
        cHg2 = cvec(cnt2, list(base) + [(tt, x) for x in others])
        Phi = sp.cancel((Q(list(cH)) - Q(list(cHg)) + t ** 2 * Q(list(cHg2))) / t)
        tot += 1
        if not nonneg(Phi):
            bad += 1
            if bad <= 3: print('PHI NEG', counts, S, tt, base)
    print('edge monotonicity checks', tot2, 'violations', bad2)
    print('VC-3 (BL) checks', tot, 'violations', bad)

if __name__ == '__main__':
    run()
