import sys, itertools, random
sys.path.insert(0, 'research/finiten')
import sympy as sp
from type_engine import five_types, contract_edge

t = sp.symbols('t')
PARTS = [(0, 1, 2), (0, 0, 1), (0, 1, 1), (0, 1, 0), (0, 0, 0)]
IDX = {p: i for i, p in enumerate(PARTS)}


def canon(p):
    d = {}; o = []
    for x in p:
        if x not in d: d[x] = len(d)
        o.append(d[x])
    return tuple(o)


def Mmat():
    M = sp.zeros(5, 5)
    for pi, part in enumerate(PARTS):
        for r in range(4):
            for T in itertools.combinations((0, 1, 2), r):
                blocks = [part[k] for k in T]
                if len(set(blocks)) != len(blocks): continue
                rep = part[T[0]] if T else None
                newp = list(part)
                for k in T: newp = [rep if x == part[k] else x for x in newp]
                M[pi, IDX[canon(tuple(newp))]] += t**r
    return M


M = Mmat(); lam = 1 + 3 * t; Z = M - lam * sp.eye(5)


def Qf(w):
    A_, B_, Bp, E_, D_ = w
    return sp.expand(B_ * Bp + B_ * E_ + Bp * E_ + E_**2 + A_ * E_ - A_ * D_)


def Bil(u, v):
    return sp.expand(Qf([sp.expand(u[i] + v[i]) for i in range(5)]) - Qf(u) - Qf(v))


def vmul(v, Mx):
    return [sp.expand(sum(v[i] * Mx[i, j] for i in range(5))) for j in range(5)]


def nonneg(e):
    return all(c >= 0 for c in sp.Poly(sp.expand(e), t).all_coeffs())


def vec5(pols):
    return [sp.expand(sum(int(c) * t**k for k, c in enumerate(p))) for p in pols]


def delta_coeffs(v0):
    v1 = vmul(v0, Z); v2 = vmul(v1, Z)
    return (sp.expand(Qf(v1) + sp.Rational(1, 2) * Bil(v0, v2)),
            sp.expand(lam * Bil(v0, v1) - sp.Rational(1, 2) * Bil(v0, v2)),
            sp.expand(lam**2 * Qf(v0)))


def phi_coeffs(v0, w0):
    v1 = vmul(v0, Z); v2 = vmul(v1, Z); w1 = vmul(w0, Z); w2 = vmul(w1, Z)
    return (sp.expand(Bil(v1, w1) + sp.Rational(1, 2) * (Bil(v2, w0) + Bil(v0, w2))),
            sp.expand(lam * (Bil(v1, w0) + Bil(v0, w1)) - sp.Rational(1, 2) * (Bil(v2, w0) + Bil(v0, w2))),
            sp.expand(lam**2 * Bil(v0, w0)))


if __name__ == '__main__':
    rng = random.Random(101)
    badD = 0; badP = 0; tested = 0
    for trial in range(200):
        nv = rng.randint(4, 7)
        pairs = [(a, b) for a in range(nv) for b in range(a + 1, nv)]
        pairs = [p for p in pairs if p not in ((0, 1), (1, 2))]
        rng.shuffle(pairs)
        m = min(rng.randint(nv // 2, 12), 12, len(pairs))
        edges = pairs[:m]
        v0 = vec5(five_types(nv, edges, 0, 1, 2))
        A_, B_, C_ = delta_coeffs(v0)
        tested += 1
        if not (nonneg(A_) and nonneg(B_) and nonneg(C_)):
            badD += 1
            if badD <= 3: print('BAD-D', nv, edges, nonneg(A_), nonneg(B_), nonneg(C_), flush=True)
        cand = [i for i, (a, b) in enumerate(edges) if not (a in (0, 1, 2) and b in (0, 1, 2))]
        if cand:
            gi = rng.choice(cand)
            n2, e2, T = contract_edge(nv, edges, gi)
            a0, b0 = edges[gi]
            def img(z):
                return T[a0] if z == b0 else T[z]
            w0 = vec5(five_types(n2, e2, img(0), img(1), img(2)))
            Pa, Pb, Pc = phi_coeffs(v0, w0)
            if not (nonneg(Pa) and nonneg(Pb) and nonneg(Pc)):
                badP += 1
                if badP <= 3: print('BAD-P', nv, edges, gi, nonneg(Pa), nonneg(Pb), nonneg(Pc), flush=True)
    print('cores', tested, 'badDelta', badD, 'badPhi', badP, flush=True)
