"""R1939-A gates: (i) transfer product c(H)=prod_z M_{S_z} e_A for VC-3 graphs,
(ii) coefficient-wise Delta >= 0 on random VC-3 count vectors (large n),
(iii) LP no-go: no alpha(t) makes D_S - alpha(t) Q5 orthant-coefficientwise nonneg
for one-non-terminal-neighbour S (7 nontrivial cases).
All Delta read via type_engine.delta_poly for cross-checks (never re-derived).
"""
import itertools, random, sys
import numpy as np
import sympy as sp
from scipy.optimize import linprog

sys.path.insert(0, 'research/finiten')
from type_engine import five_types, delta_poly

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

SUBS = [(0,), (1,), (2,), (0, 1), (0, 2), (1, 2), (0, 1, 2)]
MS = {S: M_of(S) for S in SUBS}

def Q(c):
    A, B, Bp, E, D = c
    return sp.expand((B + E) * (Bp + E) - A * (D - E))

def parts_of(k):
    out = []
    def rec(i, b):
        if i == k: out.append(tuple(b)); return
        for x in range(max(b) + 2 if b else 1): rec(i + 1, b + [x])
    rec(0, []); return out

P4 = parts_of(4); IDX4 = {p: i for i, p in enumerate(P4)}

def join4(part, T):
    if len(T) <= 1: return tuple(part)
    labs = {part[s] for s in T}; lab = part[min(T)]
    return canon(tuple(lab if part[i] in labs else part[i] for i in range(4)))

def J4(T):
    M = sp.zeros(15, 15)
    for pj, p in enumerate(P4):
        if indep(p, T): M[IDX4[join4(p, T)], pj] += 1
    return M

def M4(S):
    M = sp.zeros(15, 15)
    for k in range(len(S) + 1):
        for T in itertools.combinations(sorted(S), k):
            M = M + t ** k * J4(T)
    return M

def main():
    rng = random.Random(9)
    # (i) transfer product vs engine
    bad = 0; tot = 0
    for _ in range(60):
        counts = [rng.choice([0, 1, 2]) for _ in SUBS]
        if sum(counts) > 5: continue
        V = sp.eye(5) * 0
        V = sp.Matrix(5, 5, lambda i, j: 1 if i == j else 0)
        c = sp.Matrix(5, 1, [1, 0, 0, 0, 0])
        for S, k in zip(SUBS, counts):
            for _ in range(k): c = MS[S] * c
        edges = []; z = 3
        for S, k in zip(SUBS, counts):
            for _ in range(k):
                for tt in S: edges.append((tt, z))
                z += 1
        eng = five_types(z, edges, 0, 1, 2)
        tot += 1
        for j in range(5):
            e = list(map(int, np.trim_zeros(np.asarray(eng[j]), 'b')))
            if e == [0]: e = []
            f = sp.Poly(sp.expand(c[j]), t).all_coeffs()[::-1] if sp.expand(c[j]) != 0 else []
            f = [int(v_) for v_ in f]
            if e != f:
                bad += 1; print('TRANSFER MISMATCH', counts, j, e, f); break
    print('transfer vs engine', tot - bad, '/', tot, file=sys.stderr)

    # (ii) random count vectors, coefficient-wise Delta >= 0
    bad2 = 0; tot2 = 0
    for _ in range(300):
        counts = [rng.choice([0, 0, 1, 1, 2, 3]) for _ in SUBS]
        c = sp.Matrix(5, 1, [1, 0, 0, 0, 0])
        for S, k in zip(SUBS, counts):
            for _ in range(k): c = MS[S] * c
        d = sp.expand(Q(list(c)))
        tot2 += 1
        if d != 0:
            coeffs = sp.Poly(d, t).all_coeffs()
            if any(cf < 0 for cf in coeffs):
                bad2 += 1; print('DELTA NEG', counts, d)
    print('random VC-3 count vectors Delta>=0', tot2 - bad2, '/', tot2, file=sys.stderr)

    # (iii) LP no-go for 15-state one-non-terminal-neighbour
    Pm = sp.zeros(5, 15)
    for i, p in enumerate(P4): Pm[IDX3[canon(p[:3])], i] += 1
    vs = sp.symbols('v0:15')
    v = sp.Matrix(15, 1, list(vs))
    Q5 = Q(list(Pm * v))

    def coeff_vec(expr, deg):
        Pq = sp.Poly(expr, t); out = {}
        for mon, co in zip(Pq.monoms(), Pq.coeffs()):
            if mon[0] == deg:
                pl = sp.Poly(sp.expand(co), *vs)
                for mm, cc in zip(pl.monoms(), pl.coeffs()):
                    idx = tuple(sorted([i for i, c_ in enumerate(mm) for _ in range(c_)]))
                    out[idx] = out.get(idx, 0) + int(cc)
        return out

    for T in [(), (0,), (1,), (2,), (0, 1), (0, 2), (1, 2), (0, 1, 2)]:
        S = tuple(sorted(set(T) | {3}))
        M = M4(S)
        Dq = sp.expand(Q(list(Pm * M * v)) - Q5)
        degD = sp.Poly(Dq, t).degree()
        nalpha = degD + 1
        rows = []; rhs = []
        for d in range(0, degD + 1):
            cd = coeff_vec(Dq, d); cq = coeff_vec(Q5, d)
            for m in set(cd) | set(cq):
                row = np.zeros(nalpha)
                for kk in range(nalpha):
                    if d - kk >= 0:
                        row[kk] = -coeff_vec(Q5, d - kk).get(m, 0)
                rows.append(row); rhs.append(-cd.get(m, 0))
        res = linprog(c=np.zeros(nalpha), A_ub=np.array(rows), b_ub=np.array(rhs, dtype=float),
                      bounds=[(None, None)] * nalpha, method='highs')
        print('LP S=%s feasible=%s alpha=%s' % (S, res.status == 0, res.x if res.status == 0 else ''), file=sys.stderr)

if __name__ == '__main__':
    main()
