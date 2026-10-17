"""
R1211 : IS THE RAYLEIGH PROPERTY GRAPHIC-SPECIFIC OR MATROID-GENERAL?

The file (5.2) records "Salez negative association (vertex version positively correlated;
bicircular Rayleigh OPEN)".  R1207-B shows the compensation inequality is exactly the
RAYLEIGH property of the *graphic* matroid's independence polynomial, for disjoint pairs.
Strategy question: is (Ray) true for EVERY matroid, or does it need graphicness?

(Ray)  For a matroid M on E with independence family I(M) and uniform weight t,
       Q(e,f) := (d_e Z)(d_f Z) - Z (d_e d_f Z) >= 0 coefficientwise,  Z = sum_{I indep} t^|I|.
       d_e Z  = sum_{I indep, e not in I, I+e indep} t^|I|
       d_ed_f = sum_{I indep, e,f not in I, I+e+f indep} t^|I|

If (Ray) fails for some non-graphic matroid then graphicness is essential and the proof must
use graph structure (paths/cycles/plane duality), not abstract matroid theory.  If it holds for
all tested matroids, a general matroid theorem is plausible (much stronger route).

Tested: uniform U_{r,n}; Fano F7; non-Fano F7-; Vamos V8 (non-graphic, non-orientable);
Pappus / non-Pappus (if available); direct sums; truncations; the graphic matroids of K4, K5,
K3,3, Petersen (as controls - these MUST pass).
"""
import itertools
from na_comp_rayleigh import trim, pmul, psub


def ray_all_pairs(n, indep):
    """indep: set of frozensets. returns list of (e,f,Qpoly)"""
    indep = set(indep)
    E = list(range(n))
    def Z_of(cond):
        c = [0] * (n + 1)
        for I in indep:
            if cond(I):
                c[len(I)] += 1
        return trim(c)
    Z = Z_of(lambda I: True)
    d1 = {e: Z_of(lambda I, e=e: e not in I and I | {e} in indep) for e in E}
    d2 = {}
    for e, f in itertools.combinations(E, 2):
        d2[(e, f)] = Z_of(lambda I, e=e, f=f: e not in I and f not in I and I | {e, f} in indep)
    out = []
    for e, f in itertools.combinations(E, 2):
        Q = trim(psub(pmul(d1[e], d1[f]), pmul(Z, d2[(e, f)])))
        out.append((e, f, Q))
    return out


# ---------- matroid constructions ----------
def uniform(r, n):
    return {frozenset(S) for k in range(r + 1) for S in itertools.combinations(range(n), k)}

FANO_LINES = [(0,1,2),(0,3,4),(0,5,6),(1,3,5),(1,4,6),(2,3,6),(2,4,5)]

def fano(drop=None):
    lines = [l for l in FANO_LINES if l != drop]
    ind = set()
    for k in range(4):
        for S in itertools.combinations(range(7), k):
            fs = frozenset(S)
            if k == 3 and any(frozenset(l) == fs for l in lines):
                continue
            ind.add(fs)
    return ind

VAMOS_CIRCUITS = [  # Vamos matroid V8: rank 4 on 8 points; circuits = the 5 listed 4-sets + ...
    (0,1,2,3), (0,1,4,5), (2,3,6,7), (4,5,6,7), (0,1,6,7),
]
def vamos():
    """independent sets = all subsets of size<=4 that contain no Vamos circuit;
       (the standard Vamos has these five 4-circuits; every 5-set is dependent)"""
    ind = set()
    circ = [frozenset(c) for c in VAMOS_CIRCUITS]
    for k in range(5):
        for S in itertools.combinations(range(8), k):
            fs = frozenset(S)
            if k == 4 and any(fs == c for c in circ):
                continue
            ind.add(fs)
    return ind

def graphic(edges, nv):
    """independence = acyclic edge sets; ground set = edge indices"""
    m = len(edges)
    ind = set()
    for mask in range(1 << m):
        p = list(range(nv))
        def f(x):
            while p[x] != x:
                p[x] = p[p[x]]; x = p[x]
            return x
        ok = True; S = []
        for i in range(m):
            if (mask >> i) & 1:
                a, b = edges[i]
                ra, rb = f(a), f(b)
                if ra == rb:
                    ok = False; break
                p[ra] = rb; S.append(i)
        if ok:
            ind.add(frozenset(S))
    return ind, m

def trunc(ind, n, r):
    return {I for I in ind if len(I) <= r}

def direct_sum(i1, n1, i2, n2):
    return {frozenset(list(A) + [x + n1 for x in B]) for A in i1 for B in i2}, n1 + n2


K4 = [(0,1),(0,2),(0,3),(1,2),(1,3),(2,3)]
K5 = [(i,j) for i in range(5) for j in range(i+1,5)]
K33 = [(i, 3+j) for i in range(3) for j in range(3)]
PETERSEN_OUT = [(0,1),(1,2),(2,3),(3,4),(4,0)]
PETERSEN_IN = [(5,7),(7,9),(9,6),(6,8),(8,5)]
PETERSEN_SPOKES = [(0,5),(1,6),(2,7),(3,8),(4,9)]
PETERSEN = PETERSEN_OUT + PETERSEN_IN + PETERSEN_SPOKES

cases = []
for r, n in [(1,3),(1,4),(2,3),(2,4),(2,5),(3,5),(3,6),(2,6)]:
    cases.append((f"U_{r},{n}", n, uniform(r, n)))
cases.append(("Fano F7", 7, fano()))
cases.append(("F7- (non-Fano)", 7, fano(drop=(0,1,2))))
cases.append(("Vamos V8", 8, vamos()))
cases.append(("U_2,4 + coloop", *direct_sum(uniform(2,4), 4, uniform(1,1), 1)))
cases.append(("U_2,4 trunc U_3,5", 5, trunc(uniform(3,5), 5, 2)))
for name, edges, nv in [("M(K4)", K4, 4), ("M(K5)", K5, 5), ("M(K3,3)", K33, 6),
                        ("M(Petersen)", PETERSEN, 10)]:
    ind, m = graphic(edges, nv)
    cases.append((name, m, ind))

print(f"{'matroid':22s} {'|E|':>4s} {'pairs':>6s}  {'neg':>4s}  worst-min-coeff  example")
allpass = True
for name, n, ind in cases:
    res = ray_all_pairs(n, ind)
    neg = [(e, f, Q) for e, f, Q in res if min(Q) < 0]
    worst = min((min(Q) for _, _, Q in res), default=0)
    ex = neg[0] if neg else None
    print(f"{name:22s} {n:4d} {len(res):6d}  {len(neg):4d}  {worst:14d}  "
          f"{(str(ex[0])+','+str(ex[1])+' '+str(ex[2])) if ex else ''}")
    if neg:
        allpass = False
print()
print("VERDICT:", "(Ray) holds for ALL tested matroids (graphic and non-graphic)"
      if allpass else
      "(Ray) FAILS for some non-graphic matroid => graphicness is essential")
