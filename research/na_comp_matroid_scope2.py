"""
R1211-B : scope of the Rayleigh property -- matroid-general or graphic-specific?
          and: uniform weights only, or all positive weights?

R1207 needs only the UNIFORM gauge (all edge weights = t = e^{beta*}), but if the property
holds for ALL positive weights on ALL matroids then a general matroid-theoretic proof is
plausible (much stronger route than anything graph-specific).

S8 = the unique minimal non-Rayleigh matroid (Choe-Oxley-Suri-Yan): rank 4 on 8 points with
the 12 four-element circuits listed below.  It is the standard obstruction for the BASIS
Rayleigh property.  We test whether the INDEPENDENCE version also fails on it.

Checks:
  (i)  exchange axiom for each constructed independence system (so we are really testing matroids)
  (ii) basis-Rayleigh residual on S8 at many random weights  (expected to FAIL => S8 is correct)
  (iii) independence-Rayleigh residual at many random weights, for all test matroids
  (iv) independence-Rayleigh coefficientwise in uniform t (already done in R1211, re-checked)
"""
import itertools, random

from na_comp_rayleigh import trim, pmul, psub

S8_CIRCUITS = [
    (0,1,4,5),(0,1,6,7),(2,3,4,5),(2,3,6,7),
    (0,2,4,6),(0,2,5,7),(1,3,4,6),(1,3,5,7),
    (0,3,4,7),(0,3,5,6),(1,2,4,7),(1,2,5,6),
]

def from_circuits(n, circuits, rank=None):
    """independent = subsets containing no circuit"""
    circ = [frozenset(c) for c in circuits]
    ind = set()
    for k in range(n + 1):
        for S in itertools.combinations(range(n), k):
            fs = frozenset(S)
            if any(c <= fs for c in circ):
                continue
            ind.add(fs)
    return ind

def uniform(r, n):
    return {frozenset(S) for k in range(r + 1) for S in itertools.combinations(range(n), k)}

def graphic(edges, nv):
    m = len(edges); ind = set()
    for mask in range(1 << m):
        p = list(range(nv))
        def f(x):
            while p[x] != x:
                p[x] = p[p[x]]; x = p[x]
            return x
        ok = True; S = []
        for i in range(m):
            if (mask >> i) & 1:
                a, b = edges[i]; ra, rb = f(a), f(b)
                if ra == rb:
                    ok = False; break
                p[ra] = rb; S.append(i)
        if ok:
            ind.add(frozenset(S))
    return ind

def check_exchange(ind):
    ind = list(ind)
    for A in ind:
        for B in ind:
            if len(A) < len(B):
                ok = any((A | {x}) in set(ind) for x in (B - A))
                if not ok:
                    return False, (A, B)
    return True, None

def independence_poly(ind, n, w):
    return sum(_prod(w, I) for I in ind)

def _prod(w, I):
    r = 1.0
    for e in I:
        r *= w[e]
    return r

def ray_min(ind, n, e, f, w):
    """(d_e Z)(d_f Z) - Z (d_e d_f Z) at weights w;  d_e Z = sum over I indep, e,f not in I,
       I+e indep  of prod w  (i.e. derivative w.r.t. w_e)."""
    Z = 0.0; de = 0.0; df = 0.0; def_ = 0.0
    indset = ind
    for I in indset:
        p = _prod(w, I)
        Z += p
        if e not in I and f not in I:
            if (I | {e}) in indset:
                de += p
            if (I | {f}) in indset:
                df += p
            if (I | {e} | {f}) in indset:
                def_ += p
        elif e not in I and f in I:
            if (I | {e}) in indset:
                de += p
        elif f not in I and e in I:
            if (I | {f}) in indset:
                df += p
    return de * df - Z * def_

def basis_ray_min(bases, n, e, f, w):
    Z = 0.0; de = 0.0; df = 0.0; def_ = 0.0
    bs = set(bases)
    for B in bs:
        p = _prod(w, B)
        Z += p
        if e in B and f in B:
            def_ += p / (w[e] * w[f])
            de += p / w[e]; df += p / w[f]
        elif e in B:
            de += p / w[e]
        elif f in B:
            df += p / w[f]
    return de * df - Z * def_

rng = random.Random(11)
K4 = [(0,1),(0,2),(0,3),(1,2),(1,3),(2,3)]
K5 = [(i,j) for i in range(5) for j in range(i+1,5)]
K33 = [(i,3+j) for i in range(3) for j in range(3)]

mats = [
    ("U_2,4", 4, uniform(2,4)),
    ("U_3,6", 6, uniform(3,6)),
    ("Fano F7", 7, from_circuits(7, [c for c in
        [(0,1,2),(0,3,4),(0,5,6),(1,3,5),(1,4,6),(2,3,6),(2,4,5)]])),
    ("Vamos V8", 8, from_circuits(8, [(0,1,2,3),(0,1,4,5),(2,3,6,7),(4,5,6,7),(0,1,6,7)])),
    ("S8", 8, from_circuits(8, S8_CIRCUITS)),
    ("M(K4)", 6, graphic(K4,4)),
    ("M(K5)", 10, graphic(K5,5)),
    ("M(K3,3)", 9, graphic(K33,6)),
]

print("== (i) exchange axiom ==")
for name, n, ind in mats:
    ok, bad = check_exchange(ind)
    print(f"   {name:12s} matroid: {ok}" + ("" if ok else f"  counterexample {bad}"))

print("\n== (ii) BASIS-Rayleigh on S8 (expect failure somewhere => S8 correct) ==")
S8 = from_circuits(8, S8_CIRCUITS)
bases = [B for B in S8 if len(B) == 4]
print(f"   S8 has {len(bases)} bases (rank 4)")
worst = 1e9; arg = None
for _ in range(4000):
    w = [10 ** rng.uniform(-1.5, 1.5) for _ in range(8)]
    for e, f in itertools.combinations(range(8), 2):
        v = basis_ray_min(bases, 8, e, f, w)
        if v < worst:
            worst = v; arg = (e, f, [round(x,3) for x in w])
print(f"   min basis-Rayleigh residual over 4000 random weight vectors: {worst:.6g} at {arg}")

print("\n== (iii) INDEPENDENCE-Rayleigh at random non-uniform weights ==")
for name, n, ind in mats:
    worst = 1e18; arg = None; ntest = 0
    for _ in range(700):
        w = [10 ** rng.uniform(-2, 2) for _ in range(n)]
        for e, f in itertools.combinations(range(n), 2):
            v = ray_min(ind, n, e, f, w)
            ntest += 1
            if v < worst:
                worst = v; arg = (e, f, [round(x,4) for x in w])
    flag = "FAIL" if worst < -1e-9 else "ok"
    print(f"   {name:12s} {ntest:7d} (weights,pairs) tested; min residual = {worst:+.6g}  [{flag}]"
          + (f"  at {arg}" if worst < -1e-9 else ""))
