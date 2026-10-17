"""
R1211-C : scope of the Rayleigh property -- corrected matroid constructions.

DISCIPLINE (D-102): the first version of this test built Fano / Vamos / S8 from INCOMPLETE
circuit lists (e.g. Fano needs its 7 lines *and* the 7 four-arcs = complements of lines, since
rank 3 forces every 4-set to be dependent).  The exchange-axiom gate caught it: those three
systems are NOT matroids, so their "FAIL" readings were meaningless.  This version only reports
results for systems that pass the exchange axiom, and it builds non-graphic matroids from
operations that preserve the axioms (uniform, direct sum, truncation, Fano-with-14-circuits).

Question: is (Ray)  (d_e Z)(d_f Z) - Z (d_e d_f Z) >= 0  for the INDEPENDENCE polynomial
  (a) true for all positive weights, or only uniform?
  (b) true for all matroids, or only graphic ones?
"""
import itertools, random

from na_comp_rayleigh import trim, pmul, psub

FANO_LINES = [(0,1,2),(0,3,4),(0,5,6),(1,3,5),(1,4,6),(2,3,6),(2,4,5)]

def uniform(r, n):
    return {frozenset(S) for k in range(r+1) for S in itertools.combinations(range(n), k)}

def fano():
    """Fano F7: rank 3 on 7 points.  Circuits = the 7 lines AND the 7 complements of lines
       (4-arcs): every 4-set is dependent, and a 4-set containing no line is a circuit."""
    lines = [frozenset(l) for l in FANO_LINES]
    allpts = frozenset(range(7))
    arcs = [allpts - l for l in lines]
    circ = lines + arcs
    return {frozenset(S) for k in range(4) for S in itertools.combinations(range(7), k)
            if not any(c <= frozenset(S) for c in circ)}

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

def direct_sum(i1, n1, i2):
    return {A | frozenset(x + n1 for x in B) for A in i1 for B in i2}

def truncate(ind, r):
    return {I for I in ind if len(I) <= r}

def check_exchange(ind):
    indset = set(ind); lst = list(indset)
    for A in lst:
        for B in lst:
            if len(A) < len(B):
                if not any((A | {x}) in indset for x in (B - A)):
                    return False, (sorted(A), sorted(B))
    return True, None

def _prod(w, I):
    r = 1.0
    for e in I:
        r *= w[e]
    return r

def ray_min(ind, e, f, w):
    Z = de = df = def_ = 0.0
    for I in ind:
        p = _prod(w, I)
        Z += p
        ie = e in I; iff = f in I
        if not ie and not iff:
            if (I | {e}) in ind: de += p
            if (I | {f}) in ind: df += p
            if (I | {e} | {f}) in ind: def_ += p
        elif ie and not iff:
            if (I | {f}) in ind: df += p
        elif iff and not ie:
            if (I | {e}) in ind: de += p
    return de*df - Z*def_

def ray_uniform_coeffs(ind, n, e, f):
    """coefficientwise in uniform t"""
    Z=[0]*(n+1); de=[0]*(n+1); df=[0]*(n+1); def_=[0]*(n+1)
    for I in ind:
        k=len(I); Z[k]+=1
        ie=e in I; iff=f in I
        if not ie and not iff:
            if (I|{e}) in ind: de[k]+=1
            if (I|{f}) in ind: df[k]+=1
            if (I|{e}|{f}) in ind: def_[k]+=1
        elif ie and not iff:
            if (I|{f}) in ind: df[k]+=1
        elif iff and not ie:
            if (I|{e}) in ind: de[k]+=1
    return trim(psub(pmul(trim(de),trim(df)), pmul(trim(Z),trim(def_))))

rng = random.Random(20260919)
K4=[(0,1),(0,2),(0,3),(1,2),(1,3),(2,3)]
K5=[(i,j) for i in range(5) for j in range(i+1,5)]
K33=[(i,3+j) for i in range(3) for j in range(3)]
C6=[(0,1),(1,2),(2,3),(3,4),(4,5),(5,0)]
mK5=graphic(K5,5)

mats=[
 ("U_2,4 (non-graphic)",4,uniform(2,4)),
 ("U_3,6",6,uniform(3,6)),
 ("U_2,4 + U_2,4 (nongr)",8,direct_sum(uniform(2,4),4,uniform(2,4))),
 ("Fano F7 (14 circuits)",7,fano()),
 ("Tr_2 M(K5) (nongr)",10,truncate(mK5,2)),
 ("Tr_3 M(K5) (nongr)",10,truncate(mK5,3)),
 ("Tr_3 M(K3,3)",9,truncate(graphic(K33,6),3)),
 ("M(K4)",6,graphic(K4,4)),
 ("M(K5)",10,mK5),
 ("M(K3,3)",9,graphic(K33,6)),
 ("M(C6)+U_2,4 (nongr)",10,direct_sum(graphic(C6,6),6,uniform(2,4))),
]

print("=== exchange axiom gate ===")
valid=[]
for name,n,ind in mats:
    ok,bad=check_exchange(ind)
    print(f"  {name:24s} n={n:2d} |I|={len(ind):5d} matroid={ok}" + ("" if ok else f" BAD {bad}"))
    if ok: valid.append((name,n,ind))

print("\n=== independence-Rayleigh, random NON-uniform weights (10^-2..10^2) ===")
for name,n,ind in valid:
    worst=1e18; arg=None; nt=0
    for _ in range(400):
        w=[10**rng.uniform(-2,2) for _ in range(n)]
        for e,f in itertools.combinations(range(n),2):
            v=ray_min(ind,e,f,w); nt+=1
            if v<worst: worst=v; arg=(e,f)
    print(f"  {name:24s} {nt:6d} tests  min residual = {worst:+.6g}  "
          f"{'FAIL' if worst<-1e-9 else 'ok'}" + (f" at pair {arg}" if worst<-1e-9 else ""))

print("\n=== independence-Rayleigh, UNIFORM gauge, coefficientwise ===")
for name,n,ind in valid:
    neg=0; nt=0; worst=None
    for e,f in itertools.combinations(range(n),2):
        Q=ray_uniform_coeffs(ind,n,e,f); nt+=1
        if min(Q)<0:
            neg+=1
            if worst is None: worst=(e,f,Q)
    print(f"  {name:24s} {nt:4d} pairs  negative={neg}" + (f"  e.g. {worst}" if worst else ""))
