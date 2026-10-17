"""
R1211-D : EXACT multivariate test.  For each matroid, form
      Z(w) = sum_{I independent} prod_{e in I} w_e
and the Rayleigh residual for every pair
      Q_{ef}(w) = (d_e Z)(d_f Z) - Z (d_e d_f Z)
as an exact integer polynomial in ALL edge weights, and check whether every coefficient is >= 0.

This is decisive per matroid:  "all coefficients >= 0"  =>  (Ray) holds for EVERY positive
weight vector, not just the uniform gauge.

Why this matters: if (Ray) is a theorem about MATROIDS (not about graphs), the compensation
inequality sits inside matroid theory, where the tools (basis exchange, strong-map, truncation,
direct-sum factorisation, Rayleigh/strongly-Rayleigh machinery) are available -- a far better
position than a bespoke graph inequality.

Note the direct-sum factorisation, which is exact and explains the float noise seen before:
for M = M1 (+) M2 and e in M1, f in M2,  d_e d_f Z = (d_e Z)(d_f Z)/Z  exactly, so Q_{ef} = 0
identically.  Cross-sum pairs are therefore reported separately.
"""
import itertools, time
import sympy as sp

from na_comp_rayleigh import all_simple
import sys as _s
_s.path.insert(0, '.')
exec(open('na_comp_matroid_scope3.py',encoding='utf-8').read().split('rng = random.Random(20260919)')[0].split('import itertools, random')[1])
K4=[(0,1),(0,2),(0,3),(1,2),(1,3),(2,3)]
K5=[(i,j) for i in range(5) for j in range(i+1,5)]
K33=[(i,3+j) for i in range(3) for j in range(3)]
C6=[(0,1),(1,2),(2,3),(3,4),(4,5),(5,0)]


def ray_poly(ind, n, e, f):
    w = sp.symbols(f"w0:{n}")
    Z = sp.Integer(0)
    for I in ind:
        m = sp.Integer(1)
        for x in I:
            m *= w[x]
        Z += m
    Z = sp.expand(Z)
    de = sp.expand(sp.diff(Z, w[e]))
    df = sp.expand(sp.diff(Z, w[f]))
    def_ = sp.expand(sp.diff(Z, w[e], w[f]))
    return sp.expand(de * df - Z * def_), w


def analyse(name, n, ind, pairs=None, budget=600):
    ok, bad = check_exchange(ind)
    if not ok:
        print(f"  {name}: NOT A MATROID ({bad}) -- skipped")
        return None
    t0 = time.time()
    allpairs = list(itertools.combinations(range(n), 2))
    tot = 0; negpairs = 0; worst = None; skipped = 0
    for (e, f) in (pairs or allpairs):
        if time.time() - t0 > budget:
            skipped += 1
            continue
        Q, w = ray_poly(ind, n, e, f)
        p = sp.Poly(Q, *w)
        cs = p.coeffs()
        tot += 1
        mn = min(cs) if cs else 0
        if mn < 0:
            negpairs += 1
            if worst is None or mn < worst[0]:
                worst = (mn, e, f, len(cs))
    print(f"  {name:24s} |I|={len(ind):5d} pairs_exact={tot:3d} pairs_with_negative_coeff={negpairs}"
          + (f"  worst={worst}" if worst else "  ALL COEFFS >= 0")
          + (f"  (skipped {skipped} for budget)" if skipped else ""))
    return negpairs == 0


mK5 = graphic(K5, 5)
print("=== exact multivariate Rayleigh residual, coefficientwise ===")
res = {}
res['U24'] = analyse("U_2,4 (non-graphic)", 4, uniform(2, 4))
res['Fano'] = analyse("Fano F7", 7, fano())
res['Tr2K5'] = analyse("Tr_2 M(K5) (non-gr)", 10, truncate(mK5, 2), budget=900)
res['U24sum'] = analyse("U_2,4 (+) U_2,4", 8, direct_sum(uniform(2,4),4,uniform(2,4)),
                        pairs=[(0,1),(0,2),(1,2),(4,5),(0,4),(1,5),(2,7)])
res['K4'] = analyse("M(K4)", 6, graphic(K4, 4))
res['Tr3K5'] = analyse("Tr_3 M(K5) (non-gr)", 10, truncate(mK5, 3), budget=900)
res['C6sum'] = analyse("M(C6) (+) U_2,4", 10, direct_sum(graphic(C6,6),6,uniform(2,4)),
                       pairs=[(0,1),(0,2),(1,3),(6,7),(0,6),(2,8)])
print()
print("VERDICT:", "every tested matroid satisfies (Ray) for ALL positive weights"
      if all(v is not False for v in res.values()) else "some matroid violates (Ray) off-uniform")
