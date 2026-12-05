# -*- coding: utf-8 -*-
"""R1516-D: rank of the 15 symmetric bucket functionals over instances.

Question: is the signed representation S = c_SI - c_T1T2 - c_PS - c_PT1 - c_PT2 - c_PP
the UNIQUE linear identity among symmetric bucket counts?  If the 15 columns span R^15,
then no alternative (in particular no nonneg) linear certificate exists.
"""
import json, random
from fractions import Fraction

CLS = [("S", "S"), ("S", "T1"), ("S", "T2"), ("S", "P"), ("S", "I"),
       ("T1", "T1"), ("T1", "T2"), ("T1", "P"), ("T1", "I"),
       ("T2", "T2"), ("T2", "P"), ("T2", "I"),
       ("P", "P"), ("P", "I"), ("I", "I")]

def sym_vector(cnt):
    """cnt: dict ordered pair -> count. Return vector over 15 symmetric classes."""
    v = []
    for (x, y) in CLS:
        if x == y:
            v.append(cnt.get((x, y), 0))
        else:
            v.append(cnt.get((x, y), 0) + cnt.get((y, x), 0))
    return v

def bucket_vector(n, E, g, a, b):
    m = len(E)
    cnt = {}
    for mask in range(1 << m):
        pa = list(range(n)); pb = list(range(n)); ok = True
        for i in range(m):
            u, v = E[i]
            p = pa if (mask >> i) & 1 else pb
            x = u
            while p[x] != x: p[x] = p[p[x]]; x = p[x]
            y = v
            while p[y] != y: p[y] = p[p[y]]; y = p[y]
            if x == y:
                ok = False; break
            p[x] = y
        if not ok: continue
        def conn(p, x, y):
            while p[x] != x: p[x] = p[p[x]]; x = p[x]
            while p[y] != y: p[y] = p[p[y]]; y = p[y]
            return x == y
        xa = conn(pa, g, a); ya = conn(pa, g, b); za = conn(pa, a, b)
        xb = conn(pb, g, a); yb = conn(pb, g, b); zb = conn(pb, a, b)
        tA = "I" if (xa and ya) else ("T1" if xa else ("T2" if ya else ("P" if za else "S")))
        tB = "I" if (xb and yb) else ("T1" if xb else ("T2" if yb else ("P" if zb else "S")))
        cnt[(tA, tB)] = cnt.get((tA, tB), 0) + 1
    return sym_vector(cnt), cnt

def rank_rows(rows):
    """Exact rank over Q of integer matrix (Gaussian elimination with Fractions)."""
    M = [[Fraction(x) for x in r] for r in rows]
    R = len(M)
    if R == 0: return 0
    C = len(M[0]); rank = 0
    for c in range(C):
        piv = None
        for r in range(rank, R):
            if M[r][c] != 0:
                piv = r; break
        if piv is None: continue
        M[rank], M[piv] = M[piv], M[rank]
        inv = M[rank][c]
        M[rank] = [x / inv for x in M[rank]]
        for r in range(R):
            if r != rank and M[r][c] != 0:
                f = M[r][c]
                M[r] = [a - f * b for a, b in zip(M[r], M[rank])]
        rank += 1
        if rank == R: break
    return rank

def main():
    random.seed(1516)
    rows = []
    n = 5
    poss = [(i, j) for i in range(n) for j in range(i + 1, n)]
    for mask in range(1 << len(poss)):
        E = [poss[i] for i in range(len(poss)) if (mask >> i) & 1]
        if not (3 <= len(E) <= 9): continue
        v, cnt = bucket_vector(n, E, 0, 1, 2)
        rows.append(v)
    for n in (6, 7):
        poss = [(i, j) for i in range(n) for j in range(i + 1, n)]
        for _ in range(120):
            mm = random.randint(4, min(10, len(poss)))
            E = random.sample(poss, mm)
            trip = tuple(random.sample(range(n), 3))
            v, cnt = bucket_vector(n, E, *trip)
            rows.append(v)
    r = rank_rows(rows)
    print("instances:", len(rows), "rank(15 cols):", r)
    # S functional in symmetric coordinates: +1 on (S,I); -1 on (T1,T2),(P,T1),(P,T2),(P,S),(P,P)
    H = Fraction(1, 2)
    a = []
    for (x, y) in CLS:
        c = Fraction(0)
        if (x, y) == ("S", "I"): c = H            # sym entry = c_SI + c_IS = 2 c_SI
        elif (x, y) == ("T1", "T2"): c = -H       # sym entry = 2 c_T1T2
        elif (x, y) in (("T1", "P"), ("T2", "P"), ("S", "P")): c = -H
        elif (x, y) == ("P", "P"): c = Fraction(-1)
        a.append(c)
    # verify a . v == S for all rows
    bad = 0
    for v in rows:
        val = sum(ai * vi for ai, vi in zip(a, v))
        Sval = v[CLS.index(("S", "I"))] * Fraction(1, 2) - v[CLS.index(("T1", "T2"))] * Fraction(1, 2)                - v[CLS.index(("S", "P"))] * Fraction(1, 2) - v[CLS.index(("T1", "P"))] * Fraction(1, 2)                - v[CLS.index(("T2", "P"))] * Fraction(1, 2) - v[CLS.index(("P", "P"))]
        if val != Sval:
            bad += 1
    print("sym-coeff identity mismatches:", bad)
    print("S functional sym-coeffs:", dict(zip([str(c) for c in CLS], a)))
    # test uniqueness: is any other coefficient vector giving same values? = nullspace dim
    print("nullspace dim of 15 columns =", 15 - r)
    with open("research/r1516d_rank.json", "w", encoding="utf-8") as f:
        json.dump({"instances": len(rows), "rank": r, "nullspace_dim": 15 - r, "ident_mismatch": bad, "S_sym_coeffs": [[str(c), str(a[i])] for i, c in enumerate(CLS)]}, f, ensure_ascii=False)

if __name__ == "__main__":
    main()