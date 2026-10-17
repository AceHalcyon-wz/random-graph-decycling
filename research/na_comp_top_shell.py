"""
R1210 : THE TOP SHELL OF THE COMPENSATION POLYNOMIAL IS A TRANSFER-IMPEDANCE SQUARE.

A connected simple graph on n vertices; terminals p,q,x,y; e1={p,q}, e2={x,y} are NEW edges.
Z=Z_A, N := Z_{-X}Z_{-Y} - Z_BAD*Z  (compensation polynomial, X=[p<->q], Y=[x<->y]).

Claimed identities (M = reduced Laplacian w.r.t. a root, G=M^{-1}, b1,b2 reduced incidences):
  (1)  tau(A+e1)tau(A+e2) - tau(A)tau(A+e1+e2) = tau^2 (b1^T G b2)^2
  (2)  c0 := [t^{2n-4}] N = tau^2 (b1^T G b2)^2 = tau^2 * TI^2      (top shell = perfect square)
  (3)  [t^{n-3}] Z_BAD = tau * ( R(p,q) R(x,y) - (b1^T G b2)^2 )
Proof of (1): det(M+vv^T)=det(M)(1+v^T G v) and the rank-2 matrix determinant lemma
  det(M+B B^T)=det(M) det(I_2 + B^T M^{-1} B), B=[b1 b2].
(2) then follows from (1) plus deg Z_{-*}=n-2, deg Z_BAD=n-3 (the top shell is exactly the
spanning-forest shell, where Z counts spanning trees/2-forests/3-forests, i.e. tau-values).
"""
import itertools, random, sys
import sympy as sp

from na_comp_rayleigh import trim, pmul, psub, all_simple, five_class


def red_lap(nv, edges, root):
    keep = [v for v in range(nv) if v != root]
    ix = {v: i for i, v in enumerate(keep)}
    k = len(keep)
    L = sp.zeros(k, k)
    for a, b in edges:
        if a == b:
            continue
        if a != root:
            L[ix[a], ix[a]] += 1
        if b != root:
            L[ix[b], ix[b]] += 1
        if a != root and b != root:
            L[ix[a], ix[b]] -= 1
            L[ix[b], ix[a]] -= 1
    return L, ix


def red_inc(ix, a, b, root):
    v = sp.zeros(len(ix), 1)          # COLUMN vector (bug fix: sp.zeros(k) is k x k!)
    if a != root:
        v[ix[a], 0] += 1
    if b != root:
        v[ix[b], 0] -= 1
    return v


def qform(v, Gm):
    return sp.simplify((v.T * Gm * v)[0])


def tau_of(nv, edges, root):
    L, _ = red_lap(nv, edges, root)
    return sp.simplify(L.det())


def check_one(nv, A, p, q, x, y, root=0):
    L, ix = red_lap(nv, A, root)
    det = sp.simplify(L.det())
    if det == 0:
        return None                    # A disconnected
    Gi = L.inv()
    b1 = red_inc(ix, p, q, root); b2 = red_inc(ix, x, y, root)
    R1 = qform(b1, Gi); R2 = qform(b2, Gi)
    TI = sp.simplify((b1.T * Gi * b2)[0])
    tA = det; t1 = tau_of(nv, A + [(p, q)], root)
    t2 = tau_of(nv, A + [(x, y)], root); t12 = tau_of(nv, A + [(p, q), (x, y)], root)
    eq1 = sp.simplify((t1 * t2 - tA * t12) - tA ** 2 * TI ** 2) == 0
    eqR = sp.simplify(t1 - tA * (1 + R1)) == 0 and sp.simplify(t2 - tA * (1 + R2)) == 0
    F = five_class(nv, A, p, q, x, y)
    N = trim(psub(pmul(F["notX"], F["notY"]), pmul(F["BAD"], F["Z"])))
    degN = len(N) - 1
    j = 2 * nv - 4                       # the spanning shell of N
    c0 = N[j] if j < len(N) else 0
    eq2 = sp.simplify(sp.nsimplify(c0) - tA ** 2 * TI ** 2) == 0
    # (3): top coefficient of Z_BAD  vs  tau*(R1R2 - TI^2)
    jb = nv - 3                          # spanning 3-forest shell of Z_BAD
    topBAD = F["BAD"][jb] if jb < len(F["BAD"]) else 0
    eq3 = sp.simplify(sp.Rational(topBAD) - tA * (R1 * R2 - TI ** 2)) == 0
    return dict(degN=degN, exp=2 * nv - 4, eq1=eq1, eq2=eq2, eq3=eq3, eqR=eqR, TI=TI,
                c0=c0, sq=tA ** 2 * TI ** 2, topBAD=topBAD, tau=tA)


def run(limit=140):
    rng = random.Random(7)
    cases = []
    for nv in range(4, 6):
        for G in all_simple(nv):
            if 3 <= len(G) <= 8:
                cs = [(a, b, c, d) for a in range(nv) for b in range(nv)
                      for c in range(nv) for d in range(nv) if len({a, b, c, d}) == 4]
                if cs:
                    cases.append((nv, G, rng.choice(cs)))
    rng.shuffle(cases)
    n = f1 = f2 = f3 = fR = degm = 0
    fails = []
    for nv, G, (p, q, x, y) in cases[:limit]:
        r = check_one(nv, G, p, q, x, y)
        if r is None:
            continue
        n += 1
        f1 += (not r["eq1"]); f2 += (not r["eq2"]); f3 += (not r["eq3"])
        fR += (not r["eqR"])
        if r["degN"] != r["exp"]:
            degm += 1
        if not (r["eq1"] and r["eq2"] and r["eq3"] and r["eqR"]) and len(fails) < 6:
            fails.append((nv, G, (p, q, x, y), r))
    print(f"R1210: {n} connected instances tested "
          f"(deg N != 2n-4 in {degm}: those are shells where the top layer cancels)")
    print(f"   (1) tau-submodularity = tau^2*TI^2   : failures {f1}")
    print(f"   (2) c0 = tau^2*TI^2 (top shell)      : failures {f2}  [only meaningful if degN=2n-4]")
    print(f"   (3) top Z_BAD = tau(R1R2-TI^2)       : failures {f3}")
    print(f"   resistance sanity t1=tau(1+R1)       : failures {fR}")
    for f in fails:
        print("   FAIL", f[0], f[1], f[2], {k: v for k, v in f[3].items() if k in
                                             ('eq1', 'eq2', 'eq3', 'degN', 'exp', 'c0', 'sq')})
    return f1 == f2 == f3 == fR == 0


if __name__ == "__main__":
    run(int(sys.argv[1]) if len(sys.argv) > 1 else 140)
