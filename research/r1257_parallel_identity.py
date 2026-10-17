"""
R1257. Parallel composition (2-sum) identity for Delta_ef -- the P-step companion
of the degree-2 suppression identity (R1254b).

Let G = N1 ||_{ab} N2 : N1, N2 have common vertices exactly {a,b} and disjoint
edge sets, and e,f are edges of N1.  Write, for a two-terminal network N with
terminals a,b and distinguished edges e,f,
    A^xy(N) = sum over forests F of N with (e in F)=x, (f in F)=y, a NOT~ b in F
              of prod_{g in F \ {e,f}} w_g,
    B^xy(N) = same with a ~ b in F,
    Z(N) = total forest polynomial,  Zhat(N) = sum over forests with a NOT~ b.
Because a forest of G splits as F1 sqcup F2 and the only forbidden combination
is "a~b on both sides",
    Z_xy(G) = A^xy(N1)*Z(N2) + B^xy(N1)*Zhat(N2),
hence with Delta^A = A^10 A^01 - A^00 A^11, Delta^B = B^10 B^01 - B^00 B^11,
C = A^10 B^01 + B^10 A^01 - A^00 B^11 - B^00 A^11:
    Delta_G(e,f) = Z2^2 * Delta^A_1 + Z2 * Zhat2 * C_1 + Zhat2^2 * Delta^B_1.
Value form: Delta_G = Z2^2 * [ Delta^A_1 + rho*C_1 + rho^2*Delta^B_1 ],  rho = Zhat2/Z2.
KEY: rho = P(a NOT~ b) lies in [0,1] -- the P-step needs positivity of a quadratic
only on a BOUNDED interval, unlike the S-step (R1254c(ii)) which needed the full
half-line.  Exact Fractions; ASCII only (D-79).
"""
import sys
from fractions import Fraction
import random, itertools
sys.path.insert(0, '.')
from research.r1254b_series_identity import delta_num


def forests_class(n, edges, wlist, ie, jf, a, b):
    """dict cls -> [A, B]: A = weight of forests with a NOT~ b, B = with a ~ b.
    cls bit0 = (e in F), bit1 = (f in F); pass ie=jf=-1 when N has no e,f."""
    m = len(edges)
    parent = list(range(n))
    res = {c: [Fraction(0), Fraction(0)] for c in range(4)}

    def find(t):
        while parent[t] != t:
            t = parent[t]
        return t

    def rec(i, cls, acc):
        if i == m:
            res[cls][1 if find(a) == find(b) else 0] += acc
            return
        rec(i + 1, cls, acc)
        p, q = edges[i]
        rp, rq = find(p), find(q)
        if rp != rq:
            parent[rq] = rp
            if i == ie:
                rec(i + 1, cls | 1, acc)
            elif i == jf:
                rec(i + 1, cls | 2, acc)
            else:
                rec(i + 1, cls, acc * wlist[i])
            parent[rq] = rq

    rec(0, 0, Fraction(1))
    return res


def check(name, n, Efull, Wfull, a, b, E1, e, f):
    ieG = Efull.index(e); jfG = Efull.index(f)
    lhs = delta_num(n, Efull, [Wfull[g] for g in Efull], ieG, jfG)
    ie1 = E1.index(e); jf1 = E1.index(f)
    cls1 = forests_class(n, E1, [Wfull[g] for g in E1], ie1, jf1, a, b)
    E2 = [g for g in Efull if g not in E1]
    cls2 = forests_class(n, E2, [Wfull[g] for g in E2], -1, -1, a, b)
    Zhat2 = cls2[0][0]
    Z2 = cls2[0][0] + cls2[0][1]
    A = {c: cls1[c][0] for c in range(4)}
    B = {c: cls1[c][1] for c in range(4)}
    dA = A[1] * A[2] - A[0] * A[3]
    dB = B[1] * B[2] - B[0] * B[3]
    C = A[1] * B[2] + B[1] * A[2] - A[0] * B[3] - B[0] * A[3]
    rhs = Z2 * Z2 * dA + Z2 * Zhat2 * C + Zhat2 * Zhat2 * dB
    rho = Zhat2 / Z2 if Z2 != 0 else None
    ok = (lhs == rhs)
    print("  %-12s a=%d b=%d e=%s f=%s  LHS=%s RHS=%s rho=%s  %s"
          % (name, a, b, e, f, lhs, rhs,
             ("%.4f" % float(rho)) if rho is not None else "n/a",
             "OK" if ok else "MISMATCH"), flush=True)
    return ok


def main():
    rng = random.Random(20261014)
    # (name, n, full edges, terminals a,b, N1 edges, pairs to test)
    C4 = [(0, 1), (1, 2), (2, 3), (3, 0)]
    L3 = [(0, 1), (1, 2), (3, 4), (4, 5), (0, 3), (1, 4), (2, 5)]
    L4 = [(0, 1), (1, 2), (2, 3), (4, 5), (5, 6), (6, 7),
          (0, 4), (1, 5), (2, 6), (3, 7)]
    dia = [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3)]
    K23 = [(i, 2 + j) for i in range(2) for j in range(3)]
    th = [(0, 1), (0, 4), (4, 1), (0, 5), (5, 1), (0, 6), (6, 7), (7, 1)]
    cases = [
        ("C4", 4, C4, 0, 2, [(0, 1), (1, 2)], [(0, 1), (1, 2)]),
        ("C5", 5, [(i, (i + 1) % 5) for i in range(5)], 0, 2, [(0, 1), (1, 2)],
         [(0, 1), (1, 2)]),
        ("L3", 6, L3, 1, 4, [(0, 1), (0, 3), (1, 4), (3, 4)],
         [(0, 1), (0, 3), (1, 4), (3, 4), (2, 5)]),
        ("L4", 8, L4, 1, 5, [(0, 1), (0, 4), (1, 5), (4, 5)],
         [(0, 1), (0, 4), (4, 5), (3, 7)]),
        ("diamond", 4, dia, 0, 1, [(0, 1), (0, 2), (1, 2)], [(0, 2), (1, 2), (0, 1)]),
        ("K23", 5, K23, 0, 1, [(0, 2), (1, 2)], [(0, 2), (1, 2)]),
        ("theta", 8, th, 0, 1, [(0, 4), (4, 1), (0, 5), (5, 1)],
         [(0, 4), (4, 1), (0, 5), (5, 1)]),
    ]
    good = tot = 0
    for (name, n, Efull, a, b, E1, pairs) in cases:
        W = {g: Fraction(rng.randint(1, 7), rng.randint(1, 5)) for g in Efull}
        for (e, f) in itertools.combinations(pairs, 2):
            if e not in E1 or f not in E1:
                continue
            r = check(name, n, Efull, W, a, b, E1, e, f)
            tot += 1
            good += 1 if r else 0
    print("P-STEP IDENTITY: %d/%d cases verified exactly" % (good, tot), flush=True)


if __name__ == "__main__":
    main()
