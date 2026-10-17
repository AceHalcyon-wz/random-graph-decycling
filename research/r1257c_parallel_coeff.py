"""
R1257c. Is the P-step's naive vector invariant true?
   "Delta^A, C, Delta^B all coefficientwise >= 0"  for SP 2-terminal networks?

For a two-terminal network N (terminals a,b) with edges e,f define, per incidence
class (x,y) in {0,1}^2,
    A^xy = sum over forests F with (e in F, f in F)=(x,y) and a NOT~ b in F,
    B^xy = same with a ~ b,
as MULTIVARIATE polynomials in the weights of the edges other than e,f.
Then  Delta^A = A^10 A^01 - A^00 A^11,  Delta^B = B^10 B^01 - B^00 B^11,
      C = A^10 B^01 + B^10 A^01 - A^00 B^11 - B^00 A^11,
and the P-step (R1257) reads  Delta_{N1||N2} = Z2^2 Delta^A + Z2 Zhat2 C + Zhat2^2 Delta^B
with Z2, Zhat2 coefficientwise >= 0.  Hence the naive sufficient invariant is that
Delta^A, C, Delta^B are ALL coefficientwise >= 0.  We test that here on SP pieces.
ASCII only (D-79).
"""
import sys
sys.path.insert(0, '.')
import research.r1250_multivar_delta as M


def class_poly(n, edges, ie, jf, a, b):
    """dict (cls, conn) -> poly (dict exponent-tuple -> int); conn=1 iff a~b."""
    others = [i for i in range(len(edges)) if i != ie and i != jf]
    pos = {g: k for k, g in enumerate(others)}
    parent = list(range(n))
    res = {(c, s): {} for c in range(4) for s in range(2)}
    m = len(edges)

    def find(x):
        while parent[x] != x:
            x = parent[x]
        return x

    def rec(i, exp, cls):
        if i == m:
            s = 1 if find(a) == find(b) else 0
            d = res[(cls, s)]
            d[exp] = d.get(exp, 0) + 1
            return
        rec(i + 1, exp, cls)
        p, q = edges[i]
        rp, rq = find(p), find(q)
        if rp != rq:
            parent[rq] = rp
            if i == ie:
                rec(i + 1, exp, cls | 1)
            elif i == jf:
                rec(i + 1, exp, cls | 2)
            else:
                k = pos[i]
                ne = list(exp)
                ne[k] += 1
                rec(i + 1, tuple(ne), cls)
            parent[rq] = rq

    rec(0, tuple([0] * len(others)), 0)
    return res


def minc(p):
    return min(p.values()) if p else None


def poly_add(p, q):
    r = dict(p)
    for e, c in q.items():
        r[e] = r.get(e, 0) + c
        if r[e] == 0:
            del r[e]
    return r


def analyse(name, n, E1, a, b, e, f):
    ie = E1.index(e); jf = E1.index(f)
    r = class_poly(n, E1, ie, jf, a, b)
    nv = len(E1) - 2
    A = {c: r[(c, 0)] for c in range(4)}
    B = {c: r[(c, 1)] for c in range(4)}
    dA = M.poly_sub(M.poly_mul(A[1], A[2], nv), M.poly_mul(A[0], A[3], nv))
    dB = M.poly_sub(M.poly_mul(B[1], B[2], nv), M.poly_mul(B[0], B[3], nv))
    C = M.poly_sub(poly_add(M.poly_mul(A[1], B[2], nv), M.poly_mul(B[1], A[2], nv)),
                   poly_add(M.poly_mul(A[0], B[3], nv), M.poly_mul(B[0], A[3], nv)))
    print("  %-14s a=%d b=%d e=%s f=%s  min dA=%-5s min C=%-5s min dB=%-5s"
          % (name, a, b, e, f, minc(dA), minc(C), minc(dB)), flush=True)


def main():
    C4 = [(0, 1), (1, 2), (2, 3), (3, 0)]
    analysi = None
    # N1 pieces (2-terminal networks), terminals a,b
    analyse("path(0-1-2)", 3, [(0, 1), (1, 2)], 0, 2, (0, 1), (1, 2))
    analyse("C4quad(0,1,3,4)", 6, [(0, 1), (0, 3), (1, 4), (3, 4)], 1, 4, (0, 1), (0, 3))
    analyse("C4quad(0,1,3,4)", 6, [(0, 1), (0, 3), (1, 4), (3, 4)], 1, 4, (0, 1), (1, 4))
    analyse("C4quad(0,1,3,4)", 6, [(0, 1), (0, 3), (1, 4), (3, 4)], 1, 4, (0, 3), (1, 4))
    dia = [(0, 1), (0, 2), (1, 2)]
    analyse("diamondN1", 3, dia, 0, 1, (0, 2), (1, 2))
    analyse("diamondN1", 3, dia, 0, 1, (0, 2), (0, 1))
    analyse("K23N1", 3, [(0, 2), (1, 2)], 0, 1, (0, 2), (1, 2))
    th = [(0, 4), (4, 1), (0, 5), (5, 1)]
    analyse("thetaN1", 6, th, 0, 1, (0, 4), (4, 1))
    analyse("thetaN1", 6, th, 0, 1, (0, 4), (0, 5))
    L3N1 = [(0, 1), (0, 3), (1, 4), (3, 4), (1, 5), (4, 5)]
    analyse("L3bigN1", 6, L3N1, 1, 4, (0, 1), (0, 3))
    analyse("L3bigN1", 6, L3N1, 1, 4, (0, 1), (1, 5))


if __name__ == "__main__":
    main()
