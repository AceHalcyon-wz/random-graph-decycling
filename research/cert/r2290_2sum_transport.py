"""R2290q: 2-point-cut effective-edge-weight transport (beyond series chains).

H1 = K_{2,2} on terminals (0,1,2,3) with edges
   a=(0,2), b=(0,3), c=(1,2), d=(1,3).
Replace edge a (whose endpoints ARE the terminals u=0 and a=2) by an arbitrary
2-terminal network M with no internal terminals, here the 4-cycle
   0 - z1 - 2 - z2 - 0  (four edges, one cycle).
For a forest F of H, the terminals' connectivity class is determined by
   (i) whether 0 and 2 are connected inside M   <->  a is chosen in H1,
   (ii) the forest F0 chosen in H1 on {a,b,c,d}.
Hence
   N_H = sum_{k=0}^{2} (Z_M^c)^k (Z_M^d)^{2-k} P_k(b,c,d),
where P_k is the coefficient of a^k in N_{H1}, Z_M^c / Z_M^d are the
generating polynomials of acyclic subgraphs of M connecting / separating
0 and 2.  This is the general 2-point-cut analogue of R2281-E (series chains
are the special case M = a path).  If verified, pointwise nonnegativity of N
transports through arbitrary 2-point cuts whose interface points are terminals.

Both sides are computed with two independent engines: direct forest
enumeration on H, and the transported polynomial from H1 plus M.

Output: research/cert/r2290_2sum_transport.json
"""
import json
import os
from itertools import product

from r2290_square_cert import class_gfs, certificate, pmul, padd, pscale
from r2290_subdivision_cert import poly_one, poly_var, poly_add

HERE = os.path.dirname(os.path.abspath(__file__))


def one(m):
    return {(0,) * m: 1}


def var(m, i):
    k = [0] * m
    k[i] = 1
    return {tuple(k): 1}


def forest_01(edges, nv):
    """all acyclic subsets as exponent tuples over len(edges) variables."""
    m = len(edges)
    out = []
    for mask in range(1 << m):
        par = list(range(nv))
        ok = True
        for i, (x, y) in enumerate(edges):
            if not (mask >> i) & 1:
                continue
            p, q = x, y
            while par[p] != p:
                p = par[p]
            while par[q] != q:
                q = par[q]
            if p == q:
                ok = False
                break
            par[p] = q
        if ok:
            out.append(mask)
    return out


def interface_polys(M, nv, mH, s, t):
    """Z_M^c, Z_M^d as polynomials in H's variable indices 0..3."""
    m = len(M)
    conn, disc = {}, {}
    for mask in forest_01(M, nv):
        par = list(range(nv))
        for i, (x, y) in enumerate(M):
            if (mask >> i) & 1:
                p, q = x, y
                while par[p] != p:
                    p = par[p]
                while par[q] != q:
                    q = par[q]
                if p != q:
                    par[p] = q
        p, q = s, t
        while par[p] != p:
            p = par[p]
        while par[q] != q:
            q = par[q]
        k = [0] * mH
        for i in range(m):
            k[i] = (mask >> i) & 1
        key = tuple(k)
        tgt = conn if p == q else disc
        tgt[key] = tgt.get(key, 0) + 1
    return conn, disc


def expand_H1(N1, Zc, Zd, mH):
    """sum_k (Zc)^k (Zd)^(2-k) P_k(b,c,d), b,c,d -> variables 4,5,6."""
    out = {}
    for alpha, c in N1.items():
        k = alpha[0]
        term = one(mH)
        for _ in range(k):
            term = pmul(term, Zc, mH)
        for _ in range(2 - k):
            term = pmul(term, Zd, mH)
        for j in range(1, 4):
            for _ in range(alpha[j]):
                term = pmul(term, var(mH, 3 + j), mH)
        out = poly_add(out, pscale(term, c))
    return {k: v for k, v in out.items() if v}


def main():
    H1 = [(0, 2), (0, 3), (1, 2), (1, 3)]
    gf1 = class_gfs(H1, 4, (0, 1, 2, 3))
    N1 = certificate(gf1, 4)["N"]
    assert max(a[0] for a in N1) <= 2
    M = [(0, 4), (4, 2), (2, 5), (5, 0)]     # 4-cycle through internal 4,5
    H = M + [H1[1], H1[2], H1[3]]            # 7 edges; b,c,d at indices 4,5,6
    mH = len(H)
    Zc, Zd = interface_polys(M, 6, mH, 0, 2)
    pred = expand_H1(N1, Zc, Zd, mH)
    gfH = class_gfs(H, 6, (0, 1, 2, 3))
    NH = certificate(gfH, mH)["N"]
    rec = {
        "H_edges": H, "H1_edges": H1, "M_edges": M,
        "Zc_terms": len(Zc), "Zd_terms": len(Zd),
        "Zc_coeffs_all_nonneg": all(v > 0 for v in Zc.values()),
        "Zd_coeffs_all_nonneg": all(v > 0 for v in Zd.values()),
        "N1_terms": len(N1),
        "pred_terms": len(pred), "NH_terms": len(NH),
        "transport_identity": pred == NH,
        "NH_negative_monomials": sum(1 for v in NH.values() if v < 0),
    }
    p = os.path.join(HERE, "r2290_2sum_transport.json")
    with open(p, "w", encoding="utf-8") as fh:
        json.dump(rec, fh, ensure_ascii=False, indent=1)
    print(json.dumps(rec, ensure_ascii=False, indent=1), flush=True)


if __name__ == "__main__":
    main()
