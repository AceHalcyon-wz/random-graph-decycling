"""R2290m: subdivision / effective-edge-weight transport of explicit Wagner certificates.

Let H0 have terminals (u,v,a,b) and edge variables x_e.  Replace each edge e
by a series chain of length len_e with independent variables w_{e,1..len_e}.
For a forest, the two endpoints of chain e are connected iff ALL its edges are
chosen, hence the terminal-connectivity class polynomials satisfy

    Z_P(H) = (prod_e B_e) * Z_P(H0)( x_e = A_e / B_e ),
    A_e = prod_j w_{e,j},   B_e = prod_j (1 + w_{e,j}) - A_e .

Since the Rayleigh difference N is a quadratic form in the Z_P, and every
monomial of N_{H0} has each x_e-degree at most 2,

    N_H = sum_alpha c_alpha prod_e A_e^{alpha_e} B_e^{2-alpha_e}

is a polynomial identity with nonnegative A_e,B_e coefficients.  In particular
the K4 certificate (R2281-C) transports to EVERY series-subdivision of K_{2,2}:

    N_H = (A1A4B2B3 - A2A3B1B4)^2
        + A2A3 B1^2 B4^2 (B2B3 + A2B3 + A3B2)
        + A1A4 B2^2 B3^2 (B1B4 + A1B4 + A4B1),

an explicit monomial-times-square (Wagner) certificate with all coefficients
nonnegative, for an INFINITE family of non-series-parallel graphs (they still
contain a K4 minor).  This script verifies the identity and the certificate
exactly (integer polynomials) on a gate of chain-length profiles.

Output: research/cert/r2290_subdivision_cert.json
"""
import json
import os
from itertools import combinations, product

from r2290_square_cert import (class_gfs, certificate, pmul, padd, pscale,
                               stats)

HERE = os.path.dirname(os.path.abspath(__file__))

BASE_EDGES = [(0, 2), (0, 3), (1, 2), (1, 3)]   # x1,x2,x3,x4
TERM = (0, 1, 2, 3)


def poly_one(m):
    return {(0,) * m: 1}


def poly_var(m, i):
    k = [0] * m
    k[i] = 1
    return {tuple(k): 1}


def poly_add(a, b):
    r = dict(a)
    for k, v in b.items():
        r[k] = r.get(k, 0) + v
    return {k: v for k, v in r.items() if v}


def build_subdivision(lens):
    """return (edges, nv, chain_var_indices, m)."""
    edges = []
    chains = []
    nv = 4
    for e_idx, (u, v) in enumerate(BASE_EDGES):
        L = lens[e_idx]
        prev = u
        ids = []
        for j in range(L):
            nxt = v if j == L - 1 else nv
            if j < L - 1:
                nv += 1
            ids.append(len(edges))
            edges.append((prev, nxt))
            prev = nxt
        chains.append(ids)
    return edges, nv, chains, len(edges)


def chain_polys(m, ids):
    A = poly_one(m)
    for i in ids:
        A = pmul(A, poly_var(m, i), m)
    B = poly_one(m)
    for i in ids:
        B = pmul(B, poly_add(poly_one(m), poly_var(m, i)), m)
    B = poly_add(B, pscale(A, -1))
    return A, B


def transport(N0, m, chains, powers_cache):
    """sum_alpha c_alpha prod_e A_e^{alpha_e} B_e^{2-alpha_e}."""
    out = {}
    for alpha, c in N0.items():
        term = poly_one(m)
        for e in range(len(chains)):
            k = alpha[e]
            if k:
                Ae = powers_cache[e][1]
                for _ in range(k):
                    term = pmul(term, Ae, m)
            if 2 - k:
                Be = powers_cache[e][0]
                for _ in range(2 - k):
                    term = pmul(term, Be, m)
        out = poly_add(out, pscale(term, c))
    return {k: v for k, v in out.items() if v}


def k4_formula(m, chains):
    A = []
    B = []
    for ids in chains:
        a, b = chain_polys(m, ids)
        A.append(a)
        B.append(b)
    P = poly_one(m)
    term1 = poly_add(pmul(pmul(A[0], A[3], m), pmul(B[1], B[2], m), m),
                     pscale(pmul(pmul(A[1], A[2], m), pmul(B[0], B[3], m), m), -1))
    sq = pmul(term1, term1, m)
    # R2 = A2A3 B1^2 B4^2 (B2B3 + A2B3 + A3B2)
    inner1 = poly_add(pmul(B[1], B[2], m),
                      poly_add(pmul(A[1], B[2], m), pmul(A[2], B[1], m)))
    pre1 = pmul(A[1], A[2], m)
    pre1 = pmul(pre1, pmul(B[0], B[0], m), m)
    pre1 = pmul(pre1, pmul(B[3], B[3], m), m)
    R2 = pmul(pre1, inner1, m)
    inner2 = poly_add(pmul(B[0], B[3], m),
                      poly_add(pmul(A[0], B[3], m), pmul(A[3], B[0], m)))
    pre2 = pmul(A[0], A[3], m)
    pre2 = pmul(pre2, pmul(B[1], B[1], m), m)
    pre2 = pmul(pre2, pmul(B[2], B[2], m), m)
    R3 = pmul(pre2, inner2, m)
    cert = poly_add(sq, poly_add(R2, R3))
    return {k: v for k, v in cert.items() if v}, sq, R2, R3, term1


def main():
    # base K_{2,2}
    gf0 = class_gfs(BASE_EDGES, 4, TERM)
    N0 = certificate(gf0, 4)["N"]
    profiles = [(1, 1, 1, 1), (2, 1, 1, 1), (1, 2, 2, 1), (2, 2, 2, 2),
                (3, 1, 2, 1), (3, 2, 1, 2), (2, 3, 2, 1)]
    out = []
    for lens in profiles:
        edges, nv, chains, m = build_subdivision(lens)
        gf = class_gfs(edges, nv, TERM)
        NH = certificate(gf, m)["N"]
        cache = []
        for ids in chains:
            A, B = chain_polys(m, ids)
            cache.append((B, A))
        pred = transport(N0, m, chains, cache)
        cert, sq, R2, R3, Q = k4_formula(m, chains)
        rec = {
            "lens": list(lens), "m": m, "nv": nv,
            "N_H_terms": len(NH),
            "transport_identity": pred == NH,
            "certificate_identity": cert == NH,
            "square_is_Q_squared": sq == pmul(Q, Q, m),
            "Q_terms": len(Q),
            "R2_min": min(R2.values()), "R3_min": min(R3.values()),
            "R2_negative_terms": sum(1 for v in R2.values() if v < 0),
            "R3_negative_terms": sum(1 for v in R3.values() if v < 0),
            "certificate_squares": 1,
            "N0_terms": len(N0),
        }
        out.append(rec)
        print(json.dumps(rec, ensure_ascii=False), flush=True)
    summary = {
        "profiles": len(out),
        "transport_identity_ok": sum(1 for r in out if r["transport_identity"]),
        "certificate_identity_ok": sum(1 for r in out if r["certificate_identity"]),
        "certificate_all_nonnegative": sum(
            1 for r in out if r["R2_negative_terms"] == 0 and r["R3_negative_terms"] == 0
            and r["square_is_Q_squared"]),
        "all_ok": all(r["transport_identity"] and r["certificate_identity"]
                      and r["R2_negative_terms"] == 0 and r["R3_negative_terms"] == 0
                      and r["square_is_Q_squared"] for r in out),
    }
    p = os.path.join(HERE, "r2290_subdivision_cert.json")
    with open(p, "w", encoding="utf-8") as fh:
        json.dump({"summary": summary, "detail": out}, fh, ensure_ascii=False, indent=1)
    print(json.dumps(summary, ensure_ascii=False), flush=True)


if __name__ == "__main__":
    main()
