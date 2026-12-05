"""R2290n: general-base transport identity for series subdivisions.

For ANY 4-terminal base graph H0 and ANY per-edge series-chain subdivision H,

    Z_P(H) = (prod_e B_e) Z_P(H0)(x_e = A_e/B_e),
    A_e = prod_j w_{e,j},  B_e = prod_j (1+w_{e,j}) - A_e,

hence (N is quadratic in the Z_P and each x_e-degree in N(H0) is at most 2)

    N_H = sum_alpha c_alpha prod_e A_e^{alpha_e} B_e^{2-alpha_e}.

Consequences for P1a: (i) pointwise nonnegativity of the arboreal-gas
Rayleigh difference is PRESERVED under arbitrary series subdivision; (ii) any
Wagner monomial-times-square certificate on H0 with multiaffine squares and
x_e-degree <= 2 transports to H.  This is the full-weight multivariate analogue
of the chain renormalisation T_eff of the project (section 9.11).

Verified here on K5's disjoint pair (base H0 = K5 minus two disjoint edges,
8 edges) with several chain-length profiles, using two independent engines:
direct forest enumeration on H, and the transported polynomial from H0.

Output: research/cert/r2290_transport_general.json
"""
import json
import os
from itertools import combinations, product

from r2290_subdivision_cert import (poly_one, poly_var, poly_add, pmul,
                                    pscale, chain_polys, transport)
from r2290_square_cert import class_gfs, certificate, named

HERE = os.path.dirname(os.path.abspath(__file__))


def build(H0, lens, nv0):
    edges = []
    chains = []
    nv = nv0
    for (u, v), L in zip(H0, lens):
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


def main():
    K5 = named()["K5"]
    e, f = 0, 7
    H0 = [K5[k] for k in range(len(K5)) if k not in (e, f)]
    nv0 = 5
    term = (K5[e][0], K5[e][1], K5[f][0], K5[f][1])
    gf0 = class_gfs(H0, nv0, term)
    N0 = certificate(gf0, len(H0))["N"]
    assert max(max(a) for a in N0) <= 2
    profiles = [
        [1] * 8,
        [2] + [1] * 7,
        [2, 2] + [1] * 6,
        [1, 2, 1, 2] + [1] * 4,
        [2, 1, 2, 1, 2, 1, 1, 1],
    ]
    out = []
    for lens in profiles:
        edges, nv, chains, m = build(H0, lens, nv0)
        gf = class_gfs(edges, nv, term)
        NH = certificate(gf, m)["N"]
        cache = []
        for ids in chains:
            A, B = chain_polys(m, ids)
            cache.append((B, A))
        pred = transport(N0, m, chains, cache)
        rec = {"lens": lens, "m": m,
               "N0_terms": len(N0), "NH_terms": len(NH),
               "pred_terms": len(pred),
               "identity": pred == NH,
               "NH_min": min(NH.values())}
        out.append(rec)
        print(json.dumps(rec, ensure_ascii=False), flush=True)
    summary = {"profiles": len(out),
               "identity_ok": sum(1 for r in out if r["identity"]),
               "all_ok": all(r["identity"] for r in out)}
    p = os.path.join(HERE, "r2290_transport_general.json")
    with open(p, "w", encoding="utf-8") as fh:
        json.dump({"summary": summary, "detail": out}, fh, ensure_ascii=False, indent=1)
    print(json.dumps(summary, ensure_ascii=False), flush=True)


if __name__ == "__main__":
    main()
