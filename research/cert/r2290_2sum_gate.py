"""R2290r: gate for the general 2-point-cut transport identity.

For a base graph H1 with 4 terminals and an edge a=(s,t), replace a by an
arbitrary 2-terminal network M whose internal vertices carry no terminal.
Then every forest F of H projects to (F0, F_M) with F0 a forest of H1 and
F_M acyclic in M; the terminal-connectivity class of F is that of F0 with
a present iff s,t are connected inside M.  Therefore

    N_H = sum_k (Z_M^c)^k (Z_M^d)^{2-k} P_k(x_rest),

where P_k is the coefficient of x_a^k in N_{H1}.  Verified on several bases
and several M (including M with cycles, i.e. beyond series chains), always by
two independent engines: direct forest enumeration on H and the transported
polynomial.  Output: research/cert/r2290_2sum_gate.json
"""
import json
import os
from itertools import combinations

from r2290_square_cert import class_gfs, certificate, named, pmul, pscale
from r2290_subdivision_cert import poly_one, poly_var, poly_add
from r2290_2sum_transport import forest_01

HERE = os.path.dirname(os.path.abspath(__file__))


def build_case(H1, nv1, term, a_idx, M, nvM):
    """H1: list of edges; term: 4 terminals; M: list of edges using labels < nvM,
    with s=H1[a_idx][0], t=H1[a_idx][1] among M's vertices and other M labels
    remapped to nv1..; returns H, nv, variable map."""
    s, t = H1[a_idx]
    rest = [H1[i] for i in range(len(H1)) if i != a_idx]
    m_rest = len(rest)
    m_M = len(M)
    # remap M internal vertices (>=4 if base is K_{2,2}) to fresh labels
    fresh = {}
    nv = nv1
    M2 = []
    for (u, v) in M:
        out = []
        for x in (u, v):
            if x in (s, t):
                out.append(x)
            else:
                if x not in fresh:
                    fresh[x] = nv
                    nv += 1
                out.append(fresh[x])
        M2.append((out[0], out[1]))
    H = M2 + rest
    mH = len(H)
    return H, nv, mH, m_rest, m_M


def iface_polys(M2, nv, mH, m_M, s, t):
    conn, disc = {}, {}
    for mask in forest_01(M2, nv):
        par = list(range(nv))
        for i, (x, y) in enumerate(M2):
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
        for i in range(m_M):
            k[i] = (mask >> i) & 1
        key = tuple(k)
        tgt = conn if p == q else disc
        tgt[key] = tgt.get(key, 0) + 1
    return conn, disc


def transport(N1, Zc, Zd, mH, m_M, m_rest):
    """N1 monomials: first coordinate = x_a, next m_rest = rest edges.
    rest edge j maps to H variable m_M + j."""
    out = {}
    for alpha, c in N1.items():
        k = alpha[0]
        term = poly_one(mH)
        for _ in range(k):
            term = pmul(term, Zc, mH)
        for _ in range(2 - k):
            term = pmul(term, Zd, mH)
        for j in range(m_rest):
            for _ in range(alpha[1 + j]):
                term = pmul(term, poly_var(mH, m_M + j), mH)
        out = poly_add(out, pscale(term, c))
    return {k: v for k, v in out.items() if v}


def run(name, H1, nv1, term, a_idx, M):
    H, nv, mH, m_rest, m_M = build_case(H1, nv1, term, a_idx, M, max(
        max(e) for e in M) + 1)
    s, t = H1[a_idx]
    gf1 = class_gfs(H1, nv1, term)
    N1 = certificate(gf1, len(H1))["N"]
    assert max(a[0] for a in N1) <= 2
    # reorder H1 so that a is the first coordinate
    H1o = [H1[a_idx]] + [H1[i] for i in range(len(H1)) if i != a_idx]
    gf1o = class_gfs(H1o, nv1, term)
    N1o = certificate(gf1o, len(H1))["N"]
    Zc, Zd = iface_polys(H[:m_M], nv, mH, m_M, s, t)
    pred = transport(N1o, Zc, Zd, mH, m_M, m_rest)
    gfH = class_gfs(H, nv, term)
    NH = certificate(gfH, mH)["N"]
    return {
        "name": name, "a": H1[a_idx], "M_edges": len(M),
        "H_edges": mH, "N1_terms": len(N1o),
        "Zc_terms": len(Zc), "Zd_terms": len(Zd),
        "pred_terms": len(pred), "NH_terms": len(NH),
        "identity": pred == NH,
        "Zc_positive": all(v > 0 for v in Zc.values()),
        "Zd_positive": all(v > 0 for v in Zd.values()),
    }


def main():
    K22 = [(0, 2), (0, 3), (1, 2), (1, 3)]
    term = (0, 1, 2, 3)
    K5 = named()["K5"]
    e, f = 0, 7
    H5 = [K5[k] for k in range(len(K5)) if k not in (e, f)]
    term5 = (K5[e][0], K5[e][1], K5[f][0], K5[f][1])
    cases = [
        ("K22_a_4cycle", K22, 4, term, 0,
         [(0, 4), (4, 2), (2, 5), (5, 0)]),
        ("K22_b_path3", K22, 4, term, 1,
         [(0, 4), (4, 5), (5, 3)]),
        ("K22_b_theta", K22, 4, term, 1,
         [(0, 4), (4, 3), (3, 5), (5, 0), (0, 6), (6, 3)]),
        ("K5_nonterminal_4cycle", H5, 5, term5, 4,
         [(H5[4][0], 5), (5, H5[4][1]), (H5[4][1], 6), (6, H5[4][0])]),
    ]
    out = []
    for c in cases:
        r = run(*c)
        out.append(r)
        print(json.dumps(r, ensure_ascii=False), flush=True)
    summary = {"cases": len(out), "identity_ok": sum(1 for r in out if r["identity"]),
               "all_ok": all(r["identity"] for r in out)}
    p = os.path.join(HERE, "r2290_2sum_gate.json")
    with open(p, "w", encoding="utf-8") as fh:
        json.dump({"summary": summary, "detail": out}, fh, ensure_ascii=False, indent=1)
    print(json.dumps(summary, ensure_ascii=False), flush=True)


if __name__ == "__main__":
    main()
