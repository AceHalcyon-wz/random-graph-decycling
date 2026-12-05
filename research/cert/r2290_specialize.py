"""R2290f: multivariate-vs-uniform witness of the Choe remainder.

R1192-A asserts R = N - (Z_D1 - Z_D2)^2 has nonnegative coefficients on all
tested families (uniform fugacity t).  This script checks the SAME remainder in
the full multivariate ring Z[w_e] (one independent variable per edge), and then
specialises w_e = t for all e.  If the multivariate remainder has negative
coefficients but the specialised one does not, the nonnegativity is an artefact
of collapsing many multivariate monomials onto one power of t (exact high-order
cancellation), not a monomialwise-nonnegative witness in the Wagner sense.

Output: research/cert/r2290_specialize.json
"""
import json
import os
from itertools import combinations
from collections import defaultdict

from r2290_square_cert import class_gfs, certificate, named, simple_graphs, stats
from r2290_gram_lp import basis_from_support

HERE = os.path.dirname(os.path.abspath(__file__))


def specialize(p):
    """w_e = t for every edge; exponent tuple -> t^{sum of exponents}."""
    out = defaultdict(int)
    for k, c in p.items():
        out[sum(k)] += c
    return dict(out)


def sstat(p):
    s = specialize(p)
    return {"min": min(s.values()) if s else 0,
            "nneg": sum(1 for x in s.values() if x < 0),
            "coeffs": [s[k] for k in sorted(s)]}


def one(name, E, nv, e, f):
    m = len(E)
    u, v = E[e]
    a, b = E[f]
    H = [E[k] for k in range(m) if k not in (e, f)]
    gf = class_gfs(H, nv, (u, v, a, b))
    c = certificate(gf, m - 2)
    N, R, R2, X = c["N"], c["R"], c["R2"], c["X"]
    sN, sR = sstat(N), sstat(R)
    # degenerate cases: N identically zero (trees, cut pairs, etc.)
    degenerate = (len(N) == 0)
    return {
        "degenerate": degenerate,
        "name": name, "e": e, "f": f, "m": m,
        "N_multivar": stats(N), "R_multivar": stats(R),
        "R_closedform_equals": R == R2,
        "N_uniform": sN,
        "R_uniform": sR,
        "X_square_uniform_min": min(specialize(c["sq"]).values())
        if c["sq"] else 0,
    }


def main():
    todo = []
    for name, E in named().items():
        m = len(E)
        if m > 13:
            continue
        nv = max(max(e) for e in E) + 1
        pairs = [(i, j) for i, j in combinations(range(m), 2)
                 if len(set(E[i]) | set(E[j])) == 4]
        for (e, f) in pairs[:3]:
            todo.append((name, E, nv, e, f))
    # all simple graphs n<=5 (m<=10), one disjoint pair each
    for n in (4, 5):
        for i, E in enumerate(simple_graphs(n)):
            E = [tuple(x) for x in E]
            m = len(E)
            if m > 10:
                continue
            pairs = [(p, q) for p, q in combinations(range(m), 2)
                     if len(set(E[p]) | set(E[q])) == 4]
            for (e, f) in pairs[:2]:
                todo.append((f"G{n}_{i}", E, n, e, f))
    print("cases", len(todo), flush=True)
    out = []
    for i, (name, E, nv, e, f) in enumerate(todo):
        try:
            out.append(one(name, E, nv, e, f))
        except Exception as ex:
            out.append({"name": name, "error": repr(ex)})
        if i % 300 == 0:
            print("done", i, flush=True)
    good = [r for r in out if "error" not in r]
    nondeg = [r for r in good if not r["degenerate"]]
    errs = [r for r in out if "error" in r]
    summary = {
        "cases": len(good),
        "nondegenerate": len(nondeg),
        "degenerate_N_zero": sum(1 for r in good if r["degenerate"]),
        "errors": len(errs),
        "identities_ok": sum(1 for r in good if r["R_closedform_equals"]),
        "N_multivar_with_negative": sum(1 for r in nondeg if r["N_multivar"]["nneg"] > 0),
        "R_multivar_with_negative": sum(1 for r in nondeg if r["R_multivar"]["nneg"] > 0),
        "N_uniform_with_negative": sum(1 for r in nondeg if r["N_uniform"]["nneg"] > 0),
        "R_uniform_with_negative": sum(1 for r in nondeg if r["R_uniform"]["nneg"] > 0),
        "R_multivar_negative_but_uniform_nonnegative":
            sum(1 for r in nondeg if r["R_multivar"]["nneg"] > 0 and r["R_uniform"]["nneg"] == 0),
        "counterexamples_uniform_negative":
            [r["name"] for r in nondeg if r["N_uniform"]["nneg"] > 0 or r["R_uniform"]["nneg"] > 0][:10],
        "examples": [{"name": r["name"], "R_multivar_min": r["R_multivar"]["min"],
                      "R_multivar_nneg": r["R_multivar"]["nneg"],
                      "R_uniform_coeffs": r["R_uniform"]["coeffs"][:14],
                      "N_uniform_coeffs": r["N_uniform"]["coeffs"][:14]}
                     for r in nondeg[:8]],
    }
    p = os.path.join(HERE, "r2290_specialize.json")
    with open(p, "w", encoding="utf-8") as fh:
        json.dump({"summary": summary, "detail": out}, fh, ensure_ascii=False, indent=1)
    print(json.dumps(summary, ensure_ascii=False)[:6000], flush=True)


if __name__ == "__main__":
    main()
