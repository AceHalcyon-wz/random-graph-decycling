"""R2290i: exact integer witnesses that negative monomials are Newton NON-vertices.

For each nondegenerate case of the r2290 gate, compute the multivariate
Rayleigh difference N in Z[w_e] and, for every negative monomial exponent
alpha, search for beta1, beta2 in supp(N) with beta1 + beta2 = 2 alpha and
coefficients >= 0 at both.  Such a pair is an EXACT rational certificate that
alpha lies in the interior of a segment of New(N), hence is not a vertex; this
is the necessary condition for a Wagner monomial-times-square certificate.

Output: research/cert/r2290_newton_exact.json
"""
import json
import os
from itertools import combinations

from r2290_square_cert import class_gfs, certificate, named, simple_graphs

HERE = os.path.dirname(os.path.abspath(__file__))


def check(N, m):
    neg = [k for k, v in N.items() if v < 0]
    supp = set(N.keys())
    supp_list = list(supp)
    ok, bad = 0, []
    for alpha in neg:
        found = None
        for b1 in supp_list:
            b2 = tuple(2 * alpha[i] - b1[i] for i in range(m))
            if b2 in supp and b1 != alpha and b2 != alpha and N[b1] >= 0 and N[b2] >= 0:
                found = (b1, b2)
                break
        if found:
            ok += 1
        else:
            bad.append(alpha)
    return len(neg), ok, bad[:3]


def main():
    todo = []
    for name, E in named().items():
        m = len(E)
        if m > 12:
            continue
        nv = max(max(e) for e in E) + 1
        pairs = [(i, j) for i, j in combinations(range(m), 2)
                 if len(set(E[i]) | set(E[j])) == 4]
        for (e, f) in pairs[:3]:
            todo.append((name, E, nv, e, f))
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
    cases = neg = ok = 0
    failures = []
    for name, E, nv, e, f in todo:
        m = len(E)
        H = [E[k] for k in range(m) if k not in (e, f)]
        gf = class_gfs(H, nv, (E[e][0], E[e][1], E[f][0], E[f][1]))
        N = certificate(gf, m - 2)["N"]
        if not N:
            continue
        cases += 1
        nneg, nok, bad = check(N, m - 2)
        neg += nneg
        ok += nok
        if bad:
            failures.append({"name": name, "e": e, "f": f, "bad": [list(x) for x in bad]})
    summary = {"cases": cases, "negative_monomials": neg,
               "exact_midpoint_witness": ok,
               "without_midpoint_witness": neg - ok,
               "failures": failures[:20]}
    p = os.path.join(HERE, "r2290_newton_exact.json")
    with open(p, "w", encoding="utf-8") as fh:
        json.dump(summary, fh, ensure_ascii=False, indent=1)
    print(json.dumps(summary, ensure_ascii=False)[:4000], flush=True)


if __name__ == "__main__":
    main()
