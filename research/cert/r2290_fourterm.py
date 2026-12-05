"""R2290p: push the Farkas obstruction from <=3-term to <=4-term squares.

Same complete cone as r2290_trinomial.py but with square support up to 4.
If the LP is still infeasible with an exact rational Farkas witness, the
bottleneck for a Wagner certificate on a 3-connected non-SP kernel sharpens
to 'at least five terms or a graph-theoretic equality multiplier'.

Output: research/cert/r2290_fourterm.json
"""
import json
import os
from itertools import combinations

from r2290_trinomial import candidates, solve
from r2290_square_cert import class_gfs, certificate, named, stats

HERE = os.path.dirname(os.path.abspath(__file__))


def main():
    out = {}
    for name in ("K4", "K5", "K33"):
        E = named()[name]
        m = len(E)
        nv = max(max(e) for e in E) + 1
        pairs = [(i, j) for i, j in combinations(range(m), 2)
                 if len(set(E[i]) | set(E[j])) == 4]
        e, f = pairs[0]
        H = [E[k] for k in range(m) if k not in (e, f)]
        gf = class_gfs(H, nv, (E[e][0], E[e][1], E[f][0], E[f][1]))
        N = certificate(gf, m - 2)["N"]
        cands = candidates(N, m - 2, max_support=4, max_cands=60000)
        n4 = sum(1 for _, S, _, _ in cands if len(S) == 4)
        r = solve(N, m - 2, cands)
        out[name] = {"N": stats(N), "fourterm": r,
                     "n4_candidates": n4}
        print(name, "ncands=", r.get("ncands"), "n4=", n4,
              "feas=", r.get("feasible"),
              "farkas=", r.get("farkas", {}).get("found"),
              "bty=", r.get("farkas", {}).get("bty", ""), flush=True)
    p = os.path.join(HERE, "r2290_fourterm.json")
    with open(p, "w", encoding="utf-8") as fh:
        json.dump(out, fh, ensure_ascii=False, indent=1)
    print("written", p, flush=True)


if __name__ == "__main__":
    main()
