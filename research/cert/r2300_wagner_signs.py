# -*- coding: utf-8 -*-
"""R2300d: SOLVE Wagner's sign problem by discrete optimisation (new algorithm).

Wagner's conjecture (Erickson arXiv:1008.3660 Conj. 2.2), verbatim:

  Delta_G{e,f} = sum_{S in S} y_S ( sum_{A in A(S)} c(S,C) y_{A-S} )^2,
  c(S,C) = +-1,  S-sets contained in a cycle through e,f, A(S) = forests
  A with A union {e,f} containing a UNIQUE cycle C containing S union {e,f}.

Erickson proves this for series-parallel graphs and notes that for other
similarly sized graphs "correct signs have not yet been found, exhibit
discrepancies on the order of tens out of tens of thousands of terms" --
i.e. the groups are right and only the +-1 signs are missing.

NEW ALGORITHM (not a literature copy): treat the signs as Ising spins.
Diagonal terms of each grouped square are sign-independent (c_i^2=1); only
cross terms 2 c_i c_j depend on the spins.  Therefore

  residual_alpha := Delta_alpha - (number of diagonal hits at alpha)
  must equal  2 * sum_{pairs producing alpha} c_i c_j.

Minimise  sum_alpha residual_error^2  by exact incremental spin flips
(flipping c_i changes each cross term in its group by -4 c_i c_j, so the
objective delta is computable in O(group size) without rebuilding the
polynomial).  Multi-start greedy + annealing.  A zero objective is an EXACT
Wagner SOS certificate; verify coefficient-by-coefficient with integer
arithmetic (no floating point in the certificate).

This replaces the R2281 blind square-cone LP search (which capped squares at
<=4 terms) by the correct Wagner coordinate system, where groups have up to
20 terms.

Output: research/cert/r2300_wagner_signs.json
"""
import json
import os
import random
from itertools import combinations

from r2290_square_cert import certificate, class_gfs, named
from r2300_wagner_basis import wagner_groups

HERE = os.path.dirname(os.path.abspath(__file__))


def build(name, E, e_idx, f_idx):
    nv = max(max(x) for x in E) + 1
    e, f = E[e_idx], E[f_idx]
    H = [E[k] for k in range(len(E)) if k not in (e_idx, f_idx)]
    m = len(H)
    gf = class_gfs(H, nv, (e[0], e[1], f[0], f[1]))
    Delta = certificate(gf, m)["N"]
    groups, mm = wagner_groups(H, nv, e, f)
    # flat spin index
    spins = []          # (S, gamma)
    per_S = {}
    for S, lst in groups.items():
        ids = []
        for A, gamma in lst:
            ids.append(len(spins))
            spins.append((S, gamma))
        per_S[S] = ids
    target = {a: c for a, c in Delta.items() if c}
    current = {}
    for S, gamma in spins:
        d = tuple(S[i] + 2 * gamma[i] for i in range(m))
        current[d] = current.get(d, 0) + 1
    # cross terms: (alpha, i, j, coefficient 2)
    cross = []
    by_spin = {}
    for S, ids in per_S.items():
        for a, b in combinations(ids, 2):
            alpha = tuple(S[k] + spins[a][1][k] + spins[b][1][k] for k in range(m))
            cross.append((alpha, a, b))
            by_spin.setdefault(a, []).append((alpha, a, b))
            by_spin.setdefault(b, []).append((alpha, a, b))
    return {"name": name, "m": m, "Delta": Delta, "target": target,
            "current0": current, "spins": spins, "per_S": per_S,
            "cross": cross, "by_spin": by_spin}


def solve(D, restarts=40, steps=6000, seed=0):
    rng = random.Random(seed)
    m = D["m"]
    target = D["target"]
    spins = D["spins"]
    c0 = dict(D["current0"])
    cross = D["cross"]
    by_spin = D["by_spin"]
    n = len(spins)
    best = None
    for restart in range(restarts):
        c = [-1 if rng.random() < 0.5 else 1 for _ in range(n)]
        cur = dict(c0)
        for alpha, i, j in cross:
            cur[alpha] = cur.get(alpha, 0) + 2 * c[i] * c[j]
        obj = sum((cur.get(a, 0) - v) ** 2 for a, v in target.items()) \
            + sum(v * v for a, v in cur.items() if a not in target)
        for step in range(steps):
            # pick best flip (steepest descent) with occasional random move
            bi, bdelta, bnew = None, 0, None
            cand = list(range(n)) if n <= 90 else rng.sample(range(n), 90)
            for i in cand:
                affected = {}
                for alpha, a, b in by_spin.get(i, []):
                    j = b if a == i else a
                    delta = -4 * c[i] * c[j]
                    affected[alpha] = affected.get(alpha, 0) + delta
                change = 0
                for alpha, delta in affected.items():
                    old = cur.get(alpha, 0) - target.get(alpha, 0)
                    change += (old + delta) ** 2 - old ** 2
                if change < bdelta - 1e-12:
                    bdelta, bi, bnew = change, i, affected
            if bi is None:
                if obj == 0:
                    break
                # anneal: random flip
                bi = rng.randrange(n)
                bnew = {}
                for alpha, a, b in by_spin.get(bi, []):
                    j = b if a == bi else a
                    bnew[alpha] = bnew.get(alpha, 0) - 4 * c[bi] * c[j]
                bdelta = sum((cur.get(a, 0) + d - target.get(a, 0)) ** 2
                            - (cur.get(a, 0) - target.get(a, 0)) ** 2
                            for a, d in bnew.items())
            c[bi] *= -1
            for alpha, delta in bnew.items():
                cur[alpha] = cur.get(alpha, 0) + delta
            obj += bdelta
            if obj <= 0:
                break
        if best is None or obj < best[0]:
            best = (obj, list(c))
        if best[0] <= 0:
            break
    obj, c = best
    # exact verification with integers
    exact = dict(D["current0"])
    for alpha, i, j in D["cross"]:
        exact[alpha] = exact.get(alpha, 0) + 2 * c[i] * c[j]
    ok = all(exact.get(a, 0) == v for a, v in D["target"].items()) and \
        all(v == 0 for a, v in exact.items() if a not in D["target"])
    return {"objective": int(obj), "exact": bool(ok),
            "nspins": n, "nterms": len(D["Delta"]),
            "signs": c if ok else None}


def main():
    out = {}
    for name in ("K4", "K5", "K33", "W5", "prism", "W4"):
        E = named().get(name)
        if E is None:
            if name == "W4":
                E = ([(0, i) for i in range(1, 5)] +
                     [(1, 2), (2, 3), (3, 4), (4, 1)])
            else:
                continue
        pairs = [(i, j) for i, j in combinations(range(len(E)), 2)
                 if len(set(E[i]) | set(E[j])) == 4]
        e_idx, f_idx = pairs[0]
        D = build(name, E, e_idx, f_idx)
        r = solve(D, restarts=30, steps=4000, seed=2281)
        rec = {"name": name, "m_H": D["m"],
               "Delta_negative_terms": sum(1 for v in D["Delta"].values() if v < 0),
               "S_groups": len(D["per_S"]), **{k: v for k, v in r.items() if k != "signs"}}
        if r["exact"] and r["signs"] is not None:
            rec["signs"] = r["signs"]
        out[name] = rec
        print(name, "obj=", r["objective"], "exact=", r["exact"],
              "nspins=", r["nspins"], flush=True)
    summary = {"graphs": len(out),
               "exact_wagner_certificates": sum(1 for r in out.values() if r["exact"]),
               "names": [k for k, r in out.items() if r["exact"]]}
    p = os.path.join(HERE, "r2300_wagner_signs.json")
    with open(p, "w", encoding="utf-8") as fh:
        json.dump({"summary": summary, "detail": out}, fh, ensure_ascii=False, indent=1)
    print(json.dumps(summary, ensure_ascii=False), flush=True)


if __name__ == "__main__":
    main()
