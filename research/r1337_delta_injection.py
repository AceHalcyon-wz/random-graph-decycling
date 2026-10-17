# -*- coding: utf-8 -*-
"""R1337: delta-block injection for Level-3 (= adjacent-pair Kahn) coefficient
inequality -- candidate rules by median case.

Setup (N-language, terminals 0=g, 1=a, 2=b):
  delta-block = (F in J, F' in S) where F contains none of the terminal-pair
  edges in {ab, ga, gb} (i.e. all three terminal paths have length >= 2).

Candidate rules (side-swap form).  Let P_ga, P_gb = the two terminal paths in F
(edge sets), m = median of (g,a,b) in F.
  R_mg  (m == g):  A := P_ga U (F' - P_ga);            B := (F - P_ga) U (F' & P_ga)
  R_ma  (m == a):  same formula
  R_mb  (m == b):  same formula
  R_int (m internal): variant (i) if Ag-subset of F' (A_g = g-arm):
                       (A,B) := (P_ga, P_gb);  else variant (ii):
                       (A,B) := (P_ab, (F - P_ab) U F')  [tentative; recorded
                       as a probe, may be invalid]
Checks: class validity (A in T1/P, B in T2/notJ, canonical orientation into
(T1 x T2) U (P x notJ)), multiset preservation, per-graph injectivity.
Saves finiten/r1337_probe.json.
"""
import json
import random
import sys
from collections import defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from decycling.paths import out  # noqa: E402
from research.r1336_adjacent_kahn import all_forests, five_classes  # noqa: E402


def path_edges(nv, es, mask, s, t):
    """edge-index path s->t inside forest mask, or None."""
    adj = defaultdict(list)
    for i in range(len(es)):
        if mask >> i & 1:
            u, v = es[i]
            adj[u].append((v, i))
            adj[v].append((u, i))
    par = {s: None}
    stack = [s]
    while stack:
        x = stack.pop()
        for (y, i) in adj[x]:
            if y not in par:
                par[y] = (x, i)
                stack.append(y)
    if t not in par:
        return None, None
    path = []
    cur = t
    while par[cur] is not None:
        p, i = par[cur]
        path.append(i)
        cur = p
    return path, set(path)


def median_of(F, pa, pb):
    """median of (g,a,b): deepest common vertex of g-a and g-b paths; here we
    only need WHICH of {g,a,b,other} it is, computed from edge sets."""
    # vertex sets of the paths
    return None  # filled by caller with vertices


def canon(cA, cB):
    if cA == "T1" and cB == "T2":
        return 0
    if cA == "T2" and cB == "T1":
        return 1
    if cA == "P" and cB != "J":
        return 0
    if cB == "P" and cA != "J":
        return 1
    return None


def analyze_graph(nv, es, max_pairs=100000):
    m = len(es)
    CL = five_classes(nv, es)
    def cls(mask):
        for c in ("S", "T1", "T2", "P", "J"):
            if mask in CL[c]:
                return c
        return "?"
    stats = defaultdict(lambda: [0, 0, 0])  # case -> [pairs, invalid, dup]
    examples = defaultdict(list)
    seen = {}
    def eidx(e):
        e = tuple(sorted(e))
        return es.index(e) if e in es else None
    i_ab, i_ga, i_gb = eidx((1, 2)), eidx((0, 1)), eidx((0, 2))
    tmask = 0
    for i in (i_ab, i_ga, i_gb):
        if i is not None:
            tmask |= 1 << i
    for F in CL["J"]:
        if F & tmask:
            continue  # not delta
        pa, _ = path_edges(nv, es, F, 0, 1)
        pb, _ = path_edges(nv, es, F, 0, 2)
        if pa is None or pb is None:
            continue
        # median: common vertices of the two paths (excluding g); deepest =
        # farthest from g. Compute both paths' vertex sequences from g.
        def seq(path):
            # walk from g using edge list: build adjacency limited to path edges
            adj = defaultdict(list)
            for i in path:
                u, v = es[i]
                adj[u].append((v, i))
                adj[v].append((u, i))
            order = [0]
            prev = None
            cur = 0
            while True:
                nxt = None
                for (y, i) in adj[cur]:
                    if y != prev:
                        nxt = (y, i)
                        break
                if nxt is None:
                    break
                prev, cur = cur, nxt[0]
                order.append(cur)
            return order
        sa, sb = seq(pa), seq(pb)
        common = [v for v in sa if v in set(sb)]
        # deepest common vertex (farthest along both)
        best = 0
        for v in common:
            if sa.index(v) + sb.index(v) >= sa.index(best) + sb.index(best):
                best = v
        if best == 0:
            case = "mg"
        elif best == 1:
            case = "ma"
        elif best == 2:
            case = "mb"
        else:
            case = "int"
        Pga = set(pa)
        Pag = set()  # g-arm edges = common prefix
        for i in pa:
            if i in set(pb):
                Pag.add(i)
        for Fp in CL["S"]:
            if len(seen) < max_pairs:
                pass
            # rule
            if case in ("mg", "ma", "mb"):
                A = (F & > 0)  # placeholder replaced below
            # --- actual implementations ---
            if case in ("mg", "ma", "mb"):
                A = Pga | (Fp & ~Pga)
                B = (F & ~Pga) | (Fp & Pga)
            else:
                if Pag and Pag <= Fp:
                    A, B = set(Pga), (F & ~Pga) | Pag  # P_gb as set = (F-Pga)|Pag
                    B = (F & ~Pga) | Pag
                else:
                    # tentative variant
                    Pab = (F & ~Pag)
                    A = Pab | (Fp & Pag)
                    B = Pag | (Fp & ~Pag)
            stats[case][0] += 1
            okori = canon(cls(A), cls(B))
            if okori is None:
                stats[case][1] += 1
                if len(examples[case]) < 4:
                    examples[case].append({"F": sorted(F_bit(F, m)) if False else F,
                                           "Fp": Fp})
                continue
            img = (frozenset(A), frozenset(B)) if okori == 0 else (frozenset(B), frozenset(A))
            key = (img, F, Fp)
            # multiset check: A|B support equal and multiplicity bookkeeping
            # (with sets, check: F^Fp pops consistent)
            suppA = A | B
            suppF = F | Fp
            if suppA != suppF:
                stats[case][1] += 1
                if len(examples[case]) < 4:
                    examples[case].append({"F": F, "Fp": Fp, "kind": "multiset"})
                continue
            dupkey = (frozenset(A), frozenset(B), F ^ Fp)
            if dupkey in seen:
                stats[case][2] += 1
                if len(examples[case]) < 4:
                    examples[case].append({"F": F, "Fp": Fp, "kind": "dup"})
            else:
                seen[dupkey] = 1
    return stats, examples


def F_bit(F, m):
    return [i for i in range(m) if F >> i & 1]


def main():
    rng = random.Random(13371)
    tot = defaultdict(lambda: [0, 0, 0])
    ex_all = {}
    cases = 0
    for trial in range(300):
        nv = rng.choice([5, 6, 7])
        pairs = [(u, v) for u in range(nv) for v in range(u + 1, nv)]
        es = rng.sample(pairs, rng.randint(4, min(len(pairs), 9)))
        try:
            stats, ex = analyze_graph(nv, es)
        except Exception as e:
            continue
        cases += 1
        for k, v in stats.items():
            for i in range(3):
                tot[k][i] += v[i]
        for k, v in ex.items():
            if k not in ex_all:
                ex_all[k] = []
            ex_all[k] += [{"nv": nv, "es": es, **e} for e in v[:2]][:4]
    print("graphs:", cases)
    for k in sorted(tot):
        p, bad, dup = tot[k]
        print("  case %-4s pairs=%6d invalid=%5d dup=%5d (%.1f%% valid)" %
              (k, p, bad, dup, 100.0 * (p - bad) / max(1, p)), flush=True)
    res = {"graphs": cases,
           "stats": {k: {"pairs": v[0], "invalid": v[1], "dup": v[2]}
                     for k, v in tot.items()},
           "examples": {k: [{"nv": e["nv"], "es": e["es"]} for e in v[:3]]
                        for k, v in ex_all.items()}}
    p = out("finiten", "r1337_probe.json")
    with open(p, "w", encoding="utf-8") as fh:
        json.dump(res, fh, ensure_ascii=False, indent=1, default=str)
    print("saved", p)


if __name__ == "__main__":
    main()
