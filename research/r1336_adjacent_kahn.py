# -*- coding: utf-8 -*-
"""R1336: Level-3 == adjacent-pair Kahn; orbit dichotomy.

(a) identity gate: for any network N with terminals (g,a,b)=(0,1,2),
    D(N) == Delta_{ga,gb}(G),  G = N + ga + gb,
    where Delta is the four-corner sum Z10*Z01 - Z00*Z11 over G
    (Z_ab = forests of G with e1-exp a, e2-exp b; e1=(g,a), e2=(g,b)).
    Proof (3 lines): Z10 = r*(S+T2+P), Z01 = s*(S+T1+P), Z00 = Z(N),
    Z11 = r*s*S  (S = BAD class), and (S+T2+P)(S+T1+P) - Z*S = D(N).
(b) dichotomy scan: orbit-resolved multivar coefficient counts
    (adjacent vs vertex-disjoint pairs) for named graphs.
(c) adjhunt: adversarial coefficient scan of D over sampled networks
    (n<=8) -- the adjacent-orbit coefficient conjecture.
Saves finiten/r1336_*.json.
"""
import itertools
import json
import random
import sys
from fractions import Fraction
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from decycling.paths import out  # noqa: E402


# ---------------- engines ----------------
def all_forests(nv, es):
    F = []
    for mask in range(1 << len(es)):
        parent = list(range(nv))
        ok = True
        mm = mask
        while mm:
            i = (mm & -mm).bit_length() - 1
            mm &= mm - 1
            u, v = es[i]
            ru = u
            while parent[ru] != ru:
                ru = parent[ru]
            rv = v
            while parent[rv] != rv:
                rv = parent[rv]
            if ru == rv:
                ok = False
                break
            parent[ru] = rv
        if ok:
            F.append(mask)
    return F


def poly_of(F, drop=None):
    """dict base-4 exponent key -> count; drop = set of edge-ids to zero out."""
    d = {}
    drop = drop or ()
    for mask in F:
        e = 0
        k = 0
        mm = mask
        while mm:
            if (mm & 1) and (k not in drop):
                e |= 1 << (2 * k)
            mm >>= 1
            k += 1
        d[e] = d.get(e, 0) + 1
    return d


def pmul(A, B):
    C = {}
    g = C.get
    for a, ca in A.items():
        for b, cb in B.items():
            k = a + b
            C[k] = g(k, 0) + ca * cb
    return C


def psub(A, B):
    C = dict(A)
    for b, cb in B.items():
        C[b] = C.get(b, 0) - cb
    return C


def five_classes(nv, es):
    CL = {k: set() for k in ("S", "T1", "T2", "P", "J")}
    for mask in all_forests(nv, es):
        parent = list(range(nv))
        mm = mask
        while mm:
            i = (mm & -mm).bit_length() - 1
            mm &= mm - 1
            u, v = es[i]
            ru = u
            while parent[ru] != ru:
                ru = parent[ru]
            rv = v
            while parent[rv] != rv:
                rv = parent[rv]
            parent[ru] = rv

        def root(x):
            while parent[x] != x:
                x = parent[x]
            return x
        c0, c1, c2 = root(0), root(1), root(2)
        if c0 != c1 and c1 != c2 and c0 != c2:
            CL["S"].add(mask)
        elif c0 == c1 and c0 != c2:
            CL["T1"].add(mask)
        elif c0 == c2 and c0 != c1:
            CL["T2"].add(mask)
        elif c1 == c2 and c0 != c1:
            CL["P"].add(mask)
        else:
            CL["J"].add(mask)
    return CL


def D_poly(nv, es):
    CL = five_classes(nv, es)
    S = poly_of(CL["S"])
    T1 = poly_of(CL["T1"])
    T2 = poly_of(CL["T2"])
    P = poly_of(CL["P"])
    J = poly_of(CL["J"])
    Z = dict(S)
    for d in (T1, T2, P, J):
        for k, c in d.items():
            Z[k] = Z.get(k, 0) + c
    D = psub(pmul(T1, T2), pmul(J, S))
    for k, c in pmul(P, psub(Z, J)).items():
        D[k] = D.get(k, 0) + c
    return D


def nzcount(P):
    neg = [c for c in P.values() if c < 0]
    return len(neg), (min([c for c in P.values() if c != 0] or [0]))


def nz(P):
    return {k: c for k, c in P.items() if c != 0}


# ---------------- mode: identity ----------------
def mode_identity():
    rng = random.Random(13360)
    cases = []
    # structured + random networks as N (terminals 0,1,2)
    for nv in range(3, 7):
        for _ in range(25):
            pairs = [(u, v) for u in range(nv) for v in range(u + 1, nv)]
            es = rng.sample(pairs, rng.randint(2, min(len(pairs), 8)))
            cases.append((nv, es))
    cases += [(5, [(0, 1), (1, 2), (2, 3), (3, 4), (4, 0)]),
              (5, [(0, 3), (0, 4), (1, 3), (1, 4), (2, 3), (2, 4)]),
              (3, [(0, 1), (0, 2)]), (3, [(0, 1), (1, 2)]),
              (3, [(0, 1), (1, 2), (0, 2)])]
    n_ok = 0
    fails = []
    for (nv, es) in cases:
        # D(N)
        D = nz(D_poly(nv, es))
        # G = N + (0,1) + (0,2); e1 index = len(es), e2 = len(es)+1
        esG = es + [(0, 1), (0, 2)]
        m = len(esG)
        i, j = m - 2, m - 1
        F = all_forests(nv, esG)
        def filt(want):
            d = {}
            for mask in F:
                if ((mask >> i) & 1, (mask >> j) & 1) != want:
                    continue
                e = 0
                k = 0
                mm = mask
                while mm:
                    if mm & 1:
                        e |= 1 << (2 * k)
                    mm >>= 1
                    k += 1
                d[e] = d.get(e, 0) + 1
            return d
        Z10 = filt((1, 0))
        Z01 = filt((0, 1))
        Z00 = filt((0, 0))
        Z11 = filt((1, 1))
        Dg = nz(psub(pmul(Z10, Z01), pmul(Z00, Z11)))
        # both products carry the common offset (digit1 at i) + (digit1 at j);
        # normalize by removing it, and verify top slots are exactly (1,1)
        off = (1 << (2 * (m - 2))) + (1 << (2 * (m - 1)))
        Dg2 = {}
        ok_vars = True
        for k, c in Dg.items():
            if ((k >> (2 * (m - 2))) & 3) != 1 or ((k >> (2 * (m - 1))) & 3) != 1:
                ok_vars = False
            Dg2[k - off] = c
        if Dg2 == D and ok_vars:
            n_ok += 1
        else:
            fails.append({"nv": nv, "es": es, "ok_vars": ok_vars,
                          "D_terms": len(D), "Delta_terms": len(Dg2)})
    res = {"identity_cases": len(cases), "identity_ok": n_ok,
           "failures": fails[:10]}
    print(json.dumps(res), flush=True)
    p = out("finiten", "r1336_identity.json")
    with open(p, "w", encoding="utf-8") as fh:
        json.dump(res, fh, ensure_ascii=False, indent=1, default=str)
    return res


# ---------------- mode: dichotomy ----------------
def _delta_pair(nv, es, i, j):
    F = all_forests(nv, es)
    def filt(want):
        d = {}
        for mask in F:
            if ((mask >> i) & 1, (mask >> j) & 1) != want:
                continue
            e = 0
            k = 0
            mm = mask
            while mm:
                if mm & 1:
                    e |= 1 << (2 * k)
                mm >>= 1
                k += 1
            d[e] = d.get(e, 0) + 1
        return d
    Z10 = filt((1, 0))
    Z01 = filt((0, 1))
    Z00 = filt((0, 0))
    Z11 = filt((1, 1))
    return psub(pmul(Z10, Z01), pmul(Z00, Z11))


def mode_dichotomy():
    """orbit-resolved coefficient scan; full sweep for m<=10, reps for larger."""
    jobs = []
    # full-sweep graphs (m<=10)
    full = [
        ("K4", 4, list(itertools.combinations(range(4), 2))),
        ("K5", 5, list(itertools.combinations(range(5), 2))),
        ("K23", 5, [(0, 3), (0, 4), (1, 3), (1, 4), (2, 3), (2, 4)]),
        ("K24stand", 6, [(i, j) for i in (0, 1) for j in range(2, 6)]),
        ("W4", 5, [(0, 1), (1, 2), (2, 3), (3, 4), (4, 0), (0, 2)]),
        ("W5", 6, [(0, 1), (1, 2), (2, 3), (3, 4), (4, 0), (0, 5),
                   (1, 5), (2, 5), (3, 5), (4, 5)]),
        ("K33full", 6, [(i, j) for i in range(3) for j in range(3, 6)]),
        ("ladder4", 8, [(0, 1), (1, 2), (2, 3), (0, 4), (1, 5), (2, 6),
                        (3, 7), (4, 5), (5, 6), (6, 7)]),
    ]
    for name, nv, es in full:
        jobs.append((name, nv, es, [(i, j) for i in range(len(es))
                                    for j in range(i + 1, len(es))]))
    # orbit-rep graphs (larger m)
    Q3 = [(0, 1), (0, 2), (0, 4), (1, 3), (1, 5), (2, 3), (2, 6),
          (3, 7), (4, 5), (4, 6), (5, 7), (6, 7)]
    jobs.append(("Q3reps", 8, Q3, [(0, 1), (0, 4-0-0), (0, 5), (0, 8), (0, 9)]))
    # note: explicit rep pairs below (recomputed indices by lookup)
    def idx(es, e):
        e = tuple(sorted(e))
        return es.index(e)
    q3_reps = [(idx(Q3, (0, 1)), idx(Q3, (0, 2))),   # adjacent (share 0)
               (idx(Q3, (0, 1)), idx(Q3, (2, 3))),   # disjoint, translate class
               (idx(Q3, (0, 1)), idx(Q3, (6, 7))),   # disjoint, antipodal
               (idx(Q3, (0, 1)), idx(Q3, (2, 6))),   # disjoint, cross class A
               (idx(Q3, (0, 1)), idx(Q3, (4, 5))),   # disjoint, translate class
               (idx(Q3, (0, 1)), idx(Q3, (4, 6)))]   # disjoint, cross class B
    jobs[-1] = ("Q3reps", 8, Q3, q3_reps)
    K34 = [(i, j) for i in range(3) for j in range(3, 7)]
    k34_reps = [(idx(K34, (0, 3)), idx(K34, (0, 4))),   # adjacent same-u
                (idx(K34, (0, 3)), idx(K34, (1, 3))),   # adjacent same-v
                (idx(K34, (0, 3)), idx(K34, (1, 4)))]   # disjoint
    jobs.append(("K34reps", 7, K34, k34_reps))
    K6 = list(itertools.combinations(range(6), 2))
    k6_reps = [(idx(K6, (0, 1)), idx(K6, (0, 2))),
               (idx(K6, (0, 1)), idx(K6, (2, 3)))]
    jobs.append(("K6reps", 6, K6, k6_reps))
    K7 = list(itertools.combinations(range(7), 2))
    k7_reps = [(idx(K7, (0, 1)), idx(K7, (0, 2))),
               (idx(K7, (0, 1)), idx(K7, (2, 3)))]
    jobs.append(("K7reps", 7, K7, k7_reps))
    rows = []
    for name, nv, es, pairs in jobs:
        for (i, j) in pairs:
            Dp = _delta_pair(nv, es, i, j)
            nc, mn = nzcount(Dp)
            kind = "adj" if (set(es[i]) & set(es[j])) else "dis"
            rows.append({"name": name, "pair": [es[i], es[j]], "kind": kind,
                         "n_neg": nc, "min_coeff": mn, "n_terms": len(nz(Dp))})
            print("  %-9s %-3s %-14s %-14s neg=%d min=%d" %
                  (name, kind, es[i], es[j], nc, mn), flush=True)
    res = {"rows": rows}
    p = out("finiten", "r1336_dichotomy.json")
    with open(p, "w", encoding="utf-8") as fh:
        json.dump(res, fh, ensure_ascii=False, indent=1, default=str)
    return res


# ---------------- mode: adjhunt ----------------
def mode_adjhunt():
    """coefficient scan of D over sampled N (n<=8, m<=12) -- adjacent orbit."""
    rng = random.Random(13362)
    n_graphs = 0
    n_bad = 0
    worst = None
    for trial in range(120):
        nv = rng.choice([6, 7, 8])
        pairs = [(u, v) for u in range(nv) for v in range(u + 1, nv)]
        k = rng.randint(6, 12)
        es = rng.sample(pairs, k)
        D = D_poly(nv, es)
        nc, mn = nzcount(D)
        n_graphs += 1
        if nc:
            n_bad += 1
            print("  NEG", nv, es, nc, mn, flush=True)
        if worst is None or mn < worst[0]:
            worst = (mn, nv, es)
        if (trial + 1) % 30 == 0:
            print("  adjhunt %d/120, worst=%s" % (trial + 1, worst[0]), flush=True)
    res = {"n_graphs": n_graphs, "n_bad": n_bad,
           "worst": {"min_coeff": worst[0], "nv": worst[1], "edges": worst[2]}}
    print(json.dumps(res), flush=True)
    p = out("finiten", "r1336_adjhunt.json")
    with open(p, "w", encoding="utf-8") as fh:
        json.dump(res, fh, ensure_ascii=False, indent=1, default=str)
    return res


# ---------------- mode: injgate ----------------
def mode_injgate():
    """partial injection: (F in J, F' in S), F contains a terminal edge
    t in {ab, ga, gb} (priority ab>ga>gb) -> (A,B) = (F-t, F'+t),
    canonically oriented into (T1 x T2) or (P x notJ).
    Checks: legality (class membership), multiset preservation, global injectivity,
    coverage. Proved piece of coefficient-level Level-3."""
    import itertools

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

    def gate(nv, es):
        def eidx(e):
            e = tuple(sorted(e))
            return es.index(e) if e in es else None
        i_ab, i_ga, i_gb = eidx((1, 2)), eidx((0, 1)), eidx((0, 2))
        CL = five_classes(nv, es)
        def cls(mask):
            for c in ("S", "T1", "T2", "P", "J"):
                if mask in CL[c]:
                    return c
            return "?"
        covered = total = badv = badi = 0
        seen = {}
        ex = []
        for F in CL["J"]:
            for Fp in CL["S"]:
                total += 1
                t = None
                if i_ab is not None and (F >> i_ab) & 1:
                    t = i_ab
                elif i_ga is not None and (F >> i_ga) & 1:
                    t = i_ga
                elif i_gb is not None and (F >> i_gb) & 1:
                    t = i_gb
                if t is None:
                    continue
                covered += 1
                A = F & ~(1 << t)
                B = Fp | (1 << t)
                ori = canon(cls(A), cls(B))
                if ori is None:
                    badv += 1
                    continue
                img = (A, B) if ori == 0 else (B, A)
                if img in seen:
                    badi += 1
                else:
                    seen[img] = (F, Fp)
        return total, covered, badv, badi

    rng = random.Random(61)
    tot = [0, 0, 0, 0]
    cases = 0
    pairs4 = [(u, v) for u in range(4) for v in range(u + 1, 4)]
    for bits in range(1, 1 << 6):
        es = [pairs4[i] for i in range(6) if bits >> i & 1]
        r = gate(4, es)
        cases += 1
        for k in range(4):
            tot[k] += r[k]
    for trial in range(400):
        nv = rng.choice([5, 6, 7])
        pairs = [(u, v) for u in range(nv) for v in range(u + 1, nv)]
        es = rng.sample(pairs, rng.randint(3, min(len(pairs), 9)))
        r = gate(nv, es)
        cases += 1
        for k in range(4):
            tot[k] += r[k]
    res = {"cases": cases, "JxS_pairs": tot[0], "covered": tot[1],
           "coverage_pct": round(100.0 * tot[1] / max(1, tot[0]), 1),
           "bad_validity": tot[2], "bad_injectivity": tot[3]}
    print(json.dumps(res), flush=True)
    p = out("finiten", "r1336_injgate.json")
    with open(p, "w", encoding="utf-8") as fh:
        json.dump(res, fh, ensure_ascii=False, indent=1, default=str)
    return res


if __name__ == "__main__":
    mode = sys.argv[1] if len(sys.argv) > 1 else "identity"
    if mode == "identity":
        mode_identity()
    elif mode == "dichotomy":
        mode_dichotomy()
    elif mode == "adjhunt":
        mode_adjhunt()
    elif mode == "injgate":
        mode_injgate()
