# -*- coding: utf-8 -*-
"""R1335: Level-3 as a covariance inequality -- equivalence-chain verification
and universal-bound gap analysis (2026-10-10).

Objects.  For a network N with terminals {g,2,3} (code labels {0,1,2}),
classes: S = g|2|3, T1 = g2|3, T2 = g3|2, P = g|23, J = g23 (forest weight
sums), Z = S+T1+T2+P+J, mu = normalized forest measure.  R1334 Level-3:
    D := (T1+P)(T2+P) - S(J-P) >= 0.

Verified here (exact; gates G1-G8):
  G1  D == T1*T2 + P*Z - J*(P+S)                       [sympy]
  G2  D == P*Z - (J*Z - (T1+J)(T2+J))                  [sympy]  (covariance form)
      => Level-3  <=>  Cov_mu(g~2; g~3) <= P/Z = mu(g|23)
  G3  gap identity: U_min - P/Z == Cov + (t_min_side - P/Z),
      U_min = min-marginal universal bound [sympy + Fraction sweep]
  G4  containment gap: mu(2~3) - mu(g|23) == mu(g23)   [trivial, recorded]
  G5  R_s restricted to the merged (0,1) subspace == 2 * Ksym(P5);
      charpoly == lam^5+2lam^4-5lam^3-2lam^2+4lam,
      spectrum {-(1+sqrt5), -1, 0, 1, sqrt5-1}         [exact integers]
  G6  cross-pair Q = MS(0,1)^T R_s MS(0,1) sym. spectrum { -1±sqrt10, ±2 }
  G7  for fiber-merged states: P_of15(v) == P5(v)      [all u]
  G8  cut-vertex separator 0 | {1},{2}  =>  D == 0  exactly.

Sweeps:
  sweep     : Fraction battery (4-vertex all, named graphs, randoms) -- D>=0,
              identities exact, Cov<=p, universal-sufficiency count
  triangle  : family (triangle N, weights c,c,c ...): U/T -> 2 table
  coeff5    : coefficient-level sweep of D, ALL 5-vertex labelled graphs
              (orbit-reduced), independent weights
  coeff6    : coefficient-level sweep, sampled 6-vertex + structured
  adv       : adversarial value search (n<=10, extreme weight directions),
              float prefilter + Fraction verdict
  sep       : equality-structure scan (separator family + random zeros)
Saves finiten/r1335_*.json via decycling.paths.out.
"""
import itertools
import json
import random
import sys
from fractions import Fraction
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from decycling.paths import out  # noqa: E402

import sympy as sp  # noqa: E402


# ------------------------------------------------------------------ classes
def class_masks(nv, edges):
    """Return (S,T1,T2,P,J) as dicts mask->1 (mask = subset of edges)."""
    m = len(edges)
    cls = {k: {} for k in "S T1 T2 P J".split()}
    for mask in range(1 << m):
        parent = list(range(nv))
        ok = True
        mm = mask
        while mm:
            i = (mm & -mm).bit_length() - 1
            mm &= mm - 1
            u, v = edges[i]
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
        if not ok:
            continue
        def root(x):
            while parent[x] != x:
                x = parent[x]
            return x
        c0, c1, c2 = root(0), root(1), root(2)
        if c0 != c1 and c1 != c2 and c0 != c2:
            key = "S"
        elif c0 == c1 and c0 != c2:
            key = "T1"
        elif c0 == c2 and c0 != c1:
            key = "T2"
        elif c1 == c2 and c0 != c1:
            key = "P"
        else:
            key = "J"
        cls[key][mask] = 1
    return cls


def masks_to_frac(nv, edges, wts):
    cls = class_masks(nv, edges)
    res = {}
    for k in cls:
        tot = Fraction(0)
        for mask in cls[k]:
            w = Fraction(1)
            mm = mask
            while mm:
                i = (mm & -mm).bit_length() - 1
                mm &= mm - 1
                w *= wts[i]
            tot += w
        res[k] = tot
    return res


# base-4 encoding for polynomial arithmetic (exponent 0..2 fits 2 bits)
def enc4(mask):
    e = 0
    i = 0
    while mask:
        if mask & 1:
            e |= 1 << (2 * i)
        mask >>= 1
        i += 1
    return e


E4 = [enc4(x) for x in range(1 << 20)]


def poly_of_masks(masks):
    return {E4[mask]: 1 for mask in masks}


def polymul(A, B):
    C = {}
    get = C.get
    for a, ca in A.items():
        for b, cb in B.items():
            k = a + b
            C[k] = get(k, 0) + ca * cb
    return C


def polyadd(A, B):
    C = dict(A)
    for b, cb in B.items():
        C[b] = C.get(b, 0) + cb
    return C


def polysub(A, B):
    C = dict(A)
    for b, cb in B.items():
        C[b] = C.get(b, 0) - cb
    return C


def poly_eval(P, wts):
    tot = Fraction(0)
    for k, c in P.items():
        if c == 0:
            continue
        w = Fraction(1)
        kk = k
        i = 0
        while kk:
            e = kk & 3
            if e:
                w *= wts[i] ** e
            kk >>= 2
            i += 1
        tot += c * w
    return tot


def D_poly_of(nv, edges):
    cls = class_masks(nv, edges)
    S = poly_of_masks(cls["S"])
    T1 = poly_of_masks(cls["T1"])
    T2 = poly_of_masks(cls["T2"])
    P = poly_of_masks(cls["P"])
    J = poly_of_masks(cls["J"])
    Z = polyadd(polyadd(S, T1), polyadd(polyadd(T2, P), J))
    D = polysub(polyadd(polymul(T1, T2), polymul(P, Z)),
                polymul(J, polyadd(P, S)))
    return D, cls, Z


# ------------------------------------------------------------- named graphs
def known_networks():
    nets = []
    # all 4-vertex labelled graphs, terminals {0,1,2}, extra {3}
    pairs4 = [(0, 1), (0, 2), (1, 2), (0, 3), (1, 3), (2, 3)]
    for bits in range(1, 64):
        es = [pairs4[i] for i in range(6) if bits >> i & 1]
        nets.append(("v4_%02d" % bits, 4, es))
    # named
    nets.append(("C5_012", 5, [(0, 1), (1, 2), (2, 3), (3, 4), (4, 0)]))
    nets.append(("C5_021", 5, [(0, 2), (2, 1), (1, 3), (3, 4), (4, 0)]))
    nets.append(("K5_012", 5, list(itertools.combinations(range(5), 2))))
    nets.append(("K23_012_34hub", 5, [(0, 3), (0, 4), (1, 3), (1, 4),
                                      (2, 3), (2, 4)]))
    nets.append(("K24_term012", 6, [(i, j) for i in (0, 1) for j in range(2, 6)]))
    nets.append(("K33_t012", 6, [(i, j) for i in range(3) for j in range(3, 6)]))
    nets.append(("Petersen", 10, [(0, 1), (1, 2), (2, 3), (3, 4), (4, 0),
                                  (0, 5), (1, 6), (2, 7), (3, 8), (4, 9),
                                  (5, 7), (7, 9), (9, 6), (6, 8), (8, 5)]))
    nets.append(("ladder3", 6, [(0, 1), (1, 2), (0, 3), (1, 4), (2, 5),
                                (3, 4), (4, 5)]))
    nets.append(("ladder4", 8, [(0, 1), (1, 2), (2, 3), (0, 4), (1, 5),
                                (2, 6), (3, 7), (4, 5), (5, 6), (6, 7)]))
    nets.append(("theta123", 5, [(0, 1), (0, 2), (1, 2)]))
    nets.append(("K4_012", 4, [(0, 1), (1, 2), (2, 0), (0, 3), (1, 3), (2, 3)]))
    nets.append(("grid23", 6, [(0, 1), (1, 2), (3, 4), (4, 5), (0, 3), (1, 4), (2, 5)]))
    nets.append(("star3", 4, [(0, 1), (0, 2), (0, 3)]))
    nets.append(("path2", 3, [(0, 1), (1, 2)]))
    nets.append(("path021", 3, [(0, 1), (0, 2)]))
    nets.append(("tri3", 3, [(0, 1), (1, 2), (0, 2)]))
    return nets


# ============================================================== mode: gates
def mode_gates():
    res = {}
    S, T1, T2, P, J = sp.symbols("S T1 T2 P J", positive=True)
    Z = S + T1 + T2 + P + J
    Dq = (T1 + P) * (T2 + P) - S * (J - P)
    g1 = sp.simplify(Dq - (T1 * T2 + P * Z - J * (P + S))) == 0
    g2 = sp.simplify(Dq - (P * Z - (J * Z - (T1 + J) * (T2 + J)))) == 0
    # gap identity:  U - P/Z - Cov == (t_side - P/Z)
    t1s = T1
    U = (T1 + J) * (Z - T2 - J) / Z ** 2   # assumes muX <= muY
    Cov = J / Z - (T1 + J) * (T2 + J) / Z ** 2
    gap = sp.simplify(U - P / Z - Cov - (t1s - P) / Z)
    g3 = gap == 0
    # Level-3 <=> 2*mu(XY) <= mu(Z) + mu(X)mu(Y)
    X8 = (T1 + J) / Z
    Y8 = (T2 + J) / Z
    Zc = P + J
    lvl3 = sp.simplify(Dq / Z ** 2 - (P / Z - Cov))
    g2b = sp.simplify(lvl3) == 0
    # halfway form: D/Z^2 == muX*muY - (j - p) ; and 2j <= mu(Z)+muX*muY
    g2c = sp.simplify(Dq / Z ** 2 - (X8 * Y8 - (J - P) / Z)) == 0
    g2d = sp.simplify((2 * J / Z - (P + J) / Z - X8 * Y8) + Dq / Z ** 2) == 0
    res["G1_D_forms"] = bool(g1)
    res["G2_cov_form"] = bool(g2)
    res["G2b_D_eq_Z2_margin"] = bool(g2b)
    res["G2c_halfway_form"] = bool(g2c)
    res["G3_gap_identity"] = bool(g3)
    print(json.dumps(res), flush=True)
    p = out("finiten", "r1335_gates.json")
    with open(p, "w", encoding="utf-8") as fh:
        json.dump(res, fh, ensure_ascii=False, indent=1)
    return res


# ============================================================= mode: matrix
def mode_matrix():
    import numpy as np
    from research.r1293_k4m_transfer import PARTS
    from research.r1333_crosspair import build_Rs_int, MS
    Rs = build_Rs_int()
    merged = [k for k in range(15) if PARTS[k][0] == PARTS[k][1]]
    assert len(merged) == 5, merged
    # coordinate order (S,T1,T2,P,J)
    def find(pi):
        return PARTS.index(pi)
    order = [find((0, 0, 1, 2)),   # {01|2|3}  S
             find((0, 0, 0, 1)),   # {012|3}   T1 (canon will map)
             find((0, 0, 1, 0)),   # {013|2}   T2
             find((0, 0, 1, 1)),   # {01|23}   P
             find((0, 0, 0, 0))]   # {0123}    J
    assert set(order) == set(merged), (order, merged)
    P5s = Rs[np.ix_(order, order)]
    # predicted: 2 * Ksym(P5), Ksym from Q = S(J-P) - (T1+P)(T2+P)
    Ksym = sp.zeros(5, 5)
    # Q = SJ - SP - T1T2 - T1P - T2P - P^2 ; indices S,T1,T2,P,J = 0..4
    for (i, j, c) in [(0, 4, 1), (0, 3, -1), (1, 2, -1), (1, 3, -1),
                      (2, 3, -1), (3, 3, -1)]:
        if i == j:
            Ksym[i, j] += c
        else:
            Ksym[i, j] += sp.Rational(c, 2)
            Ksym[j, i] += sp.Rational(c, 2)
    pred = (2 * Ksym)
    match = all(int(pred[i, j]) == int(P5s[i, j])
                for i in range(5) for j in range(5))
    lam = sp.symbols("lam")
    chp = sp.expand(sp.Matrix(P5s.tolist()).charpoly(lam).as_expr())
    chp_pred = sp.expand(lam ** 5 + 2 * lam ** 4 - 5 * lam ** 3 - 2 * lam ** 2 + 4 * lam)
    chp_ok = sp.simplify(chp - chp_pred) == 0
    roots = sp.roots(sp.Poly(chp_pred, lam))
    # cross-pair Q from r1333
    M = MS((0, 1))
    Q = M.T @ Rs @ M
    Qs = Q.astype(float)
    Qs = 0.5 * (Qs + Qs.T)
    ev = np.linalg.eigvalsh(Qs)
    ev = [round(float(x), 6) for x in ev if abs(x) > 1e-9]
    # fiber-merge identity G7 on random realizable states
    import random as _r
    rng = _r.Random(1335)
    from research.r1325_mine import gen_realizable, P_of15
    from research.r1293_k4m_transfer import merge_blocks
    W = np.zeros((15, 15), dtype=np.int64)
    for k in range(15):
        pi = PARTS[k]
        pi2 = merge_blocks(pi, (0, 1))
        W[PARTS.index(pi2), k] += 1
    ok7 = True
    for a in gen_realizable(rng, 40):
        u = np.array([int(x) for x in a["u"]], dtype=np.int64)
        v = (W @ u).tolist()
        p15 = P_of15([Fraction(x) for x in v])
        s5 = v[PARTS.index((0, 0, 1, 2))]
        t1 = v[PARTS.index((0, 0, 0, 1))]
        t2 = v[PARTS.index((0, 0, 1, 0))]
        pp = v[PARTS.index((0, 0, 1, 1))]
        jj = v[PARTS.index((0, 0, 0, 0))]
        p5 = s5 * (jj - pp) - (t1 + pp) * (t2 + pp)
        if p15 != p5:
            ok7 = False
            break
    res = {"merged_idx": order, "restriction_matches_2Ksym": bool(match),
           "charpoly": str(chp), "charpoly_ok": bool(chp_ok),
           "roots": {str(k): v for k, v in roots.items()},
           "cross_Q_spec": ev, "cross_Q_sumsq": int(np.sum(Q * Q)),
           "G7_fiber_identity": bool(ok7)}
    print(json.dumps(res), flush=True)
    p = out("finiten", "r1335_matrix.json")
    with open(p, "w", encoding="utf-8") as fh:
        json.dump(res, fh, ensure_ascii=False, indent=1, default=str)
    return res


# ============================================================== mode: sweep
def mode_sweep():
    rng = random.Random(13350)
    rows = []
    n_ok = 0
    n_bad = 0
    n_univ_suffice = 0
    n_univ_suffice_pos = 0
    n_covpos = 0
    ratios = []
    examples_univ = []
    min_D = None
    min_margin = None
    min_margin_name = None
    for name, nv, es in known_networks():
        for trial in range(3):
            if trial == 0:
                wts = [Fraction(1)] * len(es)
            elif trial == 1:
                wts = [Fraction(rng.randint(1, 6)) for _ in es]
            else:
                wts = [Fraction(rng.randint(1, 10 ** 3), rng.randint(1, 10 ** 3))
                       for _ in es]
            cl = masks_to_frac(nv, es, wts)
            S, T1, T2, P, J = cl["S"], cl["T1"], cl["T2"], cl["P"], cl["J"]
            Z = S + T1 + T2 + P + J
            D1 = (T1 + P) * (T2 + P) - S * (J - P)
            D2 = P * Z - (J * Z - (T1 + J) * (T2 + J))
            D3 = T1 * T2 + P * Z - J * (P + S)
            ok_forms = (D1 == D2 == D3)
            if Z == 0:
                continue
            muX = (T1 + J) / Z
            muY = (T2 + J) / Z
            Cov = J / Z - muX * muY
            p = P / Z
            muZ = (P + J) / Z
            if muX <= muY:
                U = muX * (1 - muY)
                tside = T1 / Z
            else:
                U = muY * (1 - muX)
                tside = T2 / Z
            Dpos = D1 >= 0
            cov_ok = Cov <= p
            gap_ok = (U - p - Cov - (tside - p)) == 0
            cont_ok = ((muZ - p) - J / Z) == 0
            margin = p - Cov
            if min_margin is None or margin < min_margin:
                min_margin = margin
                min_margin_name = "%s_t%d" % (name, trial)
            if min_D is None or D1 < min_D:
                min_D = D1
            if Dpos and cov_ok and ok_forms and gap_ok:
                n_ok += 1
            else:
                n_bad += 1
                rows.append({"name": name, "trial": trial, "D": str(D1),
                             "ok_forms": ok_forms, "Dpos": Dpos, "cov_ok": cov_ok})
            if U <= p:
                n_univ_suffice += 1
                if Cov > 0:
                    n_univ_suffice_pos += 1
                    examples_univ.append({"name": name, "trial": trial,
                                          "Cov": str(Cov), "p": str(p),
                                          "U": str(U)})
            if Cov > 0:
                n_covpos += 1
                ratio = U / p if p > 0 else None
                if ratio is not None:
                    ratios.append((float(ratio), name, trial))
    ratios.sort()
    res = {"n_ok": n_ok, "n_bad": n_bad,
           "identity_failures": rows[:30],
           "n_universal_suffices_all": n_univ_suffice,
           "n_cov_pos": n_covpos,
           "n_univ_suffices_cov_pos": n_univ_suffice_pos,
           "univ_suffice_examples": examples_univ[:15],
           "U_over_T_min": ratios[0] if ratios else None,
           "U_over_T_max": ratios[-1] if ratios else None,
           "min_D_seen": str(min_D), "min_margin": str(min_margin),
           "min_margin_name": min_margin_name}
    print(json.dumps(res), flush=True)
    p = out("finiten", "r1335_sweep.json")
    with open(p, "w", encoding="utf-8") as fh:
        json.dump(res, fh, ensure_ascii=False, indent=1, default=str)
    return res


# =========================================================== mode: triangle
def mode_triangle():
    c = sp.symbols("c", positive=True)
    # triangle on {0,1,2}, edges (0,1)=x,(0,2)=y,(1,2)=z -> D = z + z^2 only
    x, y, z = sp.symbols("x y z", positive=True)
    # forests: S=1; T1={x}=x; T2={y}=y; P={z}=z; J={xy,xz,yz}
    S, T1, T2, P, J = sp.Integer(1), x, y, z, x * y + x * z + y * z
    Z = S + T1 + T2 + P + J
    D = sp.expand((T1 + P) * (T2 + P) - S * (J - P))
    assert sp.simplify(D - (z + z ** 2)) == 0
    # uniform weights c: U/T ratio
    xs = {x: c, y: c, z: c}
    tt = {k: sp.simplify(v.subs(xs)) for k, v in
          [("S", S), ("T1", T1), ("T2", T2), ("P", P), ("J", J)]}
    Zc = sp.simplify(Z.subs(xs))
    Cov = sp.simplify(tt["J"] / Zc - (tt["T1"] + tt["J"]) / Zc * (tt["T2"] + tt["J"]) / Zc)
    pc = sp.simplify(tt["P"] / Zc)
    U = sp.simplify((tt["T1"] + tt["J"]) / Zc * (1 - (tt["T2"] + tt["J"]) / Zc))
    ratio = sp.simplify(U / pc)
    lim = sp.limit(ratio, c, sp.oo)
    tab = []
    for cval in [1, 2, 4, 8, 16, 100, 10 ** 4]:
        subs = {c: cval}
        tab.append({"c": cval, "U": str(sp.nsimplify(U.subs(subs))),
                    "T_p": str(sp.nsimplify(pc.subs(subs))),
                    "Cov": str(sp.nsimplify(Cov.subs(subs))),
                    "U_over_T": float(sp.N(ratio.subs(subs), 12)),
                    "U_minus_T": str(sp.nsimplify((U - pc).subs(subs))),
                    "U_minus_T_minus_Cov": str(sp.nsimplify((U - pc - Cov).subs(subs)))})
    # also path 1-g-2 (separator): D=1*b+b^2 positive structure
    res = {"D_triangle": "z + z^2 (independent of x,y)",
           "U": str(U), "T": str(pc), "Cov": str(Cov),
           "U_over_T_limit": str(lim), "table": tab}
    print(json.dumps(res, default=str), flush=True)
    p = out("finiten", "r1335_triangle.json")
    with open(p, "w", encoding="utf-8") as fh:
        json.dump(res, fh, ensure_ascii=False, indent=1, default=str)
    return res


# ============================================================ mode: coeff5
def _coeff_scan_one(nv, es):
    D, cls, Z = D_poly_of(nv, es)
    neg = [c for c in D.values() if c < 0]
    nz = [c for c in D.values() if c != 0]
    return len(neg), (min(neg) if neg else 0), len(nz)


def orbit_key(nv, pairs, es, perms):
    best = None
    for p in perms:
        img = tuple(sorted(tuple(sorted((p[u], p[v]))) for (u, v) in es))
        code = 0
        for (u, v) in img:
            idx = pairs.index((u, v))
            code |= 1 << idx
        if best is None or code < best:
            best = code
    return best


def mode_coeff5():
    pairs = [(u, v) for u in range(5) for v in range(u + 1, 5)]  # 10 edges
    perms = []
    for s12 in [0, 1]:
        for s34 in [0, 1]:
            def mk(u, s12=s12, s34=s34):
                if u == 1 and s12:
                    return 2
                if u == 2 and s12:
                    return 1
                if u == 3 and s34:
                    return 4
                if u == 4 and s34:
                    return 3
                return u
            perms.append([mk(u) for u in range(5)])
    seen = {}
    for bits in range(1, 1 << 10):
        es = [pairs[i] for i in range(10) if bits >> i & 1]
        key = orbit_key(5, pairs, es, perms)
        seen.setdefault(key, []).append(bits)
    reps = sorted(seen.keys())
    print("orbits:", len(reps), "total graphs:", sum(len(v) for v in seen.values()),
          flush=True)
    bad = []
    nneg_total = 0
    worst = None
    for cnt, key in enumerate(reps):
        es = [pairs[i] for i in range(10) if key >> i & 1]
        nneg, minc, nterms = _coeff_scan_one(5, es)
        if nneg:
            bad.append({"edges": es, "orbit_size": len(seen[key]),
                        "nneg": nneg, "minc": minc})
        nneg_total += nneg * len(seen[key])
        if worst is None or minc < worst[0]:
            worst = (minc, es, len(seen[key]), nneg)
        if (cnt + 1) % 64 == 0:
            print("  rep %d/%d done, bad_so_far=%d" % (cnt + 1, len(reps), len(bad)),
                  flush=True)
    res = {"n_orbits": len(reps), "bad_orbits": len(bad),
           "bad_examples": bad[:20], "total_graphs": 1024,
           "worst": {"min_coeff": worst[0], "edges": worst[1],
                     "orbit_size": worst[2], "nneg": worst[3]}}
    print(json.dumps(res), flush=True)
    p = out("finiten", "r1335_coeff5.json")
    with open(p, "w", encoding="utf-8") as fh:
        json.dump(res, fh, ensure_ascii=False, indent=1, default=str)
    return res


# ============================================================ mode: coeff6
def mode_coeff6():
    rng = random.Random(13356)
    pairs = [(u, v) for u in range(6) for v in range(u + 1, 6)]
    nets = []
    for p_edge in [0.25, 0.4, 0.55, 0.7]:
        for _ in range(45):
            es = [e for e in pairs if rng.random() < p_edge]
            if len(es) > 15 or len(es) < 4:
                continue
            nets.append(("rand_p%.2f" % p_edge, es))
    # structured
    struct = {
        "C6": [(0, 1), (1, 2), (2, 3), (3, 4), (4, 5), (5, 0)],
        "K23plus": [(0, 3), (0, 4), (1, 3), (1, 4), (2, 5), (0, 5)],
        "K24": [(i, j) for i in (0, 1) for j in range(2, 6)],
        "K33": [(i, j) for i in range(3) for j in range(3, 6)],
        "ladder3": [(0, 1), (1, 2), (0, 3), (1, 4), (2, 5), (3, 4), (4, 5)],
        "grid2x3": [(0, 1), (1, 2), (3, 4), (4, 5), (0, 3), (1, 4), (2, 5)],
        "K4p2": [(0, 1), (1, 2), (2, 0), (0, 3), (1, 3), (2, 3), (3, 4), (4, 5)],
        "wheel5": [(0, 1), (1, 2), (2, 3), (3, 4), (4, 0), (0, 5), (1, 5),
                   (2, 5), (3, 5), (4, 5)],
        "K6minus": [e for e in pairs if e != (3, 4)],
    }
    for k, es in struct.items():
        nets.append((k, es))
    rows = []
    nbad = 0
    worst = None
    for name, es in nets:
        if len(es) > 16:
            continue
        nneg, minc, nterms = _coeff_scan_one(6, es)
        if nneg:
            nbad += 1
            rows.append({"name": name, "edges": es, "nneg": nneg, "minc": minc})
        if worst is None or minc < worst[0]:
            worst = (minc, name, es, nneg)
    res = {"n_graphs": len(nets), "n_bad": nbad, "bad": rows[:20],
           "worst": {"min_coeff": worst[0], "name": worst[1],
                     "edges": worst[2], "nneg": worst[3]}}
    print(json.dumps(res)[:800], flush=True)
    p = out("finiten", "r1335_coeff6.json")
    with open(p, "w", encoding="utf-8") as fh:
        json.dump(res, fh, ensure_ascii=False, indent=1, default=str)
    return res


# =============================================================== mode: adv
def mode_adv():
    rng = random.Random(13357)
    nets = []
    for nv in range(6, 11):
        for _ in range(20):
            pairs = [(u, v) for u in range(nv) for v in range(u + 1, nv)]
            k = rng.randint(6, min(12, len(pairs)))
            es = rng.sample(pairs, k)
            nets.append(("rnd_n%d" % nv, nv, es))
    nets += [(n, nn, e) for (n, nn, e) in known_networks()
             if len(e) <= 12 and nn <= 10]
    out_rows = []
    best = None
    for idx, (name, nv, es) in enumerate(nets):
        cls = class_masks(nv, es)
        m = len(es)
        def eval_classes(wts):
            outd = {}
            for c in cls:
                tot = Fraction(0)
                for mask in cls[c]:
                    w = Fraction(1)
                    mm = mask
                    i = 0
                    while mm:
                        if mm & 1:
                            w *= wts[i]
                        mm >>= 1
                        i += 1
                    tot += w
                outd[c] = tot
            return outd
        bestD = None
        bestw = None
        for trial in range(40):
            kind = trial % 4
            if kind == 0:
                w = [Fraction(1)] * m
            elif kind == 1:
                t = rng.choice([Fraction(1, 10), Fraction(1, 3), Fraction(3), Fraction(10)])
                w = [t] * m
            elif kind == 2:
                w = [Fraction(rng.randint(1, 10), rng.randint(1, 10)) for _ in range(m)]
            else:
                t = rng.choice([Fraction(1, 8), Fraction(1, 2), Fraction(2), Fraction(8)])
                w = [t ** rng.randint(0, 4) for _ in range(m)]
            cl = eval_classes(w)
            Dv = (cl["T1"] + cl["P"]) * (cl["T2"] + cl["P"]) - cl["S"] * (cl["J"] - cl["P"])
            Zv = cl["S"] + cl["T1"] + cl["T2"] + cl["P"] + cl["J"]
            marg = Dv / (Zv * Zv)
            if bestD is None or marg < bestD:
                bestD = marg
                bestw = w
        if best is None or bestD < best[0]:
            best = (bestD, name, nv, es, bestw)
        out_rows.append({"name": name, "nv": nv, "m": m, "min_margin": str(bestD)})
        if (idx + 1) % 15 == 0:
            print("  adv %d/%d, best so far %s" % (idx + 1, len(nets), str(best[0])),
                  flush=True)
    res = {"n_networks": len(nets),
           "min_margin": str(best[0]), "min_margin_name": best[1],
           "min_margin_nv": best[2], "min_margin_edges": best[4][-6:],
           "n_violations": sum(1 for r in out_rows if Fraction(r["min_margin"]) < 0)}
    print(json.dumps({"n": res["n_networks"], "min_margin": res["min_margin"],
                      "name": res["min_margin_name"],
                      "nviol": res["n_violations"]}), flush=True)
    p = out("finiten", "r1335_adv.json")
    with open(p, "w", encoding="utf-8") as fh:
        json.dump({"summary": {"n": res["n_networks"],
                               "min_margin": res["min_margin"],
                               "min_margin_name": res["min_margin_name"],
                               "nviol": res["n_violations"]},
                   "rows": out_rows},
                  fh, ensure_ascii=False, indent=1, default=str)
    return res


# =============================================================== mode: sep
def mode_sep():
    rng = random.Random(13358)
    rows = []
    n_eq = 0
    n_tot = 0
    # separator family: vertex 0 separates {1} from {2} (and rest 3..n-1 anywhere)
    for nv in range(4, 9):
        for _ in range(15):
            side = {v: rng.randint(0, 1) for v in range(3, nv)}
            side[1] = 0
            side[2] = 1
            es = []
            V = list(range(nv))
            for i in range(nv):
                for j in range(i + 1, nv):
                    if i == 0 or j == 0:
                        if not (i == 0 and j == 0):
                            # edges at 0 allowed to anyone
                            if rng.random() < 0.5:
                                es.append((i, j))
                        continue
                    if side[i] == side[j] and rng.random() < 0.5:
                        es.append((i, j))
            wts = [Fraction(rng.randint(1, 5)) for _ in es]
            cl = masks_to_frac(nv, es, wts)
            S, T1, T2, P, J = cl["S"], cl["T1"], cl["T2"], cl["P"], cl["J"]
            D = (T1 + P) * (T2 + P) - S * (J - P)
            n_tot += 1
            if D == 0:
                n_eq += 1
            else:
                rows.append({"nv": nv, "D": str(D), "edges": es})
    # random scan: any equality cases beyond separators?
    eq_rand = []
    for nv in range(3, 8):
        for _ in range(120):
            pairs = [(u, v) for u in range(nv) for v in range(u + 1, nv)]
            es = [e for e in pairs if rng.random() < 0.5]
            if not es:
                continue
            wts = [Fraction(rng.randint(1, 3)) for _ in es]
            cl = masks_to_frac(nv, es, wts)
            S, T1, T2, P, J = cl["S"], cl["T1"], cl["T2"], cl["P"], cl["J"]
            D = (T1 + P) * (T2 + P) - S * (J - P)
            if D == 0:
                eq_rand.append({"nv": nv, "edges": es,
                                "wts": [str(w) for w in wts]})
    res = {"separator_total": n_tot, "separator_zero": n_eq,
           "separator_failures": rows[:10],
           "random_zero_examples": eq_rand[:20]}
    print(json.dumps({"sep_tot": n_tot, "sep_zero": n_eq,
                      "rand_zeros": len(eq_rand)}), flush=True)
    p = out("finiten", "r1335_sep.json")
    with open(p, "w", encoding="utf-8") as fh:
        json.dump(res, fh, ensure_ascii=False, indent=1, default=str)
    return res


# ============================================================== mode: gate2
def mode_gate2():
    """Independent cross-check of the dict-poly pipeline vs sympy expansion."""
    import sympy as sp
    cases = [("single_edge", 3, [(0, 1)]),
             ("path_0-1-2", 3, [(0, 1), (1, 2)]),
             ("tri", 3, [(0, 1), (1, 2), (0, 2)]),
             ("C4", 4, [(0, 1), (1, 2), (2, 3), (3, 0)]),
             ("C5", 5, [(0, 1), (1, 2), (2, 3), (3, 4), (4, 0)]),
             ("K23style", 5, [(0, 3), (0, 4), (1, 3), (1, 4), (2, 3), (2, 4)])]
    res = {}
    for name, nv, es in cases:
        D, cls, Z = D_poly_of(nv, es)
        m = len(es)
        ws = sp.symbols("w0:%d" % m, positive=True)
        Ssym = T1sym = T2sym = Psym = Jsym = sp.Integer(0)
        for mask in range(1 << m):
            parent = list(range(nv))
            ok = True
            w = sp.Integer(1)
            for i in range(m):
                if mask >> i & 1:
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
                    w *= ws[i]
            if not ok:
                continue
            def root(x):
                while parent[x] != x:
                    x = parent[x]
                return x
            c0, c1, c2 = root(0), root(1), root(2)
            if c0 != c1 and c1 != c2 and c0 != c2:
                Ssym += w
            elif c0 == c1 and c0 != c2:
                T1sym += w
            elif c0 == c2 and c0 != c1:
                T2sym += w
            elif c1 == c2 and c0 != c1:
                Psym += w
            else:
                Jsym += w
        Dq = sp.expand((T1sym + Psym) * (T2sym + Psym) - Ssym * (Jsym - Psym))
        # rebuild expression from dict
        expr = sp.Integer(0)
        for k, c in D.items():
            term = sp.Integer(c)
            kk = k
            i = 0
            while kk:
                e = kk & 3
                if e:
                    term *= ws[i] ** e
                kk >>= 2
                i += 1
            expr += term
        ok = sp.expand(Dq - expr) == 0
        # value cross-check at random rational weights
        rr = random.Random(13359)
        vok = True
        for _ in range(3):
            wts = [Fraction(rr.randint(1, 7), rr.randint(1, 5)) for _ in range(m)]
            cl2 = masks_to_frac(nv, es, wts)
            D1 = ((cl2["T1"] + cl2["P"]) * (cl2["T2"] + cl2["P"])
                  - cl2["S"] * (cl2["J"] - cl2["P"]))
            if poly_eval(D, wts) != D1:
                vok = False
        res[name] = {"symbolic": bool(ok), "value": bool(vok),
                     "nterms": sum(1 for x in D.values() if x != 0)}
        print(" ", name, res[name], flush=True)
    p = out("finiten", "r1335_gate2.json")
    with open(p, "w", encoding="utf-8") as fh:
        json.dump(res, fh, ensure_ascii=False, indent=1)
    print(json.dumps(res), flush=True)
    return res


# =============================================================== mode: rec
def _split_w(Dp, m):
    """split poly in m+1 vars by exponent of last var (2-bit group m)."""
    shift = 2 * m
    parts = [{}, {}, {}]
    for k, c in Dp.items():
        e = (k >> shift) & 3
        if e == 0:
            parts[0][k & ((1 << shift) - 1)] = c
        else:
            parts[e][k & ((1 << shift) - 1)] = c
    return parts


def _contract(nv, es, e):
    """contract edge e=(x,y): identify y with x; relabel to 0..nv-2."""
    x, y = min(e), max(e)
    remap = {}
    for u in range(nv):
        if u == y:
            remap[u] = x
        else:
            remap[u] = u
    lab = {}
    nn = 0
    for u in range(nv):
        v = remap[u]
        if v not in lab:
            lab[v] = nn
            nn += 1
    es2 = []
    for (a, b) in es:
        if tuple(sorted((a, b))) == (x, y):
            continue
        u, v = lab[remap[a]], lab[remap[b]]
        if u != v:
            es2.append((min(u, v), max(u, v)))
    return nn, es2


def mode_rec():
    """edge-addition recursion: D(N+e) split into w^0/w^1/w^2 coefficients;
    test coefficient-wise sign of each piece."""
    rng = random.Random(13360)
    cases = []
    pairs4 = [(u, v) for u in range(4) for v in range(u + 1, 4)]
    for bits in range(64):
        es = [pairs4[i] for i in range(6) if bits >> i & 1]
        for e in pairs4:
            if e not in es:
                cases.append((4, es, e))
    for _ in range(120):
        nv = 5
        pairs = [(u, v) for u in range(nv) for v in range(u + 1, nv)]
        k = rng.randint(2, 7)
        es = rng.sample(pairs, k)
        rest = [e for e in pairs if e not in es]
        e = rng.choice(rest)
        cases.append((nv, es, e))
    n_w0 = n_w1 = n_w2 = 0
    n_w0_ok = n_w1_ok = n_w2_ok = 0
    n_w2_eqDcont = 0
    bad = []
    for (nv, es, e) in cases:
        Dp, _, _ = D_poly_of(nv, es + [e])
        w0, w1, w2 = _split_w(Dp, len(es))
        D0, _, _ = D_poly_of(nv, es)
        # w0 must equal D0 exactly (incl. zero keys? compare nonzero parts)
        nz = lambda d: {k: c for k, c in d.items() if c != 0}
        ok0 = nz(w0) == nz(D0)
        n_w0 += 1
        n_w0_ok += int(ok0)
        c1 = [c for c in w1.values() if c != 0]
        c2 = [c for c in w2.values() if c != 0]
        ok1 = all(c > 0 for c in c1)
        ok2 = all(c > 0 for c in c2)
        n_w1 += 1
        n_w1_ok += int(ok1)
        n_w2 += 1
        n_w2_ok += int(ok2)
        nv2, es2 = _contract(nv, es, e)
        Dc, _, _ = D_poly_of(nv2, es2)
        if nz(w2) == nz(Dc):
            n_w2_eqDcont += 1
        if not (ok0 and ok1 and ok2):
            bad.append({"nv": nv, "es": es, "e": e, "ok0": ok0,
                        "ok1": ok1, "ok2": ok2,
                        "min1": min(c1) if c1 else None,
                        "min2": min(c2) if c2 else None})
    res = {"cases": len(cases), "w0_eq_DN": n_w0_ok,
           "w1_nonneg": n_w1_ok, "w2_nonneg": n_w2_ok,
           "w2_eq_D_contraction": n_w2_eqDcont,
           "failures": bad[:20]}
    print(json.dumps(res)[:900], flush=True)
    p = out("finiten", "r1335_rec.json")
    with open(p, "w", encoding="utf-8") as fh:
        json.dump(res, fh, ensure_ascii=False, indent=1, default=str)
    return res


if __name__ == "__main__":
    mode = sys.argv[1] if len(sys.argv) > 1 else "gates"
    if mode == "gates":
        mode_gates()
    elif mode == "matrix":
        mode_matrix()
    elif mode == "sweep":
        mode_sweep()
    elif mode == "triangle":
        mode_triangle()
    elif mode == "coeff5":
        mode_coeff5()
    elif mode == "coeff6":
        mode_coeff6()
    elif mode == "adv":
        mode_adv()
    elif mode == "sep":
        mode_sep()
    elif mode == "gate2":
        mode_gate2()
    elif mode == "rec":
        mode_rec()
    else:
        print("unknown mode", mode)
