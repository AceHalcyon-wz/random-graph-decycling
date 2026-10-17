# -*- coding: utf-8 -*-
"""
R1347-C -- factorisation theorem check (R1347-B).

THEOREM (R1347-B, PROVED-3-line + machine checked here).
  N: graph with vertex g, ghost-pair (a,b), extra neighbours y1,y2 of g.
  H = N - g ; main = the H-component of a  (requires b in same comp,
  otherwise D_g = 0 by R1347-A).  Then

     D_g(N) = D_g(N_main) * prod_{C != main} ( Z(C + g-star_C) )^2 ,

  where N_main = main + g + the g-star edges landing in main, and
  Z(C + g-star_C) = forest sum of (edges of C) + (g joined to the
  star ends inside C).

CALIBRATION (star-edge weight = 1, coefficient basis):
  Dg_poly returns D_g as a polynomial whose coordinates are
  (H-edge exponents) x (star-edge exponents).  Both sides of the
  identity are evaluated with the star edges at value 1; every module
  forest sum likewise counts its star edges at value 1.

Usage: python research/r1347c_factor.py exh 6      (exhaustive n<=6)
       python research/r1347c_factor.py exh 5      (quick)
"""
import sys
import json
import itertools
import random
from fractions import Fraction

sys.path.insert(0, ".")
sys.path.insert(0, "..")
from r1343f_xcheck_c11 import is_forest, finder
from r1341l_second_coeff import Dg_poly

STAR_ONE = Fraction(1)


def evalpoly(P, ws):
    s = Fraction(0)
    for e, c in P.items():
        t = Fraction(c)
        for i, ex in enumerate(e):
            if ex:
                t *= ws[i] ** ex
        s += t
    return s


def forests_sum(n, edges, ws):
    s = Fraction(0)
    for mask in range(1 << len(edges)):
        if not is_forest(n, edges, mask):
            continue
        t = Fraction(1)
        for i in range(len(edges)):
            if mask >> i & 1:
                t *= ws[i]
        s += t
    return s


def check(n, H, g, a, b, y1, y2, wH):
    """returns (D_full, D_factored, ok) or None if configuration is
    skipped (H connected, or a,b in different H-components)."""
    fH = finder(n, H, (1 << len(H)) - 1)
    ca, cb = fH(a), fH(b)
    if ca != cb:
        return None  # R1347-A: D_g = 0 (both sides trivially 0)
    comps = {}
    for v in range(n):
        if v == g:
            continue
        comps.setdefault(fH(v), []).append(v)
    if len(comps) == 1:
        return None  # single component -> factorisation is trivial
    main = comps[ca]
    # ---- left-hand side: full D_g (star weights = 1) ----
    Dg, _ = Dg_poly(n, H, g, a, b, [y1, y2])
    Dv = evalpoly(Dg, wH + [STAR_ONE, STAR_ONE])
    # ---- right-hand side ----
    # (i) main component rerun
    idx = {v: i for i, v in enumerate(main)}
    Hm = [(idx[u], idx[v]) for (u, v) in H if u in idx and v in idx]
    wsHm = [wH[i] for i, (u, v) in enumerate(H)
            if u in idx and v in idx]
    ym = [y for y in (y1, y2) if y in idx]
    Dgm, _ = Dg_poly(len(main) + 1, Hm, len(main), idx[a], idx[b],
                     [idx[y] for y in ym])
    val_m = evalpoly(Dgm, wsHm + [STAR_ONE] * len(ym))
    # (ii) the remaining components: each contributes Z(C + star)^2
    prod = Fraction(1)
    for cc, verts in comps.items():
        if cc == ca:
            continue
        idz = {v: i for i, v in enumerate(verts)}
        E = [(idz[u], idz[v]) for (u, v) in H if u in idz and v in idz]
        wE = [wH[i] for i, (u, v) in enumerate(H)
              if u in idz and v in idz]
        star_ends = [y for y in (y1, y2) if y in idz]
        nmod = len(verts) + 1          # extra vertex id = g
        Eext = E + [(len(verts), idz[y]) for y in star_ends]
        wEext = wE + [STAR_ONE] * len(star_ends)
        Zc = forests_sum(nmod, Eext, wEext)
        prod *= Zc * Zc
    total = prod * val_m
    return (Dv, total, Dv == total)


def mode_exh(nmax=6, seed=107, dump=True):
    rnd = random.Random(seed)
    cfg = 0
    bad = 0
    skipped = 0
    bads = []
    for n in range(5, nmax + 1):
        cnt_n = 0
        for g in range(n):
            rest = [v for v in range(n) if v != g]
            if len(rest) < 4:
                continue
            allp = list(itertools.combinations(range(n), 2))
            free = [(u, v) for (u, v) in allp if g not in (u, v)]
            for m in range(1, min(7, len(free)) + 1):
                for eset in itertools.combinations(free, m):
                    if m >= 6 and rnd.random() > 0.4:
                        continue
                    for a, b, y1, y2 in itertools.permutations(rest, 4):
                        if not (a < b and y1 < y2):
                            continue
                        wH = [Fraction(rnd.randint(1, 9))
                              for _ in range(m)]
                        try:
                            r = check(n, list(eset), g, a, b, y1, y2, wH)
                        except Exception as exc:       # noqa: BLE001
                            bads.append(("EXC", n, list(eset),
                                         (g, a, b, y1, y2), repr(exc)))
                            continue
                        if r is None:
                            skipped += 1
                            continue
                        cfg += 1
                        cnt_n += 1
                        if not r[2]:
                            bad += 1
                            if len(bads) < 8:
                                bads.append((n, list(eset),
                                             (g, a, b, y1, y2),
                                             str(r[0]), str(r[1])))
        print(f"[exh] n={n}: configs so far {cnt_n} (total {cfg}, "
              f"fails {bad}, skipped {skipped})", flush=True)
    print(f"factorization: configs {cfg} fails {bad} skipped {skipped}",
          flush=True)
    if dump:
        try:
            from decycling.paths import out
            path = out("finiten", "r1347c_factor.json")
            with open(path, "w", encoding="utf-8") as fh:
                json.dump({"configs": cfg, "fails": bad,
                           "skipped": skipped, "seed": seed,
                           "nmax": nmax, "bad_examples": bads},
                          fh, ensure_ascii=False, indent=1)
            print("dumped:", path, flush=True)
        except Exception as exc:                       # noqa: BLE001
            print("dump failed:", exc, flush=True)
    return cfg, bad


if __name__ == "__main__":
    args = [a for a in sys.argv[1:] if a.lstrip("-").isdigit()]
    nmax = int(args[0]) if args else 6
    mode_exh(nmax)
