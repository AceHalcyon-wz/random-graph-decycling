# -*- coding: utf-8 -*-
"""
R1356 -- four-kernel decomposition of the (1,0) key first-order coefficient.

Paper claim (case 1: e not touching a, b, y1, y2), coefficient level:

    B_10 = sum over (A0, B0) of  w(A0) w(B0) [ K1 + K2 + K3 + K4 ]

where A0 runs over star-(0,0) forests (no gy1, gy2; no e) and B0 over
star-(1,0) forests (gy1 present, gy2 absent; no e), and with
  PiA = [u !~ v in A0],  PiB = [u !~ v in B0],
  K1 = PiB * [y1 !~m a](B0) * (1 - [y1 !~m b][a ~m b](B0))     (>=0)
  K2 = PiA * [y1 !~ a](B0) * (1 - [y1 !~ b][a ~ b](B0))        (>=0)
  K3 = PiA * ( [y1 !~ b](B0) - [a ~m b](A0) )
  K4 = PiB * ( [y1 !~m b](B0) - [a ~ b](A0) )
('~m' = merge endpoints of e, i.e. connectivity in the forest with e added.)

Engine side: B_10 = [w_e^1 d1^1 d2^0] D_g(N+e), exact integer polynomial,
evaluated at random integer weights; four-kernel side evaluated by summing
over all forests.  Collision = equality.

Usage: python research/r1356_b10_fourkernels.py [trials] [seed]
"""
import sys
import itertools
import random

sys.path.insert(0, ".")
sys.path.insert(0, "..")
from r1341b_level3_lowerbound import forests, comps
from r1341l_second_coeff import Dg_poly


def conn_find(n, edges, mask):
    par = list(range(n))

    def find(x):
        while par[x] != x:
            par[x] = par[par[x]]
            x = par[x]
        return x
    for i, (u, v) in enumerate(edges):
        if mask >> i & 1:
            ru, rv = find(u), find(v)
            if ru != rv:
                par[ru] = rv
    return find


def mergesim_conn(n, edges, mask, u, v):
    """connectivity finder after adding a virtual edge (u,v)."""
    f = conn_find(n, edges, mask)
    ru, rv = f(u), f(v)
    # emulate merge by union in a fresh copy
    par = list(range(n))

    def find(x):
        while par[x] != x:
            x = par[x]
        return x
    # rebuild with pathless compression-free unions, then merge u,v
    for i, (a, b) in enumerate(edges):
        if mask >> i & 1:
            ra, rb = find(a), find(b)
            if ra != rb:
                par[ra] = rb
    ra, rb = find(u), find(v)
    if ra != rb:
        par[ra] = rb

    def find2(x):
        while par[x] != x:
            x = par[x]
        return x
    return find2


def eval_poly(P, wts):
    tot = 0
    for exps, c in P.items():
        p = c
        for e_, k in zip(wts, exps):
            if k:
                p *= e_ ** k
        tot += p
    return tot


def main(trials=40, seed=1356):
    rnd = random.Random(seed)
    n = 7
    g = 6
    a, b, y1, y2 = 0, 1, 2, 3
    universe = ([p for p in itertools.combinations(range(n), 2)
                 if g not in p])
    ok_cnt = 0
    fail = 0
    min_stat = [10 ** 9, None]
    for trial in range(trials):
        # H with an internal non-edge e not touching markers
        H = sorted(rnd.sample(universe, rnd.randint(3, 6)))
        cands = [p for p in universe if p not in H
                 and not (set(p) & {a, b, y1, y2})]
        if not cands:
            continue
        e = rnd.choice(cands)
        u, v = e
        star = [(g, y1), (g, y2)]
        # engine: B_10
        Dp, mH = Dg_poly(n, H + [e], g, a, b, [y1, y2])
        assert mH == len(H) + 1
        B10 = {}
        for exps, c in Dp.items():
            if exps[len(H)] == 1 and exps[mH] == 1 and exps[mH + 1] == 0:
                key = exps[:len(H)] + exps[len(H) + 1:]
                B10[key] = B10.get(key, 0) + c
        B10 = {k: c for k, c in B10.items() if c != 0}
        # weights: H edges + star(gy1, gy2)
        wts = [rnd.randint(1, 4) for _ in range(len(H))] + \
              [rnd.randint(1, 4), rnd.randint(1, 4)]
        v_eng = eval_poly(B10, wts)
        # four-kernel side: enumerate forests of N+star (without e)
        edges = H + star
        # collect lists
        Alist = []
        Blist = []
        for mask in forests(n, edges):
            s1 = (mask >> len(H)) & 1
            s2 = (mask >> (len(H) + 1)) & 1
            if (s1, s2) not in [(0, 0), (1, 0)]:
                continue
            f = conn_find(n, edges, mask)
            fm = mergesim_conn(n, edges, mask, u, v)
            wF = 1
            for i, w in enumerate(wts):
                if mask >> i & 1:
                    wF *= w
            Pi = f(u) != f(v)
            rec = {
                "w": wF, "Pi": Pi,
                "ab": f(a) == f(b), "ab_m": fm(a) == fm(b),
                "y1a": f(y1) == f(a), "y1b": f(y1) == f(b),
                "y1a_m": fm(y1) == fm(a), "y1b_m": fm(y1) == fm(b),
            }
            if s1 == 0:
                Alist.append(rec)
            else:
                Blist.append(rec)
        v_four = 0
        minpk = 10 ** 9
        for A in Alist:
            for B in Blist:
                # B0 flags: X,Y,Z = [y1~a],[y1~b],[a~b] after merging e;
                #           X',Y',Z' without e.
                X, Y, Z = int(B["y1a_m"]), int(B["y1b_m"]), int(B["ab_m"])
                Xp, Yp, Zp = int(B["y1a"]), int(B["y1b"]), int(B["ab"])
                ZA = int(A["ab_m"])          # [a ~m b] in A0
                ZAp = int(A["ab"])           # [a ~ b] in A0
                K1 = int(B["Pi"]) * (1 - X) * (Y + Z - Y * Z)
                K2 = int(A["Pi"]) * (1 - Xp) * (Yp + Zp - Yp * Zp)
                K3 = int(A["Pi"]) * (ZA - Yp)
                K4 = int(B["Pi"]) * (ZAp - Y)
                ks = K1 + K2 + K3 + K4
                minpk = min(minpk, ks)
                v_four += A["w"] * B["w"] * ks
        if minpk < min_stat[0]:
            min_stat[0] = minpk
            min_stat[1] = (H, e, wts)
        if v_eng == v_four:
            ok_cnt += 1
        else:
            fail += 1
            if fail <= 3:
                print("COLLISION-FAIL:", n, H, e, "eng", v_eng,
                      "four", v_four, "wts", wts)
    print(f"== R1356 four-kernel collision: ok {ok_cnt}, fail {fail} ==")
    print("min per-pair (K1+K2+K3+K4):", min_stat[0],
          "at", min_stat[1] if min_stat[0] < 0 else "(nonneg)")


def final_form_test(trials=25, seed=2468):
    """verify the grouped final form:
    B_10 = Z00*(A+ - N1') + PiZ00*(B+ - N2') + P00*PiZ10 + M00*Z10
    where A+ = sum_{B0: PiB, X=0} w Z(1-Y),  N1' = sum_{B0: PiB, X=Y=1} w
          B+ = sum_{B0: X'=0} w Z'(1-Y'),     N2' = sum_{B0: X'=Y'=1} w
          P00 = sum_{A0} w [a~b],  M00 = sum_{A0: PiA} w [a ~m b]
    """
    rnd = random.Random(seed)
    n = 7
    g = 6
    a, b, y1, y2 = 0, 1, 2, 3
    universe = ([p for p in itertools.combinations(range(n), 2)
                 if g not in p])
    ok = fail = 0
    for trial in range(trials):
        H = sorted(rnd.sample(universe, rnd.randint(3, 6)))
        cands = [p for p in universe if p not in H
                 and not (set(p) & {a, b, y1, y2})]
        if not cands:
            continue
        e = rnd.choice(cands)
        u, v = e
        star = [(g, y1), (g, y2)]
        Dp, mH = Dg_poly(n, H + [e], g, a, b, [y1, y2])
        B10 = {}
        B00 = {}
        for exps, c in Dp.items():
            if exps[len(H)] == 1 and exps[mH] == 1 and exps[mH + 1] == 0:
                key = exps[:len(H)] + exps[len(H) + 1:]
                B10[key] = B10.get(key, 0) + c
            if exps[len(H)] == 1 and exps[mH] == 0 and exps[mH + 1] == 0:
                key = exps[:len(H)] + exps[len(H) + 1:]
                B00[key] = B00.get(key, 0) + c
        B10 = {k: c for k, c in B10.items() if c != 0}
        B00 = {k: c for k, c in B00.items() if c != 0}
        wts = [rnd.randint(1, 4) for _ in range(len(H))] + \
              [rnd.randint(1, 4), rnd.randint(1, 4)]
        v_eng = eval_poly(B10, wts)

        edges = H + star
        Z00 = PiZ00 = P00 = M00 = 0
        Z10 = PiZ10 = Ap = N1 = Bp = N2 = 0
        for mask in forests(n, edges):
            s1 = (mask >> len(H)) & 1
            s2 = (mask >> (len(H) + 1)) & 1
            if s1 == 0 and s2 == 0:
                f = conn_find(n, edges, mask)
                fm = mergesim_conn(n, edges, mask, u, v)
                wF = 1
                for i, w in enumerate(wts):
                    if mask >> i & 1:
                        wF *= w
                Pi = f(u) != f(v)
                Z00 += wF
                if Pi:
                    PiZ00 += wF
                if f(a) == f(b):
                    P00 += wF
                if Pi and fm(a) == fm(b):
                    M00 += wF
            elif s1 == 1 and s2 == 0:
                f = conn_find(n, edges, mask)
                fm = mergesim_conn(n, edges, mask, u, v)
                wF = 1
                for i, w in enumerate(wts):
                    if mask >> i & 1:
                        wF *= w
                Pi = f(u) != f(v)
                X = fm(y1) == fm(a)
                Y = fm(y1) == fm(b)
                Z = fm(a) == fm(b)
                Xp = f(y1) == f(a)
                Yp = f(y1) == f(b)
                Zp = f(a) == f(b)
                Z10 += wF
                if Pi:
                    PiZ10 += wF
                if Pi and not X:
                    Ap += wF * (Z * (1 - int(Y)))
                if Pi and X and Y:
                    N1 += wF
                if not Xp:
                    Bp += wF * (Zp * (1 - int(Yp)))
                if Xp and Yp:
                    N2 += wF
        v_form = Z00 * (Ap - N1) + PiZ00 * (Bp - N2) + \
            P00 * PiZ10 + M00 * Z10
        # B00 side: claim  B00 = PiZ00 * P00 + Z00 * M00
        v_eng00 = eval_poly(B00, wts)
        v_form00 = PiZ00 * P00 + Z00 * M00
        if v_form00 == v_eng00:
            globals()["_b00_ok"] = globals().get("_b00_ok", 0) + 1
        else:
            globals()["_b00_fail"] = globals().get("_b00_fail", 0) + 1
            if globals()["_b00_fail"] <= 3:
                print("B00-FORM FAIL:", H, e, "eng", v_eng00,
                      "form", v_form00, "wts", wts)
        if v_form == v_eng:
            ok += 1
        else:
            fail += 1
            if fail <= 3:
                print("FINAL-FORM FAIL:", H, e, "eng", v_eng,
                      "form", v_form, "wts", wts)
    print(f"== R1356 final form collision: ok {ok}, fail {fail} ==")
    print("B00 form:  ok", globals().get("_b00_ok", 0),
          "fail", globals().get("_b00_fail", 0))


if __name__ == "__main__":
    tr = int(sys.argv[1]) if len(sys.argv) > 1 else 40
    sd = int(sys.argv[2]) if len(sys.argv) > 2 else 1356
    main(tr, sd)
    final_form_test(25, sd + 1)
